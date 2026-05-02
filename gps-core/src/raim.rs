//! RAIM with iterative Fault Detection and Exclusion (FDE).
//!
//! Snapshot chi-squared test per RTCA DO-208: builds post-fit residuals from
//! the NLS solution, computes SS = sum(vi^2) / sigma^2, and compares against
//! a chi-squared threshold. On failure, iteratively excludes the satellite with
//! the largest normalised residual and re-tests until the solution is clean or
//! too few satellites remain. Also computes HPL/VPL protection levels.

use nalgebra::{DMatrix, DVector};
use crate::solver::{SatMeasurement, SolverResult, solve};

/// Chi-squared threshold at p_fa = 0.001, indexed by DOF - 1 (DOF 1..7).
const CHI2_001: [f64; 7] = [10.83, 13.82, 16.27, 18.47, 20.52, 22.46, 24.32];

/// Result of a RAIM integrity check.
pub struct RaimResult {
    /// Whether the chi-squared test statistic exceeded the threshold.
    pub fault_detected: bool,
    /// Indices into the original measurements slice of all satellites excluded by iterative FDE.
    pub excluded_indices: Vec<usize>,
    /// Chi-squared test statistic: SS / σ² (dimensionless).
    pub test_statistic: f64,
    /// Chi-squared threshold at p_fa = 0.001 for the current degrees of freedom.
    pub threshold: f64,
    /// Horizontal Protection Level (meters). Computed using K = 5.33 (99.9999% coverage).
    pub hpl: f64,
    /// Vertical Protection Level (meters). Computed using K = 5.33 (99.9999% coverage).
    pub vpl: f64,
    /// Re-solved position after iterative FDE, verified to pass the chi-squared test.
    ///
    /// `None` when no fault was detected, when too few satellites remain to test, or
    /// when FDE could not bring the test statistic below the threshold.
    pub fde_solution: Option<SolverResult>,
}

/// Rebuild the geometry matrix G (n×4) and post-fit residuals from a converged solution.
fn build_g_and_residuals(
    meas: &[SatMeasurement],
    pos: &[f64; 3],
    cdt: f64,
) -> (DMatrix<f64>, Vec<f64>) {
    let n = meas.len();
    let mut g_flat = Vec::with_capacity(n * 4);
    let mut v = Vec::with_capacity(n);
    for m in meas {
        let dx = m.pos[0] - pos[0];
        let dy = m.pos[1] - pos[1];
        let dz = m.pos[2] - pos[2];
        let rho = (dx * dx + dy * dy + dz * dz).sqrt();
        g_flat.push(-dx / rho);
        g_flat.push(-dy / rho);
        g_flat.push(-dz / rho);
        g_flat.push(1.0);
        v.push(m.pseudorange - (rho + cdt));
    }
    (DMatrix::from_row_slice(n, 4, &g_flat), v)
}

/// Compute Horizontal and Vertical Protection Levels in the ENU frame.
///
/// Uses `σ² · (GᵀG)⁻¹` as the position covariance, rotated to ENU via the
/// geocentric ECEF→ENU rotation at the receiver location.
/// K = 5.33 corresponds to 99.9999% coverage (standard ABAS multiplier).
fn protection_levels(g: &DMatrix<f64>, pos: &[f64; 3], sigma: f64) -> (f64, f64) {
    let gt = g.transpose();
    let gtg = &gt * g;
    let gtg_inv = match gtg.cholesky() {
        Some(c) => c.inverse(),
        None => return (f64::INFINITY, f64::INFINITY),
    };

    // ECEF → ENU rotation at receiver position (geocentric approximation)
    let x = pos[0]; let y = pos[1]; let z = pos[2];
    let lon = f64::atan2(y, x);
    let lat = f64::atan2(z, (x * x + y * y).sqrt());
    let (sl, cl) = (lon.sin(), lon.cos());
    let (sp, cp) = (lat.sin(), lat.cos());
    let r = nalgebra::Matrix3::<f64>::new(
        -sl,    cl,   0.0,
        -sp*cl, -sp*sl, cp,
         cp*cl,  cp*sl, sp,
    );

    let cov_ecef = gtg_inv.fixed_view::<3, 3>(0, 0) * sigma * sigma;
    let cov_enu: nalgebra::Matrix3<f64> = r * cov_ecef * r.transpose();

    let sigma_e = cov_enu[(0, 0)].sqrt();
    let sigma_n = cov_enu[(1, 1)].sqrt();
    let sigma_u = cov_enu[(2, 2)].sqrt();

    const K: f64 = 5.33;
    let hpl = K * (sigma_e * sigma_e + sigma_n * sigma_n).sqrt();
    let vpl = K * sigma_u;
    (hpl, vpl)
}

/// Snapshot RAIM check with Fault Detection and Exclusion (FDE).
///
/// Requires n ≥ 5 satellites (DOF = n − 4 ≥ 1 for the chi-squared test).
///
/// # Parameters
/// - `meas`: satellite pseudorange measurements used to produce `solution`.
/// - `solution`: converged NLS position solution for the same measurements.
/// - `sigma_uere`: User Equivalent Range Error 1σ (meters). Typical: 1.0–3.0 m.
/// - `_p_fa`: false alarm probability (reserved; only p_fa = 0.001 is supported).
///
/// # Returns
/// `None` if n < 5. Otherwise returns a [`RaimResult`] containing the test
/// statistic, threshold, protection levels, and FDE outcome if applicable.
pub fn check(
    meas: &[SatMeasurement],
    solution: &SolverResult,
    sigma_uere: f64,
    _p_fa: f64,
) -> Option<RaimResult> {
    let n = meas.len();
    if n < 5 {
        return None;
    }
    let dof = n - 4;
    let threshold = if dof <= 7 {
        CHI2_001[dof - 1]
    } else {
        // Rough approximation for DOF > 7: last table value plus 1.8 per additional DOF
        CHI2_001[6] + 1.8 * (dof - 7) as f64
    };

    let (g, v) = build_g_and_residuals(meas, &solution.position, solution.clock_bias);
    let ss: f64 = v.iter().map(|vi| vi * vi).sum::<f64>() / (sigma_uere * sigma_uere);
    let (hpl, vpl) = protection_levels(&g, &solution.position, sigma_uere);

    if ss <= threshold {
        return Some(RaimResult {
            fault_detected: false,
            excluded_indices: vec![],
            test_statistic: ss,
            threshold,
            hpl,
            vpl,
            fde_solution: None,
        });
    }

    // ── Iterative Fault Detection & Exclusion ────────────────────────────────
    // Each round: find the satellite with the largest normalised residual
    //   wᵢ = |vᵢ| / √P_⊥[i,i],  where P_⊥[i,i] = 1 − gᵢᵀ (GᵀG)⁻¹ gᵢ
    // exclude it, re-solve, and re-test.  Repeat until the test passes or
    // fewer than 5 satellites remain (DOF < 1 → cannot test integrity).

    // `active` holds (original_index, measurement) for surviving satellites.
    let mut active: Vec<(usize, SatMeasurement)> =
        meas.iter().cloned().enumerate().collect();
    let mut excluded_indices: Vec<usize> = Vec::new();

    // Seed the loop with the geometry matrix and residuals from the initial solution.
    let mut cur_g = g;
    let mut cur_v = v;
    let mut fde_solution: Option<SolverResult> = None;

    loop {
        // After one more exclusion we need reduced.len() >= 5 (DOF ≥ 1 for the
        // chi-squared test) and reduced.len() >= 4 (to solve).  So we must have
        // at least 6 active satellites before attempting another exclusion.
        if active.len() < 6 {
            break;
        }

        // Find the satellite with the largest normalised residual.
        let gtg = cur_g.transpose() * &cur_g;
        let gtg_inv = match gtg.cholesky() {
            Some(c) => c.inverse(),
            None => break,
        };

        let mut worst_local = 0usize;
        let mut worst_w = 0.0f64;
        for (local_i, vi) in cur_v.iter().enumerate() {
            let gi: DVector<f64> = cur_g.row(local_i).transpose().into_owned();
            let p_perp = (1.0 - (&gi.transpose() * &gtg_inv * &gi)[(0, 0)]).max(1e-12);
            let w = vi.abs() / p_perp.sqrt();
            if w > worst_w {
                worst_w = w;
                worst_local = local_i;
            }
        }

        // Exclude it and re-solve.
        excluded_indices.push(active[worst_local].0);
        active.remove(worst_local);

        let reduced: Vec<SatMeasurement> = active.iter().map(|(_, m)| *m).collect();
        let sol = match solve(&reduced) {
            Some(s) => s,
            None => break,
        };

        // Re-test with the new solution.
        let n2 = reduced.len();
        // n2 >= 5 is guaranteed by the active.len() >= 6 guard above,
        // so dof2 >= 1 and dof2 - 1 cannot underflow.
        let dof2 = n2 - 4;
        let threshold2 = if dof2 <= 7 {
            CHI2_001[dof2 - 1]
        } else {
            CHI2_001[6] + 1.8 * (dof2 - 7) as f64
        };
        let (g2, v2) = build_g_and_residuals(&reduced, &sol.position, sol.clock_bias);
        let ss2: f64 = v2.iter().map(|vi| vi * vi).sum::<f64>() / (sigma_uere * sigma_uere);

        if ss2 <= threshold2 {
            fde_solution = Some(sol);
            break;
        }

        // Still failing — carry forward new geometry/residuals for the next round.
        cur_g = g2;
        cur_v = v2;
    }

    Some(RaimResult {
        fault_detected: true,
        excluded_indices,
        test_statistic: ss,
        threshold,
        hpl,
        vpl,
        fde_solution,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const TRUE_POS: [f64; 3] = [4_177_984.9, 855_793.5, 4_727_443.1];

    fn geo_range(a: &[f64; 3], b: &[f64; 3]) -> f64 {
        let d = [a[0]-b[0], a[1]-b[1], a[2]-b[2]];
        (d[0].powi(2)+d[1].powi(2)+d[2].powi(2)).sqrt()
    }

    fn make_meas(biases: &[(usize, f64)]) -> Vec<SatMeasurement> {
        let sats: &[[f64; 3]] = &[
            [10_000_000.0,  20_000_000.0, 15_000_000.0],
            [-10_000_000.0, 20_000_000.0, 15_000_000.0],
            [ 10_000_000.0,-20_000_000.0, 15_000_000.0],
            [-10_000_000.0,-20_000_000.0, 15_000_000.0],
            [ 20_000_000.0, 10_000_000.0, 10_000_000.0],
            [-20_000_000.0, 10_000_000.0, 10_000_000.0],
            [0.0, 0.0, 26_560_000.0],
            [26_560_000.0, 0.0, 0.0],
        ];
        sats.iter().enumerate().map(|(i, sat)| {
            let mut pr = geo_range(sat, &TRUE_POS);
            for &(bi, bv) in biases { if i == bi { pr += bv; } }
            SatMeasurement { pos: *sat, pseudorange: pr }
        }).collect()
    }

    #[test]
    fn no_fault_passes() {
        let meas = make_meas(&[]);
        let sol = solve(&meas).unwrap();
        let r = check(&meas, &sol, 1.0, 0.001).unwrap();
        assert!(!r.fault_detected, "SS={} threshold={}", r.test_statistic, r.threshold);
        assert!(r.hpl.is_finite() && r.hpl > 0.0, "hpl={}", r.hpl);
        assert!(r.vpl.is_finite() && r.vpl > 0.0, "vpl={}", r.vpl);
    }

    #[test]
    fn single_fault_detected_and_excluded() {
        let meas = make_meas(&[(0, 100.0)]);
        let sol = solve(&meas).unwrap();
        let r = check(&meas, &sol, 1.0, 0.001).unwrap();
        assert!(r.fault_detected, "expected fault; SS={}", r.test_statistic);
        assert!(r.excluded_indices.contains(&0), "expected sat 0 excluded; got {:?}", r.excluded_indices);

        let fde = r.fde_solution.unwrap();
        let err = ((fde.position[0]-TRUE_POS[0]).powi(2)
                  +(fde.position[1]-TRUE_POS[1]).powi(2)
                  +(fde.position[2]-TRUE_POS[2]).powi(2)).sqrt();
        assert!(err < 1.0, "post-FDE error = {} m", err);
    }

    #[test]
    fn two_faults_detected_and_excluded() {
        let meas = make_meas(&[(0, 100.0), (1, 80.0)]);
        let sol = solve(&meas).unwrap();
        let r = check(&meas, &sol, 1.0, 0.001).unwrap();
        assert!(r.fault_detected, "expected fault; SS={}", r.test_statistic);
        assert!(r.excluded_indices.contains(&0) || r.excluded_indices.contains(&1),
            "expected faulted sats excluded; got {:?}", r.excluded_indices);

        let fde = r.fde_solution.unwrap();
        let err = ((fde.position[0]-TRUE_POS[0]).powi(2)
                  +(fde.position[1]-TRUE_POS[1]).powi(2)
                  +(fde.position[2]-TRUE_POS[2]).powi(2)).sqrt();
        assert!(err < 1.0, "post-FDE error = {} m", err);
    }

    #[test]
    fn returns_none_with_4_measurements() {
        let meas = make_meas(&[]);
        let sol = solve(&meas).unwrap();
        assert!(check(&meas[..4], &sol, 1.0, 0.001).is_none());
    }
}
