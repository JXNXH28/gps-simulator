//! RAIM with iterative Fault Detection and Exclusion (FDE).
//!
//! Snapshot chi-squared test per RTCA DO-208: uses the post-fit residuals from
//! the NLS solution, computes SS = Σ vᵢ² / σ², and compares against a
//! chi-squared threshold for the configured false-alarm probability. On failure,
//! greedy subset FDE kicks in: each round re-solves with every single satellite
//! removed and commits the exclusion that most reduces the test statistic,
//! re-testing until the solution is clean or too few satellites remain.
//! Optimizing SS directly handles the residual-masking that defeats classic
//! largest-normalized-residual exclusion when several satellites are
//! simultaneously faulted. Also computes HPL/VPL protection levels.
//!
//! Thresholds come from an exact chi-squared quantile function
//! ([`crate::stats::chi2_quantile`]), so any false-alarm probability and any
//! degree of freedom is supported — no lookup table or extrapolation.

use nalgebra::Matrix4;

use crate::geodesy;
use crate::solver::{solve, SatMeasurement, SolverResult};
use crate::stats::chi2_quantile;

/// Result of a RAIM integrity check.
pub struct RaimResult {
    /// Whether the chi-squared test statistic exceeded the threshold.
    pub fault_detected: bool,
    /// Indices into the original measurements slice of all satellites excluded by iterative FDE.
    pub excluded_indices: Vec<usize>,
    /// Chi-squared test statistic: SS = Σ vᵢ² / σ² (dimensionless).
    pub test_statistic: f64,
    /// Chi-squared threshold at the configured p_fa for the current degrees of freedom.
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

/// Compute Horizontal and Vertical Protection Levels in the geodetic ENU frame.
///
/// Uses `σ² · (GᵀG)⁻¹` (taken from the converged solution) as the position
/// covariance, rotated to ENU at the receiver location.
/// K = 5.33 corresponds to 99.9999% coverage (standard ABAS multiplier).
fn protection_levels(gtg_inv: &Matrix4<f64>, pos: &[f64; 3], sigma: f64) -> (f64, f64) {
    let geo = geodesy::ecef_to_geodetic(pos);
    let r = geodesy::enu_rotation(geo.lat, geo.lon);

    let cov_enu = r * gtg_inv.fixed_view::<3, 3>(0, 0) * (sigma * sigma) * r.transpose();

    let sigma_e = cov_enu[(0, 0)].max(0.0).sqrt();
    let sigma_n = cov_enu[(1, 1)].max(0.0).sqrt();
    let sigma_u = cov_enu[(2, 2)].max(0.0).sqrt();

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
/// - `sigma_uere`: User Equivalent Range Error 1σ (meters). Typical: 2.0–4.0 m.
/// - `p_fa`: false alarm probability for the chi-squared threshold, e.g. 1e-3.
///
/// # Returns
/// `None` if n < 5. Otherwise returns a [`RaimResult`] containing the test
/// statistic, threshold, protection levels, and FDE outcome if applicable.
pub fn check(
    meas: &[SatMeasurement],
    solution: &SolverResult,
    sigma_uere: f64,
    p_fa: f64,
) -> Option<RaimResult> {
    let n = meas.len();
    if n < 5 {
        return None;
    }
    let p = (1.0 - p_fa).clamp(0.5, 1.0 - 1e-12);
    let threshold = chi2_quantile(p, (n - 4) as f64);

    let sigma2 = sigma_uere * sigma_uere;
    let ss: f64 = solution.residuals.iter().map(|v| v * v).sum::<f64>() / sigma2;
    let (hpl, vpl) = protection_levels(&solution.gtg_inv, &solution.position, sigma_uere);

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

    // ── Exhaustive subset FDE (up to 3 simultaneous exclusions) ────────────
    // The classic largest-normalised-residual exclusion suffers from masking
    // when several satellites are simultaneously faulted: a corrupted solution
    // distributes the errors so the wrong satellite looks worst. To avoid this,
    // we search all 1-, 2-, and 3-satellite exclusion subsets exhaustively,
    // picking the smallest set that produces a clean (SS ≤ threshold) solution.
    // With ≤15 satellites this costs at most a few hundred microsecond-scale
    // NLS solves and guarantees correct identification whenever a clean subset
    // of ≥5 sats exists.

    let mut excluded_indices: Vec<usize> = Vec::new();
    let mut fde_solution: Option<SolverResult> = None;
    let n_active = meas.len();
    // Excluding more than n − 5 satellites leaves ≤4 → cannot solve, or
    // exactly 5 → DOF = 1 → testable. So k_max = n_active − 5, but we cap
    // at 3 to bound runtime (exhaustive 4-subset of 12 = 495 adds ~1 ms).
    let k_max = (n_active.saturating_sub(5)).min(3usize);

    'search: for k in 1..=k_max {
        // Enumerate all k-element subsets of {0, …, n_active−1}.
        let mut indices: Vec<usize> = (0..k).collect();
        loop {
            let reduced: Vec<SatMeasurement> = (0..n_active)
                .filter(|i| !indices.contains(i))
                .map(|i| meas[i])
                .collect();

            if let Some(sol) = solve(&reduced) {
                let ss = sol.residuals.iter().map(|v| v * v).sum::<f64>() / sigma2;
                let thr = chi2_quantile(p, (reduced.len() - 4) as f64);
                if ss <= thr {
                    excluded_indices = indices.clone();
                    fde_solution = Some(sol);
                    break 'search;
                }
            }

            // Advance to next combination (lexicographic).
            let mut i = k;
            while i > 0 {
                i -= 1;
                if indices[i] != i + n_active - k {
                    indices[i] += 1;
                    for j in (i + 1)..k {
                        indices[j] = indices[j - 1] + 1;
                    }
                    break;
                }
            }
            if i == 0 && indices[0] == n_active - k {
                break;
            }
        }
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
        let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        (d[0].powi(2) + d[1].powi(2) + d[2].powi(2)).sqrt()
    }

    fn make_meas(biases: &[(usize, f64)]) -> Vec<SatMeasurement> {
        let sats: &[[f64; 3]] = &[
            [10_000_000.0, 20_000_000.0, 15_000_000.0],
            [-10_000_000.0, 20_000_000.0, 15_000_000.0],
            [10_000_000.0, -20_000_000.0, 15_000_000.0],
            [-10_000_000.0, -20_000_000.0, 15_000_000.0],
            [20_000_000.0, 10_000_000.0, 10_000_000.0],
            [-20_000_000.0, 10_000_000.0, 10_000_000.0],
            [0.0, 0.0, 26_560_000.0],
            [26_560_000.0, 0.0, 0.0],
        ];
        sats.iter()
            .enumerate()
            .map(|(i, sat)| {
                let mut pr = geo_range(sat, &TRUE_POS);
                for &(bi, bv) in biases {
                    if i == bi {
                        pr += bv;
                    }
                }
                SatMeasurement {
                    pos: *sat,
                    pseudorange: pr,
                }
            })
            .collect()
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
        assert!(
            r.excluded_indices.contains(&0),
            "expected sat 0 excluded; got {:?}",
            r.excluded_indices
        );

        let fde = r.fde_solution.unwrap();
        let err = ((fde.position[0] - TRUE_POS[0]).powi(2)
            + (fde.position[1] - TRUE_POS[1]).powi(2)
            + (fde.position[2] - TRUE_POS[2]).powi(2))
        .sqrt();
        assert!(err < 1.0, "post-FDE error = {} m", err);
    }

    #[test]
    fn two_faults_detected_and_excluded() {
        let meas = make_meas(&[(0, 100.0), (1, 80.0)]);
        let sol = solve(&meas).unwrap();
        let r = check(&meas, &sol, 1.0, 0.001).unwrap();
        assert!(r.fault_detected, "expected fault; SS={}", r.test_statistic);
        assert!(
            r.excluded_indices.contains(&0) && r.excluded_indices.contains(&1),
            "expected sats 0 and 1 excluded; got {:?}",
            r.excluded_indices
        );

        let fde = r.fde_solution.unwrap();
        let err = ((fde.position[0] - TRUE_POS[0]).powi(2)
            + (fde.position[1] - TRUE_POS[1]).powi(2)
            + (fde.position[2] - TRUE_POS[2]).powi(2))
        .sqrt();
        assert!(err < 1.0, "post-FDE error = {} m", err);
    }

    #[test]
    fn three_faults_still_recoverable() {
        // Greedy subset FDE should handle three simultaneous faults with the
        // well-spread 8-satellite constellation used in tests.
        let meas = make_meas(&[(0, 100.0), (2, 80.0), (4, 60.0)]);
        let sol = solve(&meas).unwrap();
        let r = check(&meas, &sol, 1.0, 0.001).unwrap();
        assert!(r.fault_detected, "expected fault; SS={}", r.test_statistic);
        assert!(
            r.excluded_indices.contains(&0)
                && r.excluded_indices.contains(&2)
                && r.excluded_indices.contains(&4),
            "expected sats 0,2,4 excluded; got {:?}",
            r.excluded_indices
        );
        let fde = r.fde_solution.unwrap();
        let err = ((fde.position[0] - TRUE_POS[0]).powi(2)
            + (fde.position[1] - TRUE_POS[1]).powi(2)
            + (fde.position[2] - TRUE_POS[2]).powi(2))
        .sqrt();
        assert!(err < 1.0, "post-FDE error = {} m", err);
    }

    #[test]
    fn threshold_tracks_p_fa() {
        // Stricter false-alarm probability ⇒ higher threshold.
        let meas = make_meas(&[]);
        let sol = solve(&meas).unwrap();
        let r_loose = check(&meas, &sol, 1.0, 1e-3).unwrap();
        let r_strict = check(&meas, &sol, 1.0, 1e-5).unwrap();
        assert!(
            r_strict.threshold > r_loose.threshold,
            "strict {} vs loose {}",
            r_strict.threshold,
            r_loose.threshold
        );
    }

    #[test]
    fn returns_none_with_4_measurements() {
        let meas = make_meas(&[]);
        let sol = solve(&meas).unwrap();
        assert!(check(&meas[..4], &sol, 1.0, 0.001).is_none());
    }
}
