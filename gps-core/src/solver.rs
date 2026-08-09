//! Non-Linear Least Squares GPS receiver position solver.
//!
//! Implements the standard GPS snapshot positioning algorithm using the normal
//! equations `Δx = (GᵀG)⁻¹ Gᵀ Δρ`, where **G** is the geometry (design) matrix
//! and **Δρ** is the pseudorange residual vector. Requires ≥4 measurements.
//!
//! The solution carries the unscaled covariance `(GᵀG)⁻¹` and the derived DOP
//! values, so downstream integrity monitoring ([`crate::raim`]) works on exactly
//! the same geometry instead of rebuilding it.

use nalgebra::{DMatrix, DVector, Matrix4};

use crate::geodesy;

/// A single satellite pseudorange measurement.
///
/// Input to [`solve`].
#[derive(Copy, Clone)]
pub struct SatMeasurement {
    /// Satellite ECEF position [x, y, z] (meters) at time of signal
    /// transmission, rotated into the receiver's ECEF frame at reception time
    /// (Earth-rotation/Sagnac handling — see
    /// [`crate::pseudorange::earth_rotation_corrected_pos`]).
    pub pos: [f64; 3],
    /// Receiver-corrected pseudorange (meters).
    ///
    /// The broadcast SV clock correction (including T_GD) is always applied.
    /// Whether ionosphere/troposphere model delays have been subtracted depends
    /// on the receiver configuration — see [`crate::engine`].
    pub pseudorange: f64,
}

/// Output of the NLS position solver.
#[derive(Clone)]
pub struct SolverResult {
    /// Receiver ECEF position [x, y, z] (meters).
    pub position: [f64; 3],
    /// Receiver clock bias in meters (= c × dt_receiver).
    ///
    /// Divide by [`crate::satellite::C`] to obtain the clock bias in seconds.
    pub clock_bias: f64,
    /// Number of Newton-Raphson iterations until convergence (≤ 50).
    pub iterations: u32,
    /// Post-fit pseudorange residuals vᵢ = ρ̃ᵢ − (ρᵢ + cδt) (meters).
    ///
    /// Used by [`crate::raim`] for chi-squared fault detection.
    pub residuals: Vec<f64>,
    /// Unscaled covariance `(GᵀG)⁻¹` at the converged state.
    ///
    /// Multiply by σ² to get the position/clock covariance in meters².
    pub gtg_inv: Matrix4<f64>,
    /// Geometric DOP: √(σ_x² + σ_y² + σ_z² + σ_cdt²) / σ.
    pub gdop: f64,
    /// Position DOP: √(σ_x² + σ_y² + σ_z²) / σ.
    pub pdop: f64,
    /// Horizontal DOP (geodetic ENU frame).
    pub hdop: f64,
    /// Vertical DOP (geodetic ENU frame).
    pub vdop: f64,
}

/// Non-Linear Least Squares receiver position solver.
///
/// Solves for `[X, Y, Z, cδt]` from ≥4 pseudorange measurements using the normal equations:
/// `Δx = (GᵀG)⁻¹ Gᵀ Δρ`
///
/// **G matrix row:** `[−(xᵢ−X)/ρᵢ, −(yᵢ−Y)/ρᵢ, −(zᵢ−Z)/ρᵢ, 1]`
/// **Residual:** `Δρᵢ = pseudorange_i − (ρᵢ + cδt)`
///
/// Initial state estimate is the Earth centre `(0, 0, 0, 0)`.
/// Convergence criterion: position update magnitude < 0.001 m.
///
/// # Returns
/// `None` if fewer than 4 measurements are provided or if Cholesky decomposition
/// fails (degenerate satellite geometry). Also returns `None` if the solver does
/// not converge within 50 iterations.
///
/// # Example
/// ```rust,no_run
/// use gps_core::solver::{SatMeasurement, solve};
///
/// let sats: &[[f64; 3]] = &[
///     [10_000_000.0,  20_000_000.0, 15_000_000.0],
///     [-10_000_000.0, 20_000_000.0, 15_000_000.0],
///     [ 10_000_000.0,-20_000_000.0, 15_000_000.0],
///     [-10_000_000.0,-20_000_000.0, 15_000_000.0],
/// ];
/// let recv = [4_177_984.9_f64, 855_793.5, 4_727_443.1];
/// let meas: Vec<SatMeasurement> = sats.iter().map(|sat| {
///     let d = [sat[0]-recv[0], sat[1]-recv[1], sat[2]-recv[2]];
///     let r = (d[0].powi(2)+d[1].powi(2)+d[2].powi(2)).sqrt();
///     SatMeasurement { pos: *sat, pseudorange: r }
/// }).collect();
///
/// let result = solve(&meas).expect("solver should converge");
/// ```
pub fn solve(meas: &[SatMeasurement]) -> Option<SolverResult> {
    if meas.len() < 4 {
        return None;
    }

    let mut state = DVector::<f64>::zeros(4); // [X, Y, Z, cdt], initial guess = Earth center
    let mut converged_iter: Option<u32> = None;

    for iter in 0..50u32 {
        let (g, drho) = design_matrix(meas, &state);

        // Normal equations: (GᵀG) Δx = Gᵀ Δρ
        let gt = g.transpose();
        let gtg = &gt * &g;
        let rhs = &gt * &drho;

        // Cholesky is preferred for positive-definite GᵀG.
        let dx = gtg.cholesky()?.solve(&rhs);
        state += &dx;

        let pos_update = (dx[0].powi(2) + dx[1].powi(2) + dx[2].powi(2)).sqrt();
        if pos_update < 0.001 {
            converged_iter = Some(iter + 1);
            break;
        }
    }

    let iterations = converged_iter?;

    // Rebuild the design matrix at the converged state so that the covariance,
    // DOPs, and residuals are exactly consistent with the returned position.
    let (g, drho) = design_matrix(meas, &state);
    let gtg = g.transpose() * &g;
    let gtg_inv_dyn = gtg.cholesky()?.inverse();
    let gtg_inv = Matrix4::from_column_slice(gtg_inv_dyn.as_slice());

    let position = [state[0], state[1], state[2]];
    let pdop = (gtg_inv[(0, 0)] + gtg_inv[(1, 1)] + gtg_inv[(2, 2)]).sqrt();
    let gdop = (pdop * pdop + gtg_inv[(3, 3)]).sqrt();

    // Rotate the position covariance into the geodetic ENU frame for H/V DOPs.
    let geo = geodesy::ecef_to_geodetic(&position);
    let r = geodesy::enu_rotation(geo.lat, geo.lon);
    let q_enu = r * gtg_inv.fixed_view::<3, 3>(0, 0) * r.transpose();
    let hdop = (q_enu[(0, 0)] + q_enu[(1, 1)]).max(0.0).sqrt();
    let vdop = q_enu[(2, 2)].max(0.0).sqrt();

    Some(SolverResult {
        position,
        clock_bias: state[3],
        iterations,
        residuals: drho.iter().copied().collect(),
        gtg_inv,
        gdop,
        pdop,
        hdop,
        vdop,
    })
}

/// Build the geometry matrix G (n×4) and the residual vector Δρ at `state`.
fn design_matrix(meas: &[SatMeasurement], state: &DVector<f64>) -> (DMatrix<f64>, DVector<f64>) {
    let n = meas.len();
    let (x, y, z, cdt) = (state[0], state[1], state[2], state[3]);
    let mut g_flat = Vec::with_capacity(n * 4);
    let mut drho_vec = Vec::with_capacity(n);
    for m in meas {
        let dx = m.pos[0] - x;
        let dy = m.pos[1] - y;
        let dz = m.pos[2] - z;
        let rho = (dx * dx + dy * dy + dz * dz).sqrt();

        g_flat.push(-dx / rho);
        g_flat.push(-dy / rho);
        g_flat.push(-dz / rho);
        g_flat.push(1.0);

        drho_vec.push(m.pseudorange - (rho + cdt));
    }
    (
        DMatrix::from_row_slice(n, 4, &g_flat),
        DVector::from_vec(drho_vec),
    )
}

/// Receiver velocity solution from range-rate (Doppler) measurements.
///
/// With the same line-of-sight geometry matrix **G** already built for the
/// position solve, the velocity + clock-drift state `[vx, vy, vz, c·δf]` follows
/// from the linear system `G · v = y`, where `y` is the vector of raw
/// range-rates (m/s). The solution is closed-form: `v = (GᵀG)⁻¹ Gᵀ y` and
/// requires no iteration.
///
/// Returns `(ENU_velocity_mps, clock_drift_mps)`, or `None` when Cholesky
/// fails (< 4 measurements or degenerate geometry).
pub fn solve_velocity(
    meas: &[SatMeasurement],
    position: &[f64; 3],
    range_rates: &[f64],
) -> Option<([f64; 3], f64)> {
    let n = meas.len();
    if n < 4 {
        return None;
    }
    let mut g_flat = Vec::with_capacity(n * 4);
    let mut y = Vec::with_capacity(n);
    for (m, &rr) in meas.iter().zip(range_rates.iter()) {
        let dx = m.pos[0] - position[0];
        let dy = m.pos[1] - position[1];
        let dz = m.pos[2] - position[2];
        let rho = (dx * dx + dy * dy + dz * dz).sqrt();
        g_flat.push(-dx / rho);
        g_flat.push(-dy / rho);
        g_flat.push(-dz / rho);
        g_flat.push(1.0);
        y.push(rr);
    }
    let g = DMatrix::from_row_slice(n, 4, &g_flat);
    let gt = g.transpose();
    let gtg = &gt * &g;
    let y_vec = DVector::from_vec(y);
    let rhs = &gt * &y_vec;
    let v_ecef = gtg.cholesky()?.solve(&rhs);

    let geo = geodesy::ecef_to_geodetic(position);
    let r = geodesy::enu_rotation(geo.lat, geo.lon);
    let ve = nalgebra::Vector3::new(v_ecef[0], v_ecef[1], v_ecef[2]);
    let v_enu = r * ve;

    Some(([v_enu[0], v_enu[1], v_enu[2]], v_ecef[3]))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sphere_range(pos: &[f64; 3], sat: &[f64; 3]) -> f64 {
        let d = [sat[0] - pos[0], sat[1] - pos[1], sat[2] - pos[2]];
        (d[0].powi(2) + d[1].powi(2) + d[2].powi(2)).sqrt()
    }

    fn make_measurements(true_pos: &[f64; 3], clock_bias_m: f64) -> Vec<SatMeasurement> {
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
            .map(|sat| SatMeasurement {
                pos: *sat,
                pseudorange: sphere_range(true_pos, sat) + clock_bias_m,
            })
            .collect()
    }

    #[test]
    fn exact_ranges_converge_to_true_position() {
        let true_pos = [4_177_984.9_f64, 855_793.5, 4_727_443.1];
        let meas = make_measurements(&true_pos, 0.0);
        let result = solve(&meas).expect("solver should converge");

        let err = ((result.position[0] - true_pos[0]).powi(2)
            + (result.position[1] - true_pos[1]).powi(2)
            + (result.position[2] - true_pos[2]).powi(2))
        .sqrt();
        assert!(err < 1e-4, "position error = {} m", err);
        assert!(result.clock_bias.abs() < 1e-4, "clock bias = {}", result.clock_bias);
    }

    #[test]
    fn injected_clock_bias_recovered() {
        let true_pos = [4_177_984.9_f64, 855_793.5, 4_727_443.1];
        let bias_m = 300_000.0; // 1 ms * c
        let meas = make_measurements(&true_pos, bias_m);
        let result = solve(&meas).expect("solver should converge");

        let pos_err = ((result.position[0] - true_pos[0]).powi(2)
            + (result.position[1] - true_pos[1]).powi(2)
            + (result.position[2] - true_pos[2]).powi(2))
        .sqrt();
        assert!(pos_err < 1e-3, "position error = {} m", pos_err);
        assert!(
            (result.clock_bias - bias_m).abs() < 1e-3,
            "clock bias error = {} m",
            (result.clock_bias - bias_m).abs()
        );
    }

    #[test]
    fn fewer_than_4_measurements_returns_none() {
        let true_pos = [4_177_984.9_f64, 855_793.5, 4_727_443.1];
        let meas = make_measurements(&true_pos, 0.0);
        assert!(solve(&meas[..3]).is_none());
    }

    #[test]
    fn convergence_iteration_count_reasonable() {
        let true_pos = [4_177_984.9_f64, 855_793.5, 4_727_443.1];
        let meas = make_measurements(&true_pos, 0.0);
        let result = solve(&meas).unwrap();
        assert!(result.iterations <= 20, "iterations = {}", result.iterations);
    }

    #[test]
    fn dop_hierarchy_and_consistency() {
        let true_pos = [4_177_984.9_f64, 855_793.5, 4_727_443.1];
        let meas = make_measurements(&true_pos, 0.0);
        let r = solve(&meas).unwrap();
        // GDOP² = PDOP² + TDOP², PDOP² = HDOP² + VDOP² ⇒ GDOP ≥ PDOP ≥ HDOP.
        assert!(r.gdop >= r.pdop && r.pdop >= r.hdop, "G/P/H: {} {} {}", r.gdop, r.pdop, r.hdop);
        assert!(r.hdop > 0.0 && r.vdop > 0.0, "H/V: {} {}", r.hdop, r.vdop);
        let pdop_check = (r.hdop * r.hdop + r.vdop * r.vdop).sqrt();
        assert!(
            (r.pdop - pdop_check).abs() < 1e-9,
            "pdop {} vs sqrt(h²+v²) {}",
            r.pdop,
            pdop_check
        );
    }

    #[test]
    fn gtg_inv_is_symmetric_positive_diagonal() {
        let true_pos = [4_177_984.9_f64, 855_793.5, 4_727_443.1];
        let meas = make_measurements(&true_pos, 0.0);
        let r = solve(&meas).unwrap();
        for i in 0..4 {
            assert!(r.gtg_inv[(i, i)] > 0.0, "diag {} = {}", i, r.gtg_inv[(i, i)]);
            for j in 0..4 {
                assert!(
                    (r.gtg_inv[(i, j)] - r.gtg_inv[(j, i)]).abs() < 1e-12,
                    "asymmetry at ({}, {})",
                    i,
                    j
                );
            }
        }
    }
}
