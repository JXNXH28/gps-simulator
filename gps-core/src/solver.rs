//! Non-Linear Least Squares GPS receiver position solver.
//!
//! Implements the standard GPS snapshot positioning algorithm using the normal
//! equations `Δx = (GᵀG)⁻¹ Gᵀ Δρ`, where **G** is the geometry (design) matrix
//! and **Δρ** is the pseudorange residual vector. Requires ≥4 measurements.

use nalgebra::{DMatrix, DVector};

/// A single satellite pseudorange measurement.
///
/// Input to [`solve`].
#[derive(Copy, Clone)]
pub struct SatMeasurement {
    /// Satellite ECEF position [x, y, z] (meters) at time of signal transmission.
    pub pos: [f64; 3],
    /// Satellite-clock-corrected pseudorange (meters).
    ///
    /// Should have the satellite clock bias (× c) already removed:
    /// `pseudorange_corrected = raw_pseudorange + clock_err × c`
    pub pseudorange: f64,
}

/// Output of the NLS position solver.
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

    let n = meas.len();
    let mut state = DVector::<f64>::zeros(4); // [X, Y, Z, cdt], initial guess = Earth center

    for iter in 0..50u32 {
        let x = state[0];
        let y = state[1];
        let z = state[2];
        let cdt = state[3];

        let mut g_flat = Vec::with_capacity(n * 4);
        let mut drho_vec = Vec::with_capacity(n);

        for m in meas {
            let dx = m.pos[0] - x;
            let dy = m.pos[1] - y;
            let dz = m.pos[2] - z;
            let rho = (dx * dx + dy * dy + dz * dz).sqrt();

            // G row: partial derivatives of predicted pseudorange w.r.t. [X, Y, Z, cdt]
            g_flat.push(-dx / rho);
            g_flat.push(-dy / rho);
            g_flat.push(-dz / rho);
            g_flat.push(1.0);

            drho_vec.push(m.pseudorange - (rho + cdt));
        }

        let g = DMatrix::from_row_slice(n, 4, &g_flat);
        let drho = DVector::from_vec(drho_vec);

        // Normal equations: (GᵀG) Δx = Gᵀ Δρ
        let gt = g.transpose();
        let gtg = &gt * &g;
        let rhs = &gt * &drho;

        // Cholesky is preferred for positive-definite GᵀG.
        let dx = gtg.cholesky()?.solve(&rhs);

        state += &dx;

        let pos_update = (dx[0].powi(2) + dx[1].powi(2) + dx[2].powi(2)).sqrt();
        if pos_update < 0.001 {
            let residuals = meas
                .iter()
                .map(|m| {
                    let d = [m.pos[0] - state[0], m.pos[1] - state[1], m.pos[2] - state[2]];
                    let rho = (d[0].powi(2) + d[1].powi(2) + d[2].powi(2)).sqrt();
                    m.pseudorange - (rho + state[3])
                })
                .collect();
            return Some(SolverResult {
                position: [state[0], state[1], state[2]],
                clock_bias: state[3],
                iterations: iter + 1,
                residuals,
            });
        }
    }

    None // failed to converge within 50 iterations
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
}
