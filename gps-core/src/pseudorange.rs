//! Pseudorange assembly helpers: Earth-rotation (Sagnac) geometry correction,
//! the L1 SV clock correction, and a representative Klobuchar parameter set.
//!
//! # Truth vs. model architecture
//!
//! [`crate::engine`] builds a *raw* pseudorange from physical truth (geometric
//! range + Sagnac + true SV clock + true iono/trop + noise), then applies the
//! same corrections a real receiver would — broadcast SV clock, Klobuchar
//! ionosphere, Saastamoinen troposphere — before handing the measurement to the
//! solver. Because truth and model differ (Klobuchar removes only ~50–60% of
//! the real ionosphere; the broadcast clock leaves residuals), realistic
//! residual errors survive into the position solution.

use crate::rinex::KlobucharParams;
use crate::satellite::{C, OMEGA_E};

/// Representative modest-activity Klobuchar coefficients (~2 m vertical L1
/// delay at mid latitudes, i.e. consistent with the ~14 TECU truth model in
/// [`crate::errors::iono_fallback`]).
///
/// Used as the receiver's broadcast ionosphere model when the RINEX file
/// carries no `IONOSPHERIC CORR` header (our `brdc3360.13n` doesn't). A real
/// receiver in that situation would fall back to parameters decoded from an
/// earlier navigation message. Values mirror typical broadcast sets; the
/// geometry-dependent mismatch against the truth model reproduces the
/// documented real-world behavior of Klobuchar removing roughly half (RMS) of
/// the ionospheric delay.
pub const KLOBUCHAR_TYPICAL: KlobucharParams = KlobucharParams {
    alpha: [1.0245e-08, 7.4506e-09, -5.9605e-08, -1.1921e-07],
    beta: [9.2160e+04, 6.5536e+04, -1.9661e+05, -3.2768e+05],
};

/// Rotate a satellite ECEF position at transmit time into the ECEF frame at
/// receive time, accounting for Earth's rotation during signal transit.
///
/// This is the standard receiver-side Sagnac/Earth-rotation handling: the
/// modeled geometric range `‖r_sat_rotated − r_rx‖` then matches a measured
/// range that physically includes the Sagnac effect (to first order, by
/// exactly [`crate::errors::sagnac_correction`]).
pub fn earth_rotation_corrected_pos(sat_pos: &[f64; 3], range_m: f64) -> [f64; 3] {
    let theta = OMEGA_E * range_m / C; // ω_e · τ, τ = signal flight time
    let (s, c) = theta.sin_cos();
    [
        c * sat_pos[0] + s * sat_pos[1],
        -s * sat_pos[0] + c * sat_pos[1],
        sat_pos[2],
    ]
}

/// SV clock correction (meters) the receiver applies to an L1 pseudorange.
///
/// IS-GPS-200 §20.3.3.3.3.1: the broadcast clock polynomial is referenced to
/// the L1/L2 ionosphere-free combination, so single-frequency L1 users correct
/// by (δt_sv − T_GD). The truth side subtracts this term from the raw
/// pseudorange; the correction adds it back.
pub fn sv_clock_correction_m(clock_err_s: f64, tgd_s: f64) -> f64 {
    (clock_err_s - tgd_s) * C
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::errors;

    const MUNICH: [f64; 3] = [4_177_984.9, 855_793.5, 4_727_443.1];

    fn range(a: &[f64; 3], b: &[f64; 3]) -> f64 {
        let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        (d[0].powi(2) + d[1].powi(2) + d[2].powi(2)).sqrt()
    }

    #[test]
    fn rotation_matches_sagnac_correction() {
        let sat = [15_000_000.0, 20_000_000.0, 10_000_000.0];
        let r0 = range(&sat, &MUNICH);
        let rot = earth_rotation_corrected_pos(&sat, r0);
        let r1 = range(&rot, &MUNICH);
        let sag = errors::sagnac_correction(&sat, &MUNICH);
        // First-order consistency; residual is O(θ²·ρ) ≈ 1e-4 m.
        assert!((r1 - r0 - sag).abs() < 1e-3, "r1-r0 = {:.6}, sag = {:.6}", r1 - r0, sag);
    }

    #[test]
    fn klobuchar_typical_plausible_delay() {
        // 45° N, 11° E, mid-elevation satellite, local afternoon: a few meters on L1.
        let d = errors::klobuchar_delay(
            &KLOBUCHAR_TYPICAL,
            45.0_f64.to_radians(),
            11.0_f64.to_radians(),
            45.0_f64.to_radians(),
            0.0,
            50_400.0,
        );
        assert!(d > 0.5 && d < 30.0, "delay = {} m", d);
    }

    #[test]
    fn sv_clock_correction_scales_by_c() {
        let m = sv_clock_correction_m(1e-6, 0.0);
        assert!((m - 299.792458).abs() < 1e-6, "m = {}", m);
    }
}
