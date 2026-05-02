//! Delay and geometry models for GPS pseudoranges.
//!
//! Covers Klobuchar ionosphere, Saastamoinen troposphere, Sagnac effect,
//! relativistic clock correction, and elevation/azimuth helpers.

use crate::rinex::KlobucharParams;
use crate::satellite::{C, OMEGA_E};
use std::f64::consts::PI;

/// Elevation angle of a satellite above the receiver's local horizontal plane.
///
/// Both positions in ECEF meters. Returns radians in [-pi/2, pi/2].
/// Uses the geocentric radial direction as "up" (~0.2 deg error vs. geodetic, fine for a 10 deg mask).
pub fn elevation_angle(sat: &[f64; 3], rec: &[f64; 3]) -> f64 {
    let rec_mag = (rec[0].powi(2) + rec[1].powi(2) + rec[2].powi(2)).sqrt();
    let los = [sat[0] - rec[0], sat[1] - rec[1], sat[2] - rec[2]];
    let los_mag = (los[0].powi(2) + los[1].powi(2) + los[2].powi(2)).sqrt();
    let dot = (los[0] * rec[0] + los[1] * rec[1] + los[2] * rec[2]) / (los_mag * rec_mag);
    dot.clamp(-1.0, 1.0).asin()
}

/// Azimuth of a satellite from the receiver's local North direction.
///
/// Returns azimuth in radians [0, 2π), measured clockwise from North.
/// Both positions in ECEF meters.
pub fn azimuth_angle(sat: &[f64; 3], rec: &[f64; 3]) -> f64 {
    let lat = f64::atan2(rec[2], (rec[0].powi(2) + rec[1].powi(2)).sqrt());
    let lon = f64::atan2(rec[1], rec[0]);
    let (slat, clat) = (lat.sin(), lat.cos());
    let (slon, clon) = (lon.sin(), lon.cos());
    let dx = sat[0] - rec[0];
    let dy = sat[1] - rec[1];
    let dz = sat[2] - rec[2];
    let east  = -slon * dx + clon * dy;
    let north = -slat * clon * dx - slat * slon * dy + clat * dz;
    f64::atan2(east, north).rem_euclid(2.0 * PI)
}

/// Sagnac effect correction (meters). Add to geometric range.
///
/// ECEF rotates while the signal is in flight; this accounts for that.
/// Typical magnitude: +-5 to 50 m depending on geometry.
pub fn sagnac_correction(sat: &[f64; 3], rec: &[f64; 3]) -> f64 {
    OMEGA_E / C * (sat[0] * rec[1] - sat[1] * rec[0])
}

/// Relativistic clock correction (seconds). Already included in `compute_sat_state`;
/// exposed here for standalone use. Formula: -F * e * sqrt_a * sin(Ek).
pub fn relativistic_correction(e: f64, sqrt_a: f64, ek: f64) -> f64 {
    -4.442807633e-10 * e * sqrt_a * ek.sin()
}

/// Saastamoinen tropospheric delay (meters). Assumes standard atmosphere and 50% humidity.
///
/// Dry and wet components combined, mapped to slant range via a Neill-style obliquity factor.
/// Good enough for simulation; real use would want surface met data.
pub fn tropospheric_delay(elevation: f64, height_m: f64) -> f64 {
    // Standard atmosphere (ISA lapse rates)
    let p = 1013.25 * (1.0 - 2.2557e-5 * height_m).powf(5.2568); // pressure (mbar)
    let t = 288.15 - 0.0065 * height_m;                            // temperature (K)
    // Water vapour pressure at 50% relative humidity (Magnus approximation)
    let e_w = 0.5 * 6.1078 * ((17.1 * (t - 273.15)) / (235.0 + (t - 273.15))).exp();
    let z_dry = 0.002277 * p;
    let z_wet = 0.002277 * (1255.0 / t + 0.05) * e_w;
    // Neill-style mapping function
    let m = 1.001 / (elevation.sin().powi(2) + 0.002001).sqrt();
    (z_dry + z_wet) * m
}

/// Ionospheric delay fallback when no Klobuchar parameters are in the RINEX header.
///
/// Uses a fixed 14 TECU (typical daytime mid-latitude L1), mapped to slant range.
pub fn iono_fallback(elevation: f64) -> f64 {
    const VTEC_M: f64 = 14.0 * 0.162; // 14 TECU × 0.162 m/TECU at L1
    let obliquity = (1.0 + 16.0 * (0.53 - elevation / PI).powi(3)).max(1.0);
    VTEC_M * obliquity
}

/// Klobuchar ionospheric delay (meters, L1) per IS-GPS-200 §20.3.3.5.2.5.
pub fn klobuchar_delay(
    params: &KlobucharParams,
    phi_u: f64,
    lambda_u: f64,
    elevation: f64,
    azimuth: f64,
    gps_time: f64,
) -> f64 {
    // Earth's central angle (semi-circles)
    let psi = 0.0137 / (elevation / PI + 0.11) - 0.022;

    // Subionospheric geodetic latitude (semi-circles), clamped to ±0.416
    let phi_i = (phi_u / PI + psi * azimuth.cos()).clamp(-0.416, 0.416);

    // Subionospheric longitude (semi-circles)
    let lambda_i = lambda_u / PI + psi * azimuth.sin() / (phi_i * PI).cos();

    // Geomagnetic latitude of subionospheric point (semi-circles)
    let phi_m = phi_i + 0.064 * ((lambda_i - 1.617) * PI).cos();

    // Local time at subionospheric point (seconds)
    let t_local = (4.32e4 * lambda_i + gps_time).rem_euclid(86400.0);

    // Amplitude and period of ionospheric variation
    let amp = params
        .alpha
        .iter()
        .enumerate()
        .map(|(n, a)| a * phi_m.powi(n as i32))
        .sum::<f64>()
        .max(0.0);
    let period = params
        .beta
        .iter()
        .enumerate()
        .map(|(n, b)| b * phi_m.powi(n as i32))
        .sum::<f64>()
        .max(72_000.0);

    // Obliquity factor (mapping from vertical to slant path)
    let f_obliq = 1.0 + 16.0 * (0.53 - elevation / PI).powi(3);

    // Ionospheric delay in seconds
    let x = 2.0 * PI * (t_local - 50_400.0) / period;
    let t_iono_s = if x.abs() < 1.57 {
        5e-9 + amp * (1.0 - x * x / 2.0 + x * x * x * x / 24.0)
    } else {
        5e-9
    };

    t_iono_s * f_obliq * C
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn elevation_angle_overhead() {
        let rec = [6_371_000.0_f64, 0.0, 0.0];
        let sat = [26_571_000.0_f64, 0.0, 0.0];
        let el = elevation_angle(&sat, &rec);
        assert!((el - PI / 2.0).abs() < 1e-10, "el = {} rad", el);
    }

    #[test]
    fn elevation_angle_horizon() {
        let rec = [6_371_000.0_f64, 0.0, 0.0];
        let sat = [6_371_000.0_f64, 26_571_000.0, 0.0];
        let el = elevation_angle(&sat, &rec);
        assert!(el.abs() < 1e-10, "el = {} rad (expected ~0)", el);
    }

    #[test]
    fn elevation_angle_range() {
        let rec = [4_177_984.9, 855_793.5, 4_727_443.1];
        for x in [-20_000_000.0_f64, 0.0, 20_000_000.0] {
            for z in [-15_000_000.0_f64, 15_000_000.0] {
                let sat = [x, 10_000_000.0, z];
                let el = elevation_angle(&sat, &rec);
                assert!(el >= -PI / 2.0 && el <= PI / 2.0);
            }
        }
    }

    #[test]
    fn sagnac_magnitude_reasonable() {
        let sat = [15_000_000.0_f64, 20_000_000.0, 10_000_000.0];
        let rec = [4_177_984.9, 855_793.5, 4_727_443.1];
        let s = sagnac_correction(&sat, &rec);
        assert!(s.abs() < 100.0, "Sagnac = {} m", s);
    }

    #[test]
    fn trop_decreases_with_height() {
        let el = PI / 4.0;
        let d0 = tropospheric_delay(el, 0.0);
        let d500 = tropospheric_delay(el, 500.0);
        let d3000 = tropospheric_delay(el, 3000.0);
        assert!(d0 > d500 && d500 > d3000, "d0={:.2} d500={:.2} d3000={:.2}", d0, d500, d3000);
    }

    #[test]
    fn trop_increases_at_low_elevation() {
        let h = 520.0;
        let d_low = tropospheric_delay(10.0_f64.to_radians(), h);
        let d_high = tropospheric_delay(70.0_f64.to_radians(), h);
        assert!(d_low > d_high * 3.0, "d_low={:.2} d_high={:.2}", d_low, d_high);
    }

    #[test]
    fn trop_positive_and_finite() {
        for el_deg in [10, 30, 45, 60, 90] {
            let d = tropospheric_delay((el_deg as f64).to_radians(), 520.0);
            assert!(d > 0.0 && d.is_finite(), "el={}° trop={:.3}", el_deg, d);
        }
    }

    #[test]
    fn iono_fallback_zenith_approx_2_3m() {
        let d = iono_fallback(PI / 2.0);
        assert!((d - 14.0 * 0.162).abs() < 0.1, "zenith iono = {:.3} m", d);
    }

    #[test]
    fn iono_fallback_increases_at_low_elevation() {
        let d_10 = iono_fallback(10.0_f64.to_radians());
        let d_90 = iono_fallback(PI / 2.0);
        assert!(d_10 > d_90 * 1.5, "d_10={:.2} d_90={:.2}", d_10, d_90);
    }

    #[test]
    fn klobuchar_zero_params_returns_baseline() {
        let params = KlobucharParams {
            alpha: [0.0; 4],
            beta: [0.0; 4],
        };
        let delay = klobuchar_delay(
            &params,
            48.0_f64.to_radians(),
            11.0_f64.to_radians(),
            45.0_f64.to_radians(),
            0.0,
            50_400.0,
        );
        assert!(delay > 1.0 && delay < 5.0, "delay = {} m", delay);
    }
}
