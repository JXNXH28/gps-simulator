//! IS-GPS-200 satellite position and clock engine.
//!
//! Computes satellite ECEF state from broadcast ephemeris at a given GPS time,
//! following IS-GPS-200 Table 20-IV.

use crate::rinex::Ephemeris;

/// Earth gravitational parameter μ = GM (m³/s²).
pub const MU: f64 = 3.986005e14;

/// Earth rotation rate Ω_e (rad/s).
pub const OMEGA_E: f64 = 7.2921151467e-5;

/// Speed of light in vacuum (m/s).
pub const C: f64 = 2.99792458e8;

/// Relativistic clock correction constant F = −2√μ / c² (s/m^0.5).
const F: f64 = -4.442807633e-10;

/// ECEF state of a GPS satellite at a given epoch.
pub struct SatState {
    /// Satellite ECEF position [x, y, z] (meters).
    pub pos: [f64; 3],
    /// Satellite ECEF velocity [vx, vy, vz] (m/s), from a 1-second finite difference.
    pub vel: [f64; 3],
    /// Satellite clock error (seconds), including the relativistic periodic correction.
    /// af0 + af1*dt + af2*dt^2 + F*e*sqrt_a*sin(Ek), where dt = t - toc.
    pub clock_err: f64,
}

/// Compute satellite ECEF position from ephemeris (IS-GPS-200 Table 20-IV).
/// Returns (pos, sin_ek); sin_ek is used for the relativistic clock correction.
fn compute_sat_pos_only(eph: &Ephemeris, t: f64) -> ([f64; 3], f64) {
    let a = eph.sqrt_a * eph.sqrt_a;

    // ── Mean motion ─────────────────────────────────────────────────────────
    let n0 = (MU / (a * a * a)).sqrt();
    let n = n0 + eph.delta_n;

    // ── Time from ephemeris reference epoch (handle GPS week crossover) ──────
    let mut tk = t - eph.toe;
    if tk > 302_400.0 {
        tk -= 604_800.0;
    } else if tk < -302_400.0 {
        tk += 604_800.0;
    }

    // ── Mean anomaly ────────────────────────────────────────────────────────
    let mk = eph.m0 + n * tk;

    // ── Eccentric anomaly via Newton-Raphson (converges in < 5 iterations for GPS) ──
    let mut ek = mk;
    for _ in 0..10 {
        ek -= (ek - eph.e * ek.sin() - mk) / (1.0 - eph.e * ek.cos());
    }

    // ── True anomaly ────────────────────────────────────────────────────────
    let sin_ek = ek.sin();
    let cos_ek = ek.cos();
    let vk = f64::atan2((1.0 - eph.e * eph.e).sqrt() * sin_ek, cos_ek - eph.e);

    // ── Argument of latitude (before second-order harmonic corrections) ──────
    let phi_k = vk + eph.omega;
    let sin2phi = (2.0 * phi_k).sin();
    let cos2phi = (2.0 * phi_k).cos();

    // ── Second-order harmonic corrections ───────────────────────────────────
    let delta_u = eph.cus * sin2phi + eph.cuc * cos2phi;
    let delta_r = eph.crs * sin2phi + eph.crc * cos2phi;
    let delta_i = eph.cis * sin2phi + eph.cic * cos2phi;

    // ── Corrected orbital elements ───────────────────────────────────────────
    let uk = phi_k + delta_u;
    let rk = a * (1.0 - eph.e * cos_ek) + delta_r;
    let ik = eph.i0 + eph.idot * tk + delta_i;

    // ── Position in orbital plane ────────────────────────────────────────────
    let xkp = rk * uk.cos();
    let ykp = rk * uk.sin();

    // ── Corrected longitude of ascending node (Earth-rotation correction) ────
    let omega_k = eph.omega0 + (eph.omega_dot - OMEGA_E) * tk - OMEGA_E * eph.toe;

    // ── ECEF coordinates ─────────────────────────────────────────────────────
    let cos_ok = omega_k.cos();
    let sin_ok = omega_k.sin();
    let cos_ik = ik.cos();
    let x = xkp * cos_ok - ykp * cos_ik * sin_ok;
    let y = xkp * sin_ok + ykp * cos_ik * cos_ok;
    let z = ykp * ik.sin();

    ([x, y, z], sin_ek)
}

/// Compute satellite ECEF position, velocity, and clock error from broadcast ephemeris.
///
/// Implements IS-GPS-200 Table 20-IV. Velocity is derived via a 1-second finite
/// difference of position (accurate to ~1–2 m/s for GPS MEO orbits at ~3.87 km/s).
///
/// # Parameters
/// - `eph`: broadcast ephemeris record for the satellite
/// - `t`: GPS time of signal transmission (seconds-of-week)
///
/// # Returns
/// [`SatState`] containing ECEF position (m), velocity (m/s), and clock error (s).
///
/// # Example
/// ```rust,no_run
/// use gps_core::{rinex, satellite};
/// let nav = rinex::parse("ephemeris/brdc3360.13n").unwrap();
/// let eph = &nav.records[0];
/// let state = satellite::compute_sat_state(eph, eph.toe);
/// let r = (state.pos[0].powi(2) + state.pos[1].powi(2) + state.pos[2].powi(2)).sqrt();
/// assert!(r > 26.0e6 && r < 27.0e6); // GPS MEO orbit ~26,560 km
/// ```
pub fn compute_sat_state(eph: &Ephemeris, t: f64) -> SatState {
    let (pos, sin_ek) = compute_sat_pos_only(eph, t);
    let (pos1, _) = compute_sat_pos_only(eph, t + 1.0);
    let vel = [pos1[0] - pos[0], pos1[1] - pos[1], pos1[2] - pos[2]];

    // ── Satellite clock error ────────────────────────────────────────────────
    // Clock polynomial uses toc (time of clock), not toe.
    let mut clock_tc = t - eph.toc;
    if clock_tc > 302_400.0 {
        clock_tc -= 604_800.0;
    } else if clock_tc < -302_400.0 {
        clock_tc += 604_800.0;
    }
    let delta_rel = F * eph.e * eph.sqrt_a * sin_ek;
    let clock_err = eph.af0 + eph.af1 * clock_tc + eph.af2 * clock_tc * clock_tc + delta_rel;

    SatState {
        pos,
        vel,
        clock_err,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rinex;

    fn g29_first() -> rinex::Ephemeris {
        let nav = rinex::parse("../ephemeris/brdc3360.13n").unwrap();
        nav.records.into_iter().find(|r| r.prn == 29).unwrap()
    }

    #[test]
    fn orbital_radius_in_range() {
        let eph = g29_first();
        let state = compute_sat_state(&eph, eph.toe);
        let r = (state.pos[0].powi(2) + state.pos[1].powi(2) + state.pos[2].powi(2)).sqrt();
        // GPS orbit ≈ 26,560 km (MEO, ~26.56e6 m)
        assert!(r > 26.0e6 && r < 27.0e6, "orbital radius = {} m", r);
    }

    #[test]
    fn clock_err_close_to_af0_at_epoch() {
        let eph = g29_first();
        let state = compute_sat_state(&eph, eph.toc);
        // At t == toc: clock_err ≈ af0 + relativistic (small)
        assert!(
            (state.clock_err - eph.af0).abs() < 1e-6,
            "clock_err = {}",
            state.clock_err
        );
    }

    #[test]
    fn week_crossover_no_panic() {
        let eph = g29_first();
        let s1 = compute_sat_state(&eph, eph.toe + 400_000.0);
        let s2 = compute_sat_state(&eph, eph.toe - 400_000.0);
        assert!(s1.pos[0].is_finite());
        assert!(s2.pos[0].is_finite());
    }

    #[test]
    fn kepler_solver_convergence() {
        let nav = rinex::parse("../ephemeris/brdc3360.13n").unwrap();
        for eph in &nav.records {
            let state = compute_sat_state(eph, eph.toe);
            assert!(state.pos[0].is_finite());
        }
    }

    #[test]
    fn velocity_magnitude_in_gps_range() {
        let eph = g29_first();
        let state = compute_sat_state(&eph, eph.toe);
        let speed = (state.vel[0].powi(2) + state.vel[1].powi(2) + state.vel[2].powi(2)).sqrt();
        // GPS MEO satellites orbit at ~3.87 km/s
        assert!(speed > 3_000.0 && speed < 5_000.0, "speed = {} m/s", speed);
    }
}
