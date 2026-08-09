//! Shared simulation engine driving both the CLI and the GUI.
//!
//! One [`SimEngine::tick`] (or [`SimEngine::snapshot`]) per epoch produces a
//! [`SimFrame`] containing everything a frontend needs: corrected pseudoranges,
//! the NLS solution with DOPs, the RAIM verdict, per-satellite delay truth/model
//! values, and ENU position errors.
//!
//! # Pseudorange pipeline (truth vs. model)
//!
//! ```text
//! P_raw  = ρ + Sagnac + c·δt_rx − c·(δt_sv − T_GD) + I_true + T_true
//!          + multipath + thermal_noise + sv_residual + fault_bias
//! P_corr = P_raw + c·(δt_sv − T_GD)          ← always applied (broadcast clock)
//!                − I_model − T_model          ← if `apply_corrections`
//! ```
//!
//! `I_true` comes from a fixed-TEC model, `I_model` from Klobuchar (RINEX
//! header parameters, or [`crate::pseudorange::KLOBUCHAR_TYPICAL`] when absent);
//! `T_true` uses the configured humidity, `T_model` the standard 50%. The
//! truth/model mismatch is the realistic residual error a real receiver sees.

use std::collections::HashMap;

use rand::{Rng, SeedableRng};
use rand_distr::Distribution;

use crate::satellite::C;
use crate::{errors, geodesy, noise, pseudorange, raim, rinex, satellite, solver};

/// Simulation parameters. All fields are plain data; mutate freely between
/// epochs (the GUI binds sliders directly to these).
#[derive(Clone)]
pub struct SimConfig {
    /// Simulated GPS seconds advanced per wall-clock second.
    pub sim_speed: f64,
    /// Elevation mask (degrees). Satellites below this are dropped.
    pub elevation_mask_deg: f64,
    /// Apply Klobuchar/Saastamoinen iono/trop corrections like a real receiver.
    pub apply_corrections: bool,
    /// Actual relative humidity (0–1) used for the trop *truth*. The correction
    /// model always assumes 50%, so the difference is the wet-delay error.
    pub humidity: f64,
    /// Receiver thermal noise 1σ (meters).
    pub sigma_thermal: f64,
    /// SV clock/orbit residual 1σ (meters).
    pub sigma_sv: f64,
    /// Enable multipath noise.
    pub multipath_enabled: bool,
    /// Multipath correlation time τ (seconds). 0 → white noise per epoch.
    pub multipath_tau_s: f64,
    /// Simulate a receiver clock (random initial offset ±1 ms + slow drift).
    pub receiver_clock: bool,
    /// UERE 1σ (meters) used by RAIM for the chi-squared test and HPL/VPL.
    pub sigma_uere: f64,
    /// RAIM false-alarm probability.
    pub p_fa: f64,
    /// Range-rate (Doppler) measurement noise 1σ (m/s).
    pub sigma_doppler: f64,
    /// Receiver movement master switch.
    pub movement_enabled: bool,
    /// Ground speed (m/s) when movement is enabled.
    pub movement_speed_ms: f64,
    /// Heading (degrees, clockwise from North).
    pub movement_heading_deg: f64,
}

impl Default for SimConfig {
    fn default() -> Self {
        Self {
            sim_speed: 30.0,
            elevation_mask_deg: 10.0,
            apply_corrections: true,
            humidity: 0.7,
            sigma_thermal: 0.3,
            sigma_sv: 1.5,
            multipath_enabled: true,
            multipath_tau_s: 90.0,
            receiver_clock: true,
            sigma_uere: 3.0,
            p_fa: 1e-3,
            sigma_doppler: 0.05,
            movement_enabled: false,
            movement_speed_ms: 0.0,
            movement_heading_deg: 0.0,
        }
    }
}

/// Pseudorange fault injected on a single satellite.
#[derive(Debug, Clone, Copy)]
pub enum Fault {
    /// Constant bias (meters).
    Step {
        /// Bias magnitude (meters), sign included.
        bias_m: f64,
    },
    /// Bias growing linearly from `bias0_m` at `rate_mps` starting at `start_s`
    /// (GPS seconds-of-week). The hard case for snapshot RAIM.
    Ramp {
        /// Bias at `start_s` (meters).
        bias0_m: f64,
        /// Growth rate (meters per second).
        rate_mps: f64,
        /// Ramp start time (GPS SOW).
        start_s: f64,
    },
}

impl Fault {
    /// Fault bias (meters) at the given GPS time.
    pub fn bias_at(&self, t: f64) -> f64 {
        match *self {
            Fault::Step { bias_m } => bias_m,
            Fault::Ramp {
                bias0_m,
                rate_mps,
                start_s,
            } => {
                if t >= start_s {
                    bias0_m + rate_mps * (t - start_s)
                } else {
                    0.0
                }
            }
        }
    }
}

/// Per-satellite data for one epoch.
#[derive(Clone)]
pub struct SatFrame {
    /// Satellite PRN.
    pub prn: u32,
    /// Elevation above the geodetic horizon (degrees).
    pub elevation_deg: f64,
    /// Azimuth clockwise from North (degrees).
    pub azimuth_deg: f64,
    /// True ionospheric delay applied to the raw pseudorange (meters).
    pub iono_true_m: f64,
    /// Klobuchar model delay the receiver subtracts (meters).
    pub iono_model_m: f64,
    /// True tropospheric delay at the configured humidity (meters).
    pub trop_true_m: f64,
    /// Saastamoinen model delay at 50% humidity (meters).
    pub trop_model_m: f64,
    /// Post-fit pseudorange residual from the base solution (meters).
    pub residual_m: f64,
    /// Whether iterative FDE excluded this satellite this epoch.
    pub excluded: bool,
    /// Fault bias applied this epoch (meters, 0 if none).
    pub fault_bias_m: f64,
    /// Satellite ECEF velocity at transmit time (m/s). Used for the Doppler velocity solution.
    pub sat_vel: [f64; 3],
}

/// RAIM summary for one epoch.
#[derive(Clone)]
pub struct RaimFrame {
    /// Chi-squared test tripped.
    pub fault_detected: bool,
    /// Test statistic SS.
    pub test_statistic: f64,
    /// Chi-squared threshold at the configured p_fa.
    pub threshold: f64,
    /// Horizontal Protection Level (meters).
    pub hpl: f64,
    /// Vertical Protection Level (meters).
    pub vpl: f64,
}

/// Everything a frontend needs for one epoch.
#[derive(Clone)]
pub struct SimFrame {
    /// GPS seconds-of-week of this epoch.
    pub gps_time_s: f64,
    /// Per-satellite data, sorted by PRN.
    pub sats: Vec<SatFrame>,
    /// NLS solution (position, clock, DOPs, residuals, covariance).
    pub solution: solver::SolverResult,
    /// 3D position error magnitude (meters).
    pub error_m: f64,
    /// Position error in local ENU (meters).
    pub error_enu: [f64; 3],
    /// RAIM verdict, `None` when fewer than 5 satellites are visible.
    pub raim: Option<RaimFrame>,
    /// Post-FDE position error in ENU, when FDE recovered a clean solution.
    pub fde_enu: Option<[f64; 3]>,
    /// Post-FDE 3D position error magnitude.
    pub fde_error_m: Option<f64>,
    /// Simulated receiver clock bias truth (seconds).
    pub receiver_clock_truth_s: f64,
    /// Estimated receiver ENU velocity from Doppler (m/s). None if < 4 measurements.
    pub vel_enu: Option<[f64; 3]>,
    /// Estimated receiver speed (m/s).
    pub speed_mps: Option<f64>,
    /// Estimated receiver clock frequency drift (m/s).
    pub vel_clock_drift_mps: Option<f64>,
}

/// The simulation engine. Owns the ephemeris data, RNG, and receiver state.
pub struct SimEngine {
    /// Live configuration; mutate between epochs at will.
    pub config: SimConfig,
    /// True receiver ECEF position (meters). Moves when movement is enabled.
    pub true_pos: [f64; 3],
    /// Active faults, keyed by PRN.
    pub faults: HashMap<u32, Fault>,
    nav: rinex::RinexNav,
    sim_t: f64,
    clock_bias_s: f64,
    rng: rand::rngs::StdRng,
    multipath_state: HashMap<u32, f64>,
    initial_pos: [f64; 3],
    initial_sim_t: f64,
    seed: u64,
}

impl SimEngine {
    /// Create an engine. `sim_t` in GPS seconds-of-week; `seed` makes all
    /// stochastic draws reproducible.
    pub fn new(
        nav: rinex::RinexNav,
        config: SimConfig,
        true_pos: [f64; 3],
        sim_t: f64,
        seed: u64,
    ) -> Self {
        let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
        let clock_bias_s = if config.receiver_clock {
            rng.gen_range(-1e-3..1e-3)
        } else {
            0.0
        };
        Self {
            config,
            true_pos,
            faults: HashMap::new(),
            nav,
            sim_t,
            clock_bias_s,
            rng,
            multipath_state: HashMap::new(),
            initial_pos: true_pos,
            initial_sim_t: sim_t,
            seed,
        }
    }

    /// Current GPS time (seconds-of-week).
    pub fn sim_time(&self) -> f64 {
        self.sim_t
    }

    /// Set GPS time (seconds-of-week).
    pub fn set_sim_time(&mut self, t: f64) {
        self.sim_t = t;
    }

    /// True receiver clock bias (seconds).
    pub fn receiver_clock_truth_s(&self) -> f64 {
        self.clock_bias_s
    }

    /// Re-seed the RNG and reset stochastic state (multipath memory, receiver
    /// clock). Two engines with the same seed and config produce identical
    /// frames; combined with a config change this gives a clean A/B comparison.
    pub fn reseed(&mut self) {
        self.rng = rand::rngs::StdRng::seed_from_u64(self.seed);
        self.multipath_state.clear();
        self.clock_bias_s = if self.config.receiver_clock {
            self.rng.gen_range(-1e-3..1e-3)
        } else {
            0.0
        };
    }

    /// Full reset: position, time, faults, RNG.
    pub fn reset(&mut self) {
        self.true_pos = self.initial_pos;
        self.sim_t = self.initial_sim_t;
        self.faults.clear();
        self.reseed();
    }

    /// Advance the simulation by `dt_real` wall-clock seconds (scaled by
    /// `config.sim_speed`) and produce a frame. Returns `None` when fewer than
    /// 4 satellites are visible or the solver fails.
    pub fn tick(&mut self, dt_real: f64) -> Option<SimFrame> {
        self.run_epoch(dt_real, true)
    }

    /// Produce a frame at the current time without advancing (CLI use).
    pub fn snapshot(&mut self) -> Option<SimFrame> {
        self.run_epoch(0.0, false)
    }

    fn run_epoch(&mut self, dt_real: f64, advance: bool) -> Option<SimFrame> {
        let cfg = self.config.clone();
        let dt_sim = if advance { cfg.sim_speed * dt_real } else { 0.0 };

        if advance {
            // ── Receiver movement (wall-clock dt: physical speed is independent
            //    of the simulation rate) ─────────────────────────────────────
            if cfg.movement_enabled && cfg.movement_speed_ms > 0.0 {
                let geo = geodesy::ecef_to_geodetic(&self.true_pos);
                let hr = cfg.movement_heading_deg.to_radians();
                let ve = cfg.movement_speed_ms * hr.sin();
                let vn = cfg.movement_speed_ms * hr.cos();
                let (sl, cl) = geo.lon.sin_cos();
                let (sp, cp) = geo.lat.sin_cos();
                let vx = -sl * ve - sp * cl * vn;
                let vy = cl * ve - sp * sl * vn;
                let vz = cp * vn;
                self.true_pos[0] += vx * dt_real;
                self.true_pos[1] += vy * dt_real;
                self.true_pos[2] += vz * dt_real;
            }
            // Wrap within one GPS day to stay within ephemeris fit intervals.
            self.sim_t = (self.sim_t + dt_sim).rem_euclid(86_400.0);

            // ── Receiver clock random-walk drift ────────────────────────────
            if cfg.receiver_clock {
                let w: f64 = rand_distr::Normal::new(0.0, 1.0)
                    .unwrap()
                    .sample(&mut self.rng);
                self.clock_bias_s += w * 1e-10 * dt_sim.max(0.0).sqrt();
            }
        }

        let geo_rx = geodesy::ecef_to_geodetic(&self.true_pos);
        let mask = cfg.elevation_mask_deg.to_radians();

        // ── Best ephemeris per PRN (closest toe to now) ─────────────────────
        let mut best: HashMap<u32, &rinex::Ephemeris> = HashMap::new();
        for eph in &self.nav.records {
            let entry = best.entry(eph.prn).or_insert(eph);
            if (eph.toe - self.sim_t).abs() < (entry.toe - self.sim_t).abs() {
                *entry = eph;
            }
        }
        // Sort by PRN so RNG draw order is deterministic.
        let mut ephs: Vec<&rinex::Ephemeris> = best.values().copied().collect();
        ephs.sort_by_key(|e| e.prn);

        let klobuchar = self
            .nav
            .klobuchar
            .as_ref()
            .unwrap_or(&pseudorange::KLOBUCHAR_TYPICAL);

        let mut measurements: Vec<solver::SatMeasurement> = Vec::new();
        let mut sats: Vec<SatFrame> = Vec::new();

        for eph in ephs {
            let state = satellite::compute_sat_state(eph, self.sim_t);
            let elev = errors::elevation_angle(&state.pos, &self.true_pos);
            if elev < mask {
                continue;
            }
            let azim = errors::azimuth_angle(&state.pos, &self.true_pos);

            let dx = state.pos[0] - self.true_pos[0];
            let dy = state.pos[1] - self.true_pos[1];
            let dz = state.pos[2] - self.true_pos[2];
            let geo_range = (dx * dx + dy * dy + dz * dz).sqrt();

            let sagnac = errors::sagnac_correction(&state.pos, &self.true_pos);

            // Ionosphere: truth from fixed-TEC model; model from Klobuchar.
            let iono_true = errors::iono_fallback(elev);
            let iono_model =
                errors::klobuchar_delay(klobuchar, geo_rx.lat, geo_rx.lon, elev, azim, self.sim_t);

            // Troposphere: truth at actual humidity; model at standard 50%.
            let trop_true =
                errors::tropospheric_delay_with_humidity(elev, geo_rx.height, cfg.humidity);
            let trop_model = errors::tropospheric_delay(elev, geo_rx.height);

            // Stochastic terms.
            let thermal = noise::receiver_noise(cfg.sigma_thermal, &mut self.rng);
            let mp = if cfg.multipath_enabled {
                let sigma = noise::multipath_sigma(elev);
                if cfg.multipath_tau_s > 0.0 {
                    let alpha = (-dt_sim / cfg.multipath_tau_s).exp();
                    let x = match self.multipath_state.get(&eph.prn) {
                        Some(&prev) => noise::gauss_markov(prev, sigma, alpha, &mut self.rng),
                        None => noise::gauss_markov_init(sigma, &mut self.rng),
                    };
                    self.multipath_state.insert(eph.prn, x);
                    x
                } else {
                    noise::multipath(elev, &mut self.rng)
                }
            } else {
                0.0
            };
            let sv_res = noise::sv_clock_orbit(cfg.sigma_sv, &mut self.rng);

            // L1 SV clock correction: broadcast polynomial + relativistic − T_GD.
            let sv_corr_m = pseudorange::sv_clock_correction_m(state.clock_err, eph.tgd);
            let rx_clock_m = if cfg.receiver_clock {
                self.clock_bias_s * C
            } else {
                0.0
            };
            let fault = self
                .faults
                .get(&eph.prn)
                .map(|f| f.bias_at(self.sim_t))
                .unwrap_or(0.0);

            // Raw pseudorange (physical truth) → corrected (receiver view).
            let p_raw = geo_range
                + sagnac
                + rx_clock_m
                - sv_corr_m
                + iono_true
                + trop_true
                + mp
                + thermal
                + sv_res
                + fault;
            let p_corr = if cfg.apply_corrections {
                p_raw + sv_corr_m - iono_model - trop_model
            } else {
                p_raw + sv_corr_m
            };

            // The solver models the geometric range with the Earth-rotation-
            // corrected satellite position, matching the Sagnac term above.
            let solver_pos = pseudorange::earth_rotation_corrected_pos(&state.pos, geo_range);

            measurements.push(solver::SatMeasurement {
                pos: solver_pos,
                pseudorange: p_corr,
            });
            sats.push(SatFrame {
                prn: eph.prn,
                elevation_deg: elev.to_degrees(),
                azimuth_deg: azim.to_degrees(),
                iono_true_m: iono_true,
                iono_model_m: iono_model,
                trop_true_m: trop_true,
                trop_model_m: trop_model,
                residual_m: 0.0,
                excluded: false,
                fault_bias_m: fault,
                sat_vel: state.vel,
            });
        }

        // Drop multipath memory for satellites that left view.
        self.multipath_state
            .retain(|prn, _| sats.iter().any(|s| s.prn == *prn));

        if measurements.len() < 4 {
            return None;
        }
        let sol = solver::solve(&measurements)?;

        // ── Doppler velocity solution ────────────────────────────────────
        let v_recv_ecef = if cfg.movement_enabled && cfg.movement_speed_ms > 0.0 {
            let hr = cfg.movement_heading_deg.to_radians();
            let ve = cfg.movement_speed_ms * hr.sin();
            let vn = cfg.movement_speed_ms * hr.cos();
            let (sl, cl) = geo_rx.lon.sin_cos();
            let (sp, cp) = geo_rx.lat.sin_cos();
            [
                -sl * ve - sp * cl * vn,
                cl * ve - sp * sl * vn,
                cp * vn,
            ]
        } else {
            [0.0, 0.0, 0.0]
        };
        let mut range_rates = Vec::with_capacity(measurements.len());
        for (m, sf) in measurements.iter().zip(sats.iter()) {
            let dx = m.pos[0] - sol.position[0];
            let dy = m.pos[1] - sol.position[1];
            let dz = m.pos[2] - sol.position[2];
            let rho = (dx * dx + dy * dy + dz * dz).sqrt();
            let los = [dx / rho, dy / rho, dz / rho];
            // Raw measured range-rate (geometric + clock + noise).
            let raw_rr = los[0] * (sf.sat_vel[0] - v_recv_ecef[0])
                + los[1] * (sf.sat_vel[1] - v_recv_ecef[1])
                + los[2] * (sf.sat_vel[2] - v_recv_ecef[2])
                + noise::doppler_noise(cfg.sigma_doppler, &mut self.rng);
            // Subtract the known satellite velocity contribution so the solver
            // only sees the receiver velocity + clock drift residual.
            let sat_rate = los[0] * sf.sat_vel[0] + los[1] * sf.sat_vel[1] + los[2] * sf.sat_vel[2];
            range_rates.push(raw_rr - sat_rate);
        }
        let (vel_enu, speed_mps, vel_clock_drift) =
            if let Some((venu, vcd)) =
                solver::solve_velocity(&measurements, &sol.position, &range_rates)
            {
                (
                    Some(venu),
                    Some((venu[0].powi(2) + venu[1].powi(2) + venu[2].powi(2)).sqrt()),
                    Some(vcd),
                )
            } else {
                (None, None, None)
            };

        for (i, sf) in sats.iter_mut().enumerate() {
            sf.residual_m = sol.residuals[i];
        }

        let delta = [
            sol.position[0] - self.true_pos[0],
            sol.position[1] - self.true_pos[1],
            sol.position[2] - self.true_pos[2],
        ];
        let error_enu = geodesy::ecef_to_enu(delta, &self.true_pos);
        let error_m = (delta[0].powi(2) + delta[1].powi(2) + delta[2].powi(2)).sqrt();

        let mut raim_frame = None;
        let mut fde_enu = None;
        let mut fde_error_m = None;

        if let Some(r) = raim::check(&measurements, &sol, cfg.sigma_uere, cfg.p_fa) {
            for &idx in &r.excluded_indices {
                sats[idx].excluded = true;
            }
            if let Some(fde) = &r.fde_solution {
                let fd = [
                    fde.position[0] - self.true_pos[0],
                    fde.position[1] - self.true_pos[1],
                    fde.position[2] - self.true_pos[2],
                ];
                let fe = geodesy::ecef_to_enu(fd, &self.true_pos);
                fde_enu = Some(fe);
                fde_error_m = Some((fd[0].powi(2) + fd[1].powi(2) + fd[2].powi(2)).sqrt());
            }
            raim_frame = Some(RaimFrame {
                fault_detected: r.fault_detected,
                test_statistic: r.test_statistic,
                threshold: r.threshold,
                hpl: r.hpl,
                vpl: r.vpl,
            });
        }

        Some(SimFrame {
            gps_time_s: self.sim_t,
            sats,
            solution: sol,
            error_m,
            error_enu,
            raim: raim_frame,
            fde_enu,
            fde_error_m,
            receiver_clock_truth_s: self.clock_bias_s,
            vel_enu,
            speed_mps,
            vel_clock_drift_mps: vel_clock_drift,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const MUNICH: [f64; 3] = [4_177_984.9, 855_793.5, 4_727_443.1];
    const SIM_T: f64 = 50_400.0;

    fn engine(cfg: SimConfig) -> SimEngine {
        let nav = rinex::parse("../ephemeris/brdc3360.13n").unwrap();
        SimEngine::new(nav, cfg, MUNICH, SIM_T, 42)
    }

    #[test]
    fn snapshot_produces_solution() {
        let mut eng = engine(SimConfig::default());
        let frame = eng.snapshot().expect("should produce a frame");
        assert!(frame.sats.len() >= 5, "sats = {}", frame.sats.len());
        assert!(frame.error_m < 50.0, "error = {} m", frame.error_m);
        assert!(frame.solution.gdop > 1.0 && frame.solution.gdop < 20.0);
    }

    #[test]
    fn corrections_reduce_position_error() {
        let mut eng = engine(SimConfig::default());
        let on = eng.snapshot().unwrap().error_m;

        eng.config.apply_corrections = false;
        eng.reseed(); // identical noise draws for a clean A/B
        let off = eng.snapshot().unwrap().error_m;

        assert!(
            on < off,
            "corrections on ({:.2} m) should beat off ({:.2} m)",
            on,
            off
        );
    }

    #[test]
    fn same_seed_same_frame() {
        let mut e1 = engine(SimConfig::default());
        let mut e2 = engine(SimConfig::default());
        let f1 = e1.snapshot().unwrap();
        let f2 = e2.snapshot().unwrap();
        assert_eq!(f1.sats.len(), f2.sats.len());
        assert!((f1.error_m - f2.error_m).abs() < 1e-12);
    }

    #[test]
    fn injected_fault_is_detected_and_excluded() {
        let mut eng = engine(SimConfig::default());
        let prn = eng.snapshot().unwrap().sats[0].prn;
        eng.reseed();
        eng.faults.insert(prn, Fault::Step { bias_m: 100.0 });
        let frame = eng.snapshot().unwrap();
        let raim = frame.raim.expect("RAIM should run");
        assert!(raim.fault_detected, "fault on G{:02} not detected", prn);
        let excluded: Vec<u32> = frame
            .sats
            .iter()
            .filter(|s| s.excluded)
            .map(|s| s.prn)
            .collect();
        assert!(excluded.contains(&prn), "excluded = {:?}", excluded);
        assert!(frame.fde_error_m.unwrap() < 20.0);
    }

    #[test]
    fn ramp_fault_grows_over_time() {
        let mut eng = engine(SimConfig::default());
        let prn = eng.snapshot().unwrap().sats[0].prn;
        eng.faults.insert(
            prn,
            Fault::Ramp {
                bias0_m: 0.0,
                rate_mps: 1.0,
                start_s: SIM_T,
            },
        );
        // Step the sim clock manually; snapshot does not advance time.
        eng.set_sim_time(SIM_T + 60.0);
        let frame = eng.snapshot().unwrap();
        let sat = frame.sats.iter().find(|s| s.prn == prn).unwrap();
        assert!(
            (sat.fault_bias_m - 60.0).abs() < 1.0,
            "bias = {} m after 60 s",
            sat.fault_bias_m
        );
    }

    #[test]
    fn tick_advances_time_and_stays_finite() {
        let mut eng = engine(SimConfig::default());
        for _ in 0..50 {
            if let Some(f) = eng.tick(0.05) {
                assert!(f.error_m.is_finite());
            }
        }
        assert!(eng.sim_time() > SIM_T);
    }
}
