//! # gps-core
//!
//! High-precision GPS receiver simulation library.
//!
//! Parses real-world RINEX 2.11 navigation files, computes satellite positions using
//! IS-GPS-200 orbital mechanics, models signal errors and delays, and solves for
//! receiver coordinates via iterative Non-Linear Least Squares.
//!
//! ## Modules
//!
//! | Module | Purpose |
//! |--------|---------|
//! | [`rinex`] | RINEX 2.11 navigation file parser |
//! | [`satellite`] | IS-GPS-200 satellite position and clock engine |
//! | [`geodesy`] | WGS-84 geodetic conversions and ENU frames |
//! | [`errors`] | Ionospheric, tropospheric, Sagnac, and relativistic models |
//! | [`noise`] | Stochastic receiver, multipath, and SV clock noise |
//! | [`pseudorange`] | Pseudorange assembly: Sagnac rotation, SV clock, Klobuchar set |
//! | [`solver`] | Non-Linear Least Squares position solver with DOPs |
//! | [`stats`] | Chi-squared CDF/quantile (incomplete gamma) |
//! | [`raim`] | Chi-squared RAIM with fault detection and exclusion |
//! | [`engine`] | Shared simulation engine (truth/model pseudorange pipeline) |
//!
//! ## Quick-start example
//!
//! ```rust,no_run
//! use gps_core::{rinex, satellite, errors, solver};
//!
//! // Load broadcast ephemeris
//! let nav = rinex::parse("ephemeris/brdc3360.13n").expect("failed to load RINEX");
//!
//! // Pick one ephemeris record
//! let eph = &nav.records[0];
//! let sim_t = eph.toe; // GPS seconds-of-week
//!
//! // Compute satellite ECEF state
//! let state = satellite::compute_sat_state(eph, sim_t);
//! println!("Sat pos: {:?}", state.pos);
//!
//! // Build a synthetic measurement (geometric range only)
//! let recv_pos = [4_177_984.9_f64, 855_793.5, 4_727_443.1];
//! let d = [state.pos[0]-recv_pos[0], state.pos[1]-recv_pos[1], state.pos[2]-recv_pos[2]];
//! let range = (d[0].powi(2) + d[1].powi(2) + d[2].powi(2)).sqrt();
//! let meas = solver::SatMeasurement {
//!     pos: state.pos,
//!     pseudorange: range,
//! };
//! ```

pub mod engine;
pub mod errors;
pub mod geodesy;
pub mod noise;
pub mod pseudorange;
pub mod raim;
pub mod rinex;
pub mod satellite;
pub mod solver;
pub mod stats;

