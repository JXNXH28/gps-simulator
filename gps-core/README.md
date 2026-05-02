# gps-core

GPS receiver simulation library in Rust. Parses real RINEX 2.11 navigation files, computes satellite positions via IS-GPS-200 orbital mechanics, models signal delays, and solves for receiver position via NLS. Used by the `gps-simulator` binary crate.

## Modules

| Module | Purpose |
|--------|---------|
| `rinex` | RINEX 2.11 parser. Fixed-column field slicing handles adjacent-negative values like `1.23e-09-4.56e+00`. |
| `satellite` | IS-GPS-200 Table 20-IV orbital mechanics. Inputs: ephemeris + GPS time. Output: ECEF position and clock error. |
| `errors` | Klobuchar ionosphere, Saastamoinen troposphere, Sagnac effect, elevation/azimuth geometry helpers. |
| `noise` | Receiver thermal noise, elevation-dependent multipath (RTCA DO-229), SV clock/orbit residuals. |
| `solver` | NLS position solver. Normal equations via Cholesky decomposition, cold-start from Earth center. |
| `raim` | Chi-squared RAIM with iterative FDE. Excludes satellites one at a time until the test passes or too few remain. Outputs HPL/VPL protection levels. |

## Usage

```rust
use std::collections::HashMap;
use gps_core::{errors, rinex, satellite, solver, raim};

let nav = rinex::parse("ephemeris/brdc3360.13n").unwrap();
let sim_t = 50_400.0_f64; // GPS seconds-of-week
let recv_pos = [4_177_984.9_f64, 855_793.5, 4_727_443.1]; // Munich, ECEF (m)

// Pick best ephemeris per PRN
let mut best: HashMap<u32, &rinex::Ephemeris> = HashMap::new();
for eph in &nav.records {
    let e = best.entry(eph.prn).or_insert(eph);
    if (eph.toe - sim_t).abs() < (e.toe - sim_t).abs() { *e = eph; }
}

// Build synthetic measurements
let mut meas: Vec<solver::SatMeasurement> = Vec::new();
for eph in best.values() {
    let state = satellite::compute_sat_state(eph, sim_t);
    let elev = errors::elevation_angle(&state.pos, &recv_pos);
    if elev < 10.0_f64.to_radians() { continue; }

    let dx = state.pos[0] - recv_pos[0];
    let dy = state.pos[1] - recv_pos[1];
    let dz = state.pos[2] - recv_pos[2];
    let range = (dx*dx + dy*dy + dz*dz).sqrt();
    let iono = errors::iono_fallback(elev);
    let trop = errors::tropospheric_delay(elev, 520.0);

    meas.push(solver::SatMeasurement { pos: state.pos, pseudorange: range + iono + trop });
}

// Solve position
let sol = solver::solve(&meas).expect("need >= 4 satellites");
println!("ECEF: {:?}", sol.position);

// RAIM integrity check
if let Some(r) = raim::check(&meas, &sol, 2.0, 0.001) {
    println!("Fault detected: {}  HPL: {:.1} m  VPL: {:.1} m", r.fault_detected, r.hpl, r.vpl);
    if let Some(fde) = r.fde_solution {
        println!("FDE position: {:?}  (excluded: {:?})", fde.position, r.excluded_indices);
    }
}
```

## Known Limitations

- RAIM iterative FDE can misidentify faults when multiple satellites are simultaneously biased, because each round's residuals come from a solution that may still be corrupted. Recovery is not guaranteed for more than one simultaneous fault.
- Troposphere model uses fixed humidity; RAIM threshold table only covers DOF up to 7.
