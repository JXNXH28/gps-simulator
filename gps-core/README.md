# gps-core

GPS receiver simulation library in Rust. Parses real RINEX 2.11 navigation files, computes satellite positions via IS-GPS-200 orbital mechanics, models signal delays with a truth/model pseudorange pipeline, and solves for receiver position via NLS. Used by the `gps-simulator` binary crate.

## Modules

| Module | Purpose |
|--------|---------|
| `rinex` | RINEX 2.11 parser. Fixed-column field slicing handles adjacent-negative values like `1.23e-09-4.56e+00`. |
| `satellite` | IS-GPS-200 Table 20-IV orbital mechanics. Inputs: ephemeris + GPS time. Output: ECEF position, velocity, clock error. |
| `geodesy` | WGS-84 ECEF ↔ geodetic conversion (Bowring), ENU rotation frames. |
| `errors` | Klobuchar ionosphere, Saastamoinen troposphere (configurable humidity), Sagnac effect, geodetic elevation/azimuth. |
| `noise` | Receiver thermal noise, elevation-dependent multipath (RTCA DO-229, white or Gauss-Markov), SV clock/orbit residuals. |
| `pseudorange` | Earth-rotation (Sagnac) satellite position correction, L1 SV clock correction (−T_GD), representative Klobuchar coefficient set. |
| `solver` | NLS position solver. Normal equations via Cholesky decomposition, cold-start from Earth center. Returns covariance `(GᵀG)⁻¹` and GDOP/PDOP/HDOP/VDOP. |
| `stats` | Lanczos ln Γ, regularized incomplete gamma, exact chi-squared CDF/quantile. |
| `raim` | Chi-squared RAIM with iterative FDE and configurable false-alarm probability. Outputs HPL/VPL protection levels. |
| `engine` | Shared simulation engine: truth/model pseudorange pipeline, receiver clock model, fault injection (step/ramp), per-epoch `SimFrame` for frontends. |

## Pseudorange pipeline (truth vs. model)

The engine builds a raw pseudorange from physical truth and then applies the
same corrections a real receiver would, so realistic residual errors survive
into the solution:

```text
P_raw  = ρ + Sagnac + c·δt_rx − c·(δt_sv − T_GD) + I_true + T_true + noise + faults
P_corr = P_raw + c·(δt_sv − T_GD) − I_model − T_model   ← receiver corrections
```

- SV clock: truth = broadcast polynomial + relativistic + 1.5 m residual; correction = polynomial (always applied).
- Ionosphere: truth = fixed-TEC model; correction = Klobuchar (RINEX header, or a representative coefficient set). Removes ~half the delay RMS, like reality.
- Troposphere: truth = Saastamoinen at actual humidity; correction = Saastamoinen at 50%. The difference is the wet-delay error.
- Sagnac: included in the raw range; the solver models it via an Earth-rotation-corrected satellite position.
- Receiver clock: random initial offset (±1 ms) plus a slow random-walk drift.

Set `SimConfig::apply_corrections = false` to demonstrate an uncorrected
receiver (error becomes trop/iono-dominated, mostly vertical).

## Usage

```rust
use gps_core::engine::{SimConfig, SimEngine, Fault};
use gps_core::rinex;

let nav = rinex::parse("ephemeris/brdc3360.13n").unwrap();
let recv_pos = [4_177_984.9_f64, 855_793.5, 4_727_443.1]; // Munich, ECEF (m)

let mut eng = SimEngine::new(nav, SimConfig::default(), recv_pos, 50_400.0, 42);

// Single epoch
let frame = eng.snapshot().expect("need >= 4 satellites");
println!("Error: {:.2} m   GDOP: {:.2}", frame.error_m, frame.solution.gdop);
if let Some(r) = &frame.raim {
    println!("Fault detected: {}  HPL: {:.1} m", r.fault_detected, r.hpl);
}

// Inject a fault and step the simulation
eng.faults.insert(5, Fault::Step { bias_m: 100.0 });
for _ in 0..10 {
    if let Some(f) = eng.tick(0.1) {
        println!("t={:.0} err={:.2} m", f.gps_time_s, f.error_m);
    }
}
```

## Known Limitations

- RAIM FDE uses exhaustive-subset search (up to 3 simultaneous exclusions). Handles 2–3 faults reliably; four or more may still defeat it in poor geometry. The test suite validates single, double, and triple fault scenarios.
- Ionosphere truth is a fixed 14 TECU vertical model; there is no day-to-day or storm variability.
