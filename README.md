# GPS Receiver Simulation

A GPS receiver simulation in Rust. It parses a real RINEX 2.11 broadcast navigation file, computes satellite positions from IS-GPS-200 orbital mechanics, models signal propagation errors, and solves for receiver position via Non-Linear Least Squares. Includes a real-time GUI with fault injection and RAIM integrity monitoring.

## Quick Start

```sh
# Decompress the ephemeris file (one-time step)
uncompress ephemeris/brdc3360.13n.Z

# Run the GUI
cargo run -- --gui

# Or run the CLI demo
cargo run
```

## What It Does

- Parses RINEX 2.11 GPS navigation files and selects the best ephemeris per satellite PRN.
- Computes satellite ECEF positions using IS-GPS-200 Table 20-IV: Kepler's equation via Newton-Raphson, second-order harmonic corrections, Earth-rotation transform.
- Models signal delays: Klobuchar ionosphere (from RINEX header parameters), Saastamoinen troposphere, Sagnac effect.
- Adds stochastic noise: receiver thermal noise, elevation-dependent multipath (RTCA DO-229), SV clock/orbit residuals.
- Solves for receiver ECEF position and clock bias via iterative NLS (normal equations, Cholesky decomposition).
- Runs chi-squared RAIM with iterative Fault Detection and Exclusion (FDE): excludes satellites one at a time until the test statistic drops below the threshold, or too few satellites remain. Outputs HPL/VPL protection levels.

## GUI Features

The GUI (`--gui`) runs a live simulation at adjustable speed and shows:

- Sky plot (azimuth/elevation polar view)
- Position scatter plot (East/North error vs. true position), with FDE-corrected position overlaid in green when RAIM recovers
- Position error over time, with the FDE-corrected error shown alongside the base GPS error
- Per-satellite ionospheric and tropospheric delay bars
- RAIM status: test statistic, threshold, HPL/VPL, excluded satellites, post-FDE position error
- Satellite table with per-satellite fault injection buttons (+100 m pseudorange bias)
- Simulated receiver movement (heading and speed controls)

## Project Structure

```
gps-simulator/         Cargo workspace
  gps-core/            Library crate: all simulation logic
    src/
      rinex.rs         RINEX 2.11 parser
      satellite.rs     IS-GPS-200 orbital mechanics
      errors.rs        Ionospheric, tropospheric, Sagnac, and geometry models
      noise.rs         Stochastic noise (receiver, multipath, SV clock)
      solver.rs        NLS position solver
      raim.rs          Chi-squared RAIM with iterative FDE and HPL/VPL
  gps-simulator/       Binary crate: CLI entry point and egui GUI
    src/
      main.rs          CLI demo (also dispatches to GUI)
      ui.rs            Real-time egui/eframe GUI
  ephemeris/           RINEX navigation data (GPS day 336, 2013)
```

## Running Tests

```sh
cargo test
```

33 tests across the solver, orbital mechanics, error models, noise, RINEX parser, and RAIM.

## Known Limitations

- **RAIM with simultaneous faults**: iterative FDE identifies and excludes one satellite per round, using residuals from the current (possibly still-corrupted) solution to find the next worst satellite. With multiple simultaneous faults this heuristic may pick the wrong satellite in a later round, leaving a corrupted fix that still fails the chi-squared test. Recovery degrades as the number of simultaneous faults increases. FDE is only shown in the GUI when the post-exclusion solution passes the integrity check.
- **Troposphere**: fixed 50% relative humidity; production use would need surface met data.
- **Ionosphere fallback**: 14 TECU fixed value when no Klobuchar parameters are in the RINEX header.
- **RAIM threshold**: only p_fa = 0.001 is tabulated; DOF > 7 uses a linear extrapolation.

## Dependencies

- `nalgebra` - matrix operations (geometry matrix, Cholesky solve, covariance rotation)
- `rand` / `rand_distr` - Gaussian noise sampling
- `eframe` / `egui` / `egui_plot` - real-time GUI

## Ephemeris Data

`ephemeris/brdc3360.13n.Z` is the broadcast navigation file for GPS day 336 of 2013, in Unix `compress` format. It contains 422 ephemeris records from 31 GPS satellites.
