# GPS Receiver Simulation

A GPS receiver simulation in Rust. It parses a real RINEX 2.11 broadcast navigation file, computes satellite positions from IS-GPS-200 orbital mechanics, models signal propagation errors with a truth/model pseudorange pipeline, and solves for receiver position via Non-Linear Least Squares. Includes a real-time GUI with fault injection and RAIM integrity monitoring.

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
- Builds pseudoranges with a **truth vs. model** pipeline mirroring a real receiver: raw range includes SV clock, Sagnac, true ionosphere/troposphere and noise; the receiver then applies broadcast-clock, Klobuchar, and Saastamoinen corrections, so realistic residual errors drive the solution (corrections can be toggled to show their benefit).
- Models: Klobuchar ionosphere (RINEX header parameters, or a representative broadcast set), Saastamoinen troposphere (truth at configurable humidity vs. model at 50%), Sagnac via Earth-rotation-corrected satellite positions, receiver clock offset + drift.
- Adds stochastic noise: receiver thermal noise, elevation-dependent multipath (RTCA DO-229) with optional Gauss-Markov time correlation, SV clock/orbit residuals.
- Solves for receiver ECEF position and clock bias via iterative NLS (normal equations, Cholesky decomposition), reporting `(GᵀG)⁻¹` covariance and GDOP/PDOP/HDOP/VDOP in the geodetic ENU frame.
- Runs chi-squared RAIM with exact quantile thresholds (any false-alarm probability) and exhaustive-subset Fault Detection and Exclusion (up to 3 simultaneous faults). Outputs HPL/VPL protection levels.

## GUI Features

The GUI (`--gui`) runs a live simulation at adjustable speed and shows:

- **Sky plot** — azimuth/elevation polar view with elevation rings, mask circle, and per-satellite status coloring (tracked / faulted / excluded)
- **Position scatter plot** — East/North error vs. true position, with FDE-corrected position overlaid in green when RAIM recovers
- **Position error over time** — raw and smoothed, with the FDE-corrected error alongside
- **30-second RMS accuracy readout** (3D / horizontal / vertical)
- **Pseudorange residual bars** per satellite — inject a fault and watch one bar grow
- **Ionospheric/tropospheric delay bars** per satellite
- **Receiver clock estimate error** trace
- **RAIM status** — test statistic vs. threshold, HPL/VPL, excluded satellites, post-FDE position error, plus GDOP/PDOP/HDOP/VDOP and clock estimate vs. truth
- **Satellite table** — elevation/azimuth, truth vs. model delays, residuals, per-satellite quick fault injection
- **Settings panel** — elevation mask, humidity, noise sigmas, σ_UERE, false-alarm probability, correction toggles, multipath correlation time, movement controls
- **Fault injection** — step faults of any magnitude and slowly growing ramp faults (the hard case for snapshot RAIM), on any PRN, several at once
- **CSV export** of the full history
- Keyboard shortcuts: **Space** = run/pause, **R** = reset

## Project Structure

```
gps-simulator/         Cargo workspace
  gps-core/            Library crate: all simulation logic
    src/
      rinex.rs         RINEX 2.11 parser
      satellite.rs     IS-GPS-200 orbital mechanics
      geodesy.rs       WGS-84 geodetic conversions, ENU frames
      errors.rs        Ionospheric, tropospheric, Sagnac, and geometry models
      noise.rs         Stochastic noise (receiver, multipath, SV clock)
      pseudorange.rs   Sagnac rotation, SV clock correction, Klobuchar set
      solver.rs        NLS position solver with covariance and DOPs
      stats.rs         Chi-squared CDF/quantile (incomplete gamma)
      raim.rs          Chi-squared RAIM with iterative FDE and HPL/VPL
      engine.rs        Shared simulation engine (truth/model pipeline)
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

57 unit tests across the solver, orbital mechanics, error models, noise, RINEX parser, geodesy, statistics, RAIM, and the engine — including an A/B test showing corrections reduce the position error and fault-injection tests covering step and ramp faults.

## Known Limitations

- **RAIM with simultaneous faults**: the exhaustive-subset FDE searches all 1-, 2-, and 3-satellite exclusion subsets (bounded at 3 to keep latency negligible). Handles up to 2–3 simultaneous faults reliably; four or more can still defeat it, particularly in poor geometry.
- **Ionosphere truth**: fixed 14 TECU vertical model; no day-to-day or storm variability.
- **Snapshot solver**: no carrier smoothing or filtering; each epoch is independent (except the correlated multipath and clock drift processes).

## Dependencies

- `nalgebra` — matrix operations (geometry matrix, Cholesky solve, covariance rotation)
- `rand` / `rand_distr` — Gaussian noise sampling
- `chrono` — date handling in the RINEX parser
- `eframe` / `egui` / `egui_plot` — real-time GUI

## Ephemeris Data

`ephemeris/brdc3360.13n.Z` is the broadcast navigation file for GPS day 336 of 2013, in Unix `compress` format. It contains 422 ephemeris records from 31 GPS satellites.
