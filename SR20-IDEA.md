# Cirrus SR20 GPS Simulation — Project Brief

A realistic GPS receiver simulation powering a Cirrus SR20 / Garmin Perspective
(G1000) avionics suite. The GPS engine — position solver, Doppler velocity,
integrity monitoring, and fault injection — already exists. The remaining work
is plumbing the engine's output into the displays.

## What exists (this project)

A Rust GPS receiver simulation library (`gps-core`) with a real-time egui GUI:

- **RINEX 2.11 parser** — loads real broadcast ephemeris (422 records, 31 PRNs)
- **IS-GPS-200 orbital mechanics** — satellite ECEF positions via Kepler's equation (Newton-Raphson), second-order harmonics, Earth-rotation correction, relativistic + T_GD clock correction
- **Truth/model pseudorange pipeline** — raw range includes Sagnac, SV clock, true iono (14 TECU) / trop (configurable humidity), receiver clock offset + drift, multipath (Gauss-Markov or white), thermal noise, SV residuals; the receiver applies broadcast clock, Klobuchar, and Saastamoinen corrections — realistic residuals survive into the solution
- **NLS position solver** — `(GᵀG)⁻¹` covariance, GDOP/PDOP/HDOP/VDOP in geodetic ENU
- **Doppler velocity solver** — linear `G·v = y` using range-rate measurements from satellite velocities; outputs ground speed + track + vertical rate
- **RAIM with exhaustive-subset FDE** — chi-squared test at any false-alarm probability, exhaustive 1–3 satellite exclusion search, HPL/VPL (K=5.33), handles ≤3 simultaneous faults reliably
- **Engine** — shared `SimEngine` driving both CLI and GUI; 0.05 ms per epoch (20,000 fps capable)
- **Live GUI** — sky plot, position scatter, error time series, residual bars, iono/trop delay bars, DOP + speed display, fault injection (step + ramp, any magnitude, any PRN), 30 s RMS accuracy readout, CSV export
- **CLI demo** — corrections ON/OFF A/B comparison, fault injection demo

## Architecture for the SR20 sim

```
gps-core (Rust)             formatter & FMS (Rust)        display / sim connect
┌─────────────────┐         ┌──────────────────────┐      ┌──────────────────────┐
│ rinex → satellite│         │ NMEA-0183 formatter  │      │ G1000 Perspective PFD │
│  errors / noise  │──Sim──▶│ ($GPGGA, $GPRMC,     │──▶   │  HSI / CDI / GS       │
│  pseudorange     │  Frame  │  $GPGSA, $PGRMB)     │      │  moving map           │
│  solver → DOPs   │         │                      │      │  nav status           │
│  raim → HPL/VPL  │         │ ARINC 743A / 429     │      │  RAIM / SBAS annun.   │
│  engine → Doppler│         │ labels (future)       │      │  position lat/lon/h    │
└─────────────────┘         │                      │      └──────────────────────┘
                             │ FMS navigation layer │              ▲
                             │  - cross-track error │              │
                             │  - WPT sequencing    │      ┌──────────────────────┐
                             │  - vertical nav      │      │ X-Plane / MSFS /     │
                             └──────────────────────┘      │ FlightGear via       │
                                                           │ simconnect / UDP     │
                                                           └──────────────────────┘
```

## What needs building

### Phase A — NMEA sentence output (1–2 sessions)
- Format `$GPGGA` (time, lat/lon, fix quality, sats, HDOP, geoid height)
- Format `$GPRMC` (time, lat/lon, ground speed, track, date)
- Format `$GPGSA` (fix mode, PRNs used, PDOP/HDOP/VDOP)
- Format `$PGRMB` (Garmin-proprietary RAIM: HPL, VPL, fault status)
- Output over TCP or serial for sim-connect consumption

### Phase B — SBAS / WAAS augmentation (2–3 sessions)
- Replace or augment Klobuchar with ionospheric grid corrections
- Apply differential range corrections (fast + long-term)
- Compute UDRE/GIDE-based protection levels (tighter than RAIM-alone HPL/VPL)
- Result: LPV approach capability (VAL ≈ 50 m at 200 ft DH)
- Reads SBAS GEO messages from RINEX or simulated almanac

### Phase C — FMS navigation layer (2–3 sessions)
- Great-circle navigation between waypoints
- Cross-track error and desired track computation
- Turn anticipation (fly-by vs. fly-over waypoints)
- Vertical navigation (VNAV path between ALT constraints)
- Flight plan loading from `.fms` / X-Plane `.fpl` files

### Phase D — G1000 display integration (3–5 sessions)
- Render PFD elements: HSI (course needle, CDI, glideslope indicator)
- Navigation status bar: GPS mode (TERM/APPR/ENR), RAIM availability, SBAS status
- Moving map: aircraft symbol, flight plan legs, waypoint labels
- MFD engine page: GPS position, velocity, DOPs, satellite table
- Annunciations: "DR", "WARN", "SUSP", "MSG" as driven by GPS/FMS state

### Phase E — Loss-of-signal & failure modeling (1–2 sessions)
- Bank-angle elevation masking (terrain + fuselage shadowing)
- Antenna cable delay / multipath from airframe
- GPS receiver autonomous signal quality metrics (C/N₀)
- Jamming / spoofing injection (continuity risk)

### Stretch — Hardware integration
- Output to real G1000 trainer hardware via RS-232/ARINC 429
- Input real GNSS RF via SDR (software-defined radio) for live-sky testing

## Key decisions

- **Language:** Rust (existing codebase). All hot-path computation is already <0.1% of a frame budget at 60 fps. A full SR20 sim with all Phases would still fit inside 5–10% of a frame.
- **Sim connection:** TCP (NMEA at 1–10 Hz) or simconnect SDK. X-Plane's GPS override datarefs accept lat/lon/alt/track/speed directly — can skip NMEA and write to datarefs via UDP.
- **Display:** Could be a standalone egui app that *looks like* a G1000 PFD/MFD, or could feed the native sim's G1000 via the built-in GPS override. Or both — egui for debugging/development, native sim display for flying.
- **Ephemeris:** RINEX files provide real-epoch data for repeatable testing. For a "live" sim, download current RINEX or generate from SEM/YUMA almanac.

## Success criteria

1. **GPS position** drives the sim's moving map with <5 m RMS error (corrections ON, stationary or moving)
2. **RAIM correctly flags** injected faults and produces green (HPL < 0.3 NM) or yellow (HPL < 1.0 NM) indications on the PFD
3. **LPV approach** with SBAS achieves VAL < 50 m at the decision height — the sim can fly a coupled approach to 200 ft
4. **Doppler velocity** provides ground-speed and track within 0.5 m/s of truth
5. **Fault injection** lets you drill failure scenarios: single-sat fault → FDE recovers cleanly; dual fault → still recovers; triple fault with marginal geometry → RAIM warns, CDI flags

## Immediate next step

**Phase A — NMEA formatter.** Build a thin crate (`gps-nmea`) that takes a `SimFrame` and produces `$GPGGA`, `$GPRMC`, `$GPGSA` sentences. Test by piping them to a real G1000 trainer or a sim that accepts NMEA position input over TCP.
