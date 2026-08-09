mod ui;

use gps_core::engine::{Fault, SimConfig, SimEngine};
use gps_core::rinex;
use gps_core::satellite::C;

/// "Munich" receiver position used throughout the project.
const TRUE_POS: [f64; 3] = [4_177_984.9, 855_793.5, 4_727_443.1];
const SIM_T: f64 = 50_400.0;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.iter().any(|a| a == "--gui") {
        run_gui();
    } else {
        run_cli();
    }
}

fn run_gui() {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_inner_size([1500.0, 950.0])
            .with_title("GPS Simulator — Live Visualization"),
        ..Default::default()
    };
    eframe::run_native(
        "GPS Simulator",
        options,
        Box::new(|cc| Ok(Box::new(ui::GpsApp::new(cc)))),
    )
    .unwrap();
}

fn print_frame(label: &str, frame: &gps_core::engine::SimFrame) {
    let sol = &frame.solution;
    println!("--- {} ---", label);
    println!(
        "  Position error: {:.2} m  (E {:+.2}, N {:+.2}, U {:+.2})",
        frame.error_m, frame.error_enu[0], frame.error_enu[1], frame.error_enu[2]
    );
    println!(
        "  DOPs: G {:.2}  P {:.2}  H {:.2}  V {:.2}   |   iterations: {}",
        sol.gdop, sol.pdop, sol.hdop, sol.vdop, sol.iterations
    );
    println!(
        "  Clock bias est: {:+.1} m ({:+.2} µs)   truth: {:+.1} m",
        sol.clock_bias,
        sol.clock_bias / C * 1e6,
        frame.receiver_clock_truth_s * C
    );
    if let Some(s) = frame.speed_mps {
        print!("  Speed: {:.2} m/s ({:.1} km/h)", s, s * 3.6);
        if let Some(v) = frame.vel_enu {
            println!("   ENU: E {:+.2} N {:+.2} U {:+.2} m/s", v[0], v[1], v[2]);
        } else {
            println!();
        }
    }
    match &frame.raim {
        Some(r) => println!(
            "  RAIM: {}  SS {:.2} / {:.2}   HPL {:.1} m  VPL {:.1} m",
            if r.fault_detected { "FAULT DETECTED" } else { "OK" },
            r.test_statistic,
            r.threshold,
            r.hpl,
            r.vpl
        ),
        None => println!("  RAIM: unavailable (< 5 satellites)"),
    }
}

fn run_cli() {
    let nav = rinex::parse("ephemeris/brdc3360.13n").expect("failed to load RINEX navigation file");
    println!(
        "Loaded {} ephemeris records ({} unique PRNs)",
        nav.records.len(),
        nav.records
            .iter()
            .map(|r| r.prn)
            .collect::<std::collections::HashSet<_>>()
            .len()
    );
    let geo = gps_core::geodesy::ecef_to_geodetic(&TRUE_POS);
    println!(
        "Receiver: {:.4}° N, {:.4}° E, {:.0} m (ellipsoid)   |   GPS SOW {:.0} s",
        geo.lat.to_degrees(),
        geo.lon.to_degrees(),
        geo.height,
        SIM_T
    );

    let mut eng = SimEngine::new(nav, SimConfig::default(), TRUE_POS, SIM_T, 42);

    // ── Snapshot with iono/trop corrections ─────────────────────────────────
    println!();
    let frame_on = eng.snapshot().expect("no solution");
    println!(
        "Visible satellites (elevation > {:.0}°): {}",
        eng.config.elevation_mask_deg,
        frame_on.sats.len()
    );
    println!();
    println!(
        "  {:>4} {:>7} {:>7} {:>9} {:>9} {:>9} {:>9} {:>8}",
        "PRN", "El (°)", "Az (°)", "Iono T", "Iono M", "Trop T", "Trop M", "Resid"
    );
    for s in &frame_on.sats {
        println!(
            "  G{:02} {:7.1} {:7.1} {:9.2} {:9.2} {:9.2} {:9.2} {:+8.3}",
            s.prn,
            s.elevation_deg,
            s.azimuth_deg,
            s.iono_true_m,
            s.iono_model_m,
            s.trop_true_m,
            s.trop_model_m,
            s.residual_m
        );
    }
    println!();
    print_frame("Iono/trop corrections ON", &frame_on);

    // ── Same epoch, corrections off (reseeded → identical noise draws) ──────
    println!();
    eng.config.apply_corrections = false;
    eng.reseed();
    let frame_off = eng.snapshot().expect("no solution");
    print_frame("Iono/trop corrections OFF", &frame_off);
    println!(
        "  → Corrections improve the fix by {:.1}% ({:.2} m → {:.2} m)",
        100.0 * (1.0 - frame_on.error_m / frame_off.error_m),
        frame_off.error_m,
        frame_on.error_m
    );

    // ── Fault injection demo: +100 m step on the first visible satellite ────
    println!();
    eng.config.apply_corrections = true;
    eng.reseed();
    let prn = eng.snapshot().expect("no solution").sats[0].prn;
    eng.reseed();
    eng.faults.insert(prn, Fault::Step { bias_m: 100.0 });
    let frame_f = eng.snapshot().expect("no solution");
    println!("=== Fault injection: +100 m step on G{:02} ===", prn);
    print_frame("Faulted measurements", &frame_f);
    let excluded: Vec<String> = frame_f
        .sats
        .iter()
        .filter(|s| s.excluded)
        .map(|s| format!("G{:02}", s.prn))
        .collect();
    println!("  Excluded by FDE: {}", if excluded.is_empty() { "none".into() } else { excluded.join(", ") });
    if let Some(e) = frame_f.fde_error_m {
        println!("  Post-FDE error: {:.2} m  (recovered)", e);
    }
}
