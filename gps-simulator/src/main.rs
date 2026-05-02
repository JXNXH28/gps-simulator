mod ui;

use std::collections::HashMap;
use rand::SeedableRng;
use gps_core::{errors, noise, raim, rinex, satellite, solver};
use gps_core::satellite::C;

/// Munich receiver height above sea level (meters).
const MUNICH_HEIGHT_M: f64 = 520.0;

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
            .with_inner_size([1400.0, 900.0])
            .with_title("GPS Simulator — Live Visualization"),
        ..Default::default()
    };
    eframe::run_native(
        "GPS Simulator",
        options,
        Box::new(|cc| Ok(Box::new(ui::GpsApp::new(cc)))),
    ).unwrap();
}

fn run_cli() {
    // ── Load ephemeris ───────────────────────────────────────────────────────
    let nav = rinex::parse("ephemeris/brdc3360.13n")
        .expect("failed to load RINEX navigation file");
    println!("Loaded {} ephemeris records ({} unique PRNs)",
        nav.records.len(),
        nav.records.iter().map(|r| r.prn).collect::<std::collections::HashSet<_>>().len()
    );

    // ── Simulation parameters ────────────────────────────────────────────────
    let true_pos: [f64; 3] = [4_177_984.9, 855_793.5, 4_727_443.1];
    let sim_t: f64 = 50_400.0;
    let elevation_mask: f64 = 10.0_f64.to_radians();

    // Seeded RNG for reproducible stochastic errors
    let mut rng = rand::rngs::StdRng::seed_from_u64(42);

    // ── Select best ephemeris per PRN ────────────────────────────────────────
    let mut best: HashMap<u32, &rinex::Ephemeris> = HashMap::new();
    for eph in &nav.records {
        let entry = best.entry(eph.prn).or_insert(eph);
        if (eph.toe - sim_t).abs() < (entry.toe - sim_t).abs() {
            *entry = eph;
        }
    }

    // ── Compute satellite states and generate synthetic pseudoranges ──────────
    let mut measurements: Vec<solver::SatMeasurement> = Vec::new();

    let phi_u = f64::atan2(true_pos[2], (true_pos[0].powi(2) + true_pos[1].powi(2)).sqrt());
    let lambda_u = f64::atan2(true_pos[1], true_pos[0]);

    for eph in best.values() {
        let state = satellite::compute_sat_state(eph, sim_t);
        let elev = errors::elevation_angle(&state.pos, &true_pos);
        if elev < elevation_mask {
            continue;
        }

        let dx = state.pos[0] - true_pos[0];
        let dy = state.pos[1] - true_pos[1];
        let dz = state.pos[2] - true_pos[2];
        let geo_range = (dx * dx + dy * dy + dz * dz).sqrt();

        let iono = match &nav.klobuchar {
            Some(kp) => errors::klobuchar_delay(kp, phi_u, lambda_u, elev, 0.0, sim_t),
            None     => errors::iono_fallback(elev),
        };
        let trop = errors::tropospheric_delay(elev, MUNICH_HEIGHT_M);

        let noise_m  = noise::receiver_noise(0.3, &mut rng);
        let mp       = noise::multipath(elev, &mut rng);
        let sv_err   = noise::sv_clock_orbit(1.5, &mut rng);

        let pseudorange = geo_range + iono + trop + noise_m + mp + sv_err;

        measurements.push(solver::SatMeasurement {
            pos: state.pos,
            pseudorange,
        });
    }

    println!("Visible satellites (elevation > 10°): {}", measurements.len());

    if measurements.len() < 4 {
        eprintln!("Need at least 4 visible satellites. Got {}.", measurements.len());
        return;
    }

    // ── Base GPS solution ────────────────────────────────────────────────────
    let base_sol = match solver::solve(&measurements) {
        Some(s) => s,
        None => { eprintln!("Solver failed to converge."); return; }
    };

    let base_err = ((base_sol.position[0]-true_pos[0]).powi(2)
                   +(base_sol.position[1]-true_pos[1]).powi(2)
                   +(base_sol.position[2]-true_pos[2]).powi(2)).sqrt();

    println!();
    println!("=== Base GPS Solution ===");
    println!("  Satellites: {}  |  Iterations: {}  |  Error: {:.2} m  |  Clock bias: {:.4} m",
        measurements.len(), base_sol.iterations, base_err, base_sol.clock_bias);

    // ── RAIM ─────────────────────────────────────────────────────────────────
    println!();
    println!("=== RAIM Integrity (σ_uere=2.0 m, p_fa=0.001) ===");

    if let Some(r) = raim::check(&measurements, &base_sol, 2.0, 0.001) {
        println!("  DOF: {}  |  SS: {:.2}  |  Threshold: {:.2}",
            measurements.len() - 4, r.test_statistic, r.threshold);
        println!("  Fault detected: {}  |  HPL: {:.1} m  |  VPL: {:.1} m",
            if r.fault_detected { "YES" } else { "NO" }, r.hpl, r.vpl);
    } else {
        println!("  (Not enough satellites for RAIM check)");
    }

    // Fault injection demo: +100 m on satellite 0
    println!();
    println!("  [Fault injection demo: +100 m on satellite 0]");
    let mut faulted: Vec<solver::SatMeasurement> = measurements.to_vec();
    faulted[0].pseudorange += 100.0;

    if let Some(fault_sol) = solver::solve(&faulted) {
        if let Some(r) = raim::check(&faulted, &fault_sol, 2.0, 0.001) {
            let excl = if r.excluded_indices.is_empty() {
                "none".to_string()
            } else {
                r.excluded_indices.iter().map(|i| i.to_string()).collect::<Vec<_>>().join(", ")
            };
            println!("  Fault detected: {}  |  Excluded: sat[{}]",
                if r.fault_detected { "YES" } else { "NO" }, excl);
            if let Some(fde) = r.fde_solution {
                let fde_err = ((fde.position[0]-true_pos[0]).powi(2)
                              +(fde.position[1]-true_pos[1]).powi(2)
                              +(fde.position[2]-true_pos[2]).powi(2)).sqrt();
                println!("  Post-FDE error: {:.2} m  (recovered)", fde_err);
            }
        }
    }

    println!();
    println!("Receiver clock bias (base): {:.4} m  ({:.3} ns)",
        base_sol.clock_bias, base_sol.clock_bias / C * 1e9);
}
