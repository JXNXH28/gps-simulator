use egui::RichText;
use egui_plot::{Legend, Line, MarkerShape, Plot, PlotPoints, Points};
use rand::SeedableRng;
use std::collections::HashMap;
use std::collections::VecDeque;

use gps_core::{errors, noise, raim, rinex, satellite, solver};

const MUNICH_HEIGHT_M: f64 = 520.0;
const MAX_HISTORY: usize = 600;

// ── Geometry helpers ──────────────────────────────────────────────────────────

/// Convert ECEF position to geocentric (lat, lon) in radians.
fn ecef_to_latlon(pos: &[f64; 3]) -> (f64, f64) {
    let lat = f64::atan2(pos[2], (pos[0].powi(2) + pos[1].powi(2)).sqrt());
    let lon = f64::atan2(pos[1], pos[0]);
    (lat, lon)
}

/// Convert an ECEF displacement vector to local East-North-Up at a reference position.
fn ecef_to_enu(delta: [f64; 3], ref_pos: &[f64; 3]) -> [f64; 3] {
    let (lat, lon) = ecef_to_latlon(ref_pos);
    let (sl, cl) = (lon.sin(), lon.cos());
    let (sp, cp) = (lat.sin(), lat.cos());
    let east = -sl * delta[0] + cl * delta[1];
    let north = -sp * cl * delta[0] - sp * sl * delta[1] + cp * delta[2];
    let up = cp * cl * delta[0] + cp * sl * delta[1] + sp * delta[2];
    [east, north, up]
}

/// Causal rolling mean over [x, y] plot points. y is averaged over the previous `window` samples.
fn rolling_mean(pts: &[[f64; 2]], window: usize) -> Vec<[f64; 2]> {
    if pts.is_empty() || window == 0 {
        return Vec::new();
    }
    pts.iter()
        .enumerate()
        .map(|(i, pt)| {
            let start = i.saturating_sub(window - 1);
            let sum: f64 = pts[start..=i].iter().map(|p| p[1]).sum();
            [pt[0], sum / (i - start + 1) as f64]
        })
        .collect()
}

// ── Snapshot types ────────────────────────────────────────────────────────────

#[derive(Clone)]
pub struct SatSnapshot {
    pub prn: u32,
    pub elevation_deg: f64,
    pub azimuth_deg: f64,
    pub iono_m: f64,
    pub trop_m: f64,
}

#[derive(Clone)]
pub struct RaimSnapshot {
    pub fault_detected: bool,
    pub hpl: f64,
    pub vpl: f64,
    pub test_statistic: f64,
    pub threshold: f64,
    pub excluded_prns: Vec<u32>,   // PRNs of satellites excluded by iterative FDE
    pub fde_error_m: Option<f64>, // position error of the post-FDE solution
}

#[derive(Clone)]
pub struct SimSnapshot {
    pub gps_time_s: f64,
    pub satellites: Vec<SatSnapshot>,
    pub base_error_m: f64,
    pub base_clock_bias_m: f64,
    pub raim: Option<RaimSnapshot>,
    pub error_east_m: f64,  // position error East component (m)
    pub error_north_m: f64, // position error North component (m)
    pub fde_error_east_m: Option<f64>,  // FDE-corrected East error (m)
    pub fde_error_north_m: Option<f64>, // FDE-corrected North error (m)
}

// ── App struct ────────────────────────────────────────────────────────────────

pub struct GpsApp {
    nav: rinex::RinexNav,
    true_pos: [f64; 3],
    sim_t: f64,
    sim_speed: f64,
    running: bool,
    history: VecDeque<SimSnapshot>,
    latest: Option<SimSnapshot>,
    rng: rand::rngs::StdRng,
    // Fault injection: PRN → pseudorange bias (meters)
    faulted_prns: HashMap<u32, f64>,
    // Movement
    movement_enabled: bool,
    movement_speed_ms: f64,
    movement_heading_deg: f64,
}

impl GpsApp {
    pub fn new(_cc: &eframe::CreationContext) -> Self {
        let nav =
            rinex::parse("ephemeris/brdc3360.13n").expect("failed to load RINEX navigation file");
        Self {
            nav,
            true_pos: [4_177_984.9, 855_793.5, 4_727_443.1],
            sim_t: 50_400.0,
            sim_speed: 30.0,
            running: false,
            history: VecDeque::with_capacity(MAX_HISTORY),
            latest: None,
            rng: rand::rngs::StdRng::seed_from_u64(42),
            faulted_prns: HashMap::new(),
            movement_enabled: false,
            movement_speed_ms: 0.0,
            movement_heading_deg: 0.0,
        }
    }

    fn tick(&mut self, dt_real: f32) {
        // ── Receiver movement ────────────────────────────────────────────────
        // Uses wall-clock dt_real so that physical speed in m/s matches the slider
        // value regardless of simulation rate.
        if self.movement_enabled && self.movement_speed_ms > 0.0 {
            let (lat0, lon0) = ecef_to_latlon(&self.true_pos);
            let hr = self.movement_heading_deg.to_radians();
            let vel_east = self.movement_speed_ms * hr.sin();
            let vel_north = self.movement_speed_ms * hr.cos();
            // ENU → ECEF via transpose of the ENU rotation matrix
            let (sl, cl) = (lon0.sin(), lon0.cos());
            let (sp, cp) = (lat0.sin(), lat0.cos());
            let vx = -sl * vel_east - sp * cl * vel_north;
            let vy = cl * vel_east - sp * sl * vel_north;
            let vz = cp * vel_north;
            let dt = dt_real as f64;
            self.true_pos[0] += vx * dt;
            self.true_pos[1] += vy * dt;
            self.true_pos[2] += vz * dt;
        }

        self.sim_t += self.sim_speed * dt_real as f64;
        // Wrap within one GPS day to stay within ephemeris fit interval
        self.sim_t %= 86_400.0;

        let elevation_mask = 10.0_f64.to_radians();
        let phi_u = f64::atan2(
            self.true_pos[2],
            (self.true_pos[0].powi(2) + self.true_pos[1].powi(2)).sqrt(),
        );
        let lambda_u = f64::atan2(self.true_pos[1], self.true_pos[0]);

        // Best ephemeris per PRN for current sim_t
        let mut best: HashMap<u32, &rinex::Ephemeris> = HashMap::new();
        for eph in &self.nav.records {
            let entry = best.entry(eph.prn).or_insert(eph);
            if (eph.toe - self.sim_t).abs() < (entry.toe - self.sim_t).abs() {
                *entry = eph;
            }
        }

        let mut measurements: Vec<solver::SatMeasurement> = Vec::new();
        let mut sat_snapshots: Vec<SatSnapshot> = Vec::new();

        for eph in best.values() {
            let state = satellite::compute_sat_state(eph, self.sim_t);
            let elev = errors::elevation_angle(&state.pos, &self.true_pos);
            if elev < elevation_mask {
                continue;
            }
            let azim = errors::azimuth_angle(&state.pos, &self.true_pos);

            let dx = state.pos[0] - self.true_pos[0];
            let dy = state.pos[1] - self.true_pos[1];
            let dz = state.pos[2] - self.true_pos[2];
            let geo_range = (dx * dx + dy * dy + dz * dz).sqrt();

            // Sagnac correction is intentionally omitted: the solver uses plain geometric range,
            // so adding it to the synthetic pseudorange creates a systematic mismatch that
            // the solver absorbs as a consistent eastward position shift.
            let iono = match &self.nav.klobuchar {
                Some(kp) => errors::klobuchar_delay(kp, phi_u, lambda_u, elev, 0.0, self.sim_t),
                None => errors::iono_fallback(elev),
            };
            let trop = errors::tropospheric_delay(elev, MUNICH_HEIGHT_M);

            let noise_m = noise::receiver_noise(0.3, &mut self.rng);
            let mp = noise::multipath(elev, &mut self.rng);
            let sv_err = noise::sv_clock_orbit(1.5, &mut self.rng);
            let fault_bias = self.faulted_prns.get(&eph.prn).copied().unwrap_or(0.0);
            let pseudorange = geo_range + iono + trop + noise_m + mp + sv_err + fault_bias;

            measurements.push(solver::SatMeasurement {
                pos: state.pos,
                pseudorange,
            });
            sat_snapshots.push(SatSnapshot {
                prn: eph.prn,
                elevation_deg: elev.to_degrees(),
                azimuth_deg: azim.to_degrees(),
                iono_m: iono,
                trop_m: trop,
            });
        }

        if measurements.len() < 4 {
            return;
        }

        let base_sol = match solver::solve(&measurements) {
            Some(s) => s,
            None => return,
        };

        let base_error_m = ((base_sol.position[0] - self.true_pos[0]).powi(2)
            + (base_sol.position[1] - self.true_pos[1]).powi(2)
            + (base_sol.position[2] - self.true_pos[2]).powi(2))
        .sqrt();

        // ENU position error for scatter plot
        let delta_ecef = [
            base_sol.position[0] - self.true_pos[0],
            base_sol.position[1] - self.true_pos[1],
            base_sol.position[2] - self.true_pos[2],
        ];
        let enu = ecef_to_enu(delta_ecef, &self.true_pos);

        let mut raim_snap: Option<RaimSnapshot> = None;
        let mut fde_error_east_m: Option<f64> = None;
        let mut fde_error_north_m: Option<f64> = None;

        if let Some(r) = raim::check(&measurements, &base_sol, 2.0, 0.001) {
            let excluded_prns: Vec<u32> = r.excluded_indices.iter()
                .map(|&i| sat_snapshots[i].prn)
                .collect();
            let fde_error_m = r.fde_solution.as_ref().map(|sol| {
                ((sol.position[0] - self.true_pos[0]).powi(2)
                    + (sol.position[1] - self.true_pos[1]).powi(2)
                    + (sol.position[2] - self.true_pos[2]).powi(2))
                .sqrt()
            });
            if let Some(sol) = &r.fde_solution {
                let delta_fde = [
                    sol.position[0] - self.true_pos[0],
                    sol.position[1] - self.true_pos[1],
                    sol.position[2] - self.true_pos[2],
                ];
                let fde_enu = ecef_to_enu(delta_fde, &self.true_pos);
                fde_error_east_m = Some(fde_enu[0]);
                fde_error_north_m = Some(fde_enu[1]);
            }
            raim_snap = Some(RaimSnapshot {
                fault_detected: r.fault_detected,
                hpl: r.hpl,
                vpl: r.vpl,
                test_statistic: r.test_statistic,
                threshold: r.threshold,
                excluded_prns,
                fde_error_m,
            });
        }

        let snap = SimSnapshot {
            gps_time_s: self.sim_t,
            satellites: sat_snapshots,
            base_error_m,
            base_clock_bias_m: base_sol.clock_bias,
            raim: raim_snap,
            error_east_m: enu[0],
            error_north_m: enu[1],
            fde_error_east_m,
            fde_error_north_m,
        };

        if self.history.len() >= MAX_HISTORY {
            self.history.pop_front();
        }
        self.history.push_back(snap);
        self.latest = self.history.back().cloned();
    }

    // ── Position scatter plot ─────────────────────────────────────────────────

    fn draw_position_scatter(&self, ui: &mut egui::Ui) {
        let history_pts: Vec<[f64; 2]> = self
            .history
            .iter()
            .map(|s| [s.error_east_m, s.error_north_m])
            .collect();

        let fde_pts: Vec<[f64; 2]> = self
            .history
            .iter()
            .filter_map(|s| {
                Some([s.fde_error_east_m?, s.fde_error_north_m?])
            })
            .collect();

        Plot::new("pos_scatter")
            .data_aspect(1.0)
            .x_axis_label("East error (m)")
            .y_axis_label("North error (m)")
            .legend(Legend::default())
            .show(ui, |plot_ui| {
                // True position: white crosshair at origin
                plot_ui.points(
                    Points::new(vec![[0.0_f64, 0.0]])
                        .shape(MarkerShape::Cross)
                        .radius(10.0)
                        .color(egui::Color32::WHITE)
                        .name("True position"),
                );
                // Historical solved positions
                if !history_pts.is_empty() {
                    plot_ui.points(
                        Points::new(PlotPoints::new(history_pts))
                            .shape(MarkerShape::Circle)
                            .radius(3.0)
                            .color(egui::Color32::from_rgb(255, 220, 50))
                            .name("Base GPS"),
                    );
                }
                // FDE-corrected positions
                if !fde_pts.is_empty() {
                    plot_ui.points(
                        Points::new(PlotPoints::new(fde_pts))
                            .shape(MarkerShape::Diamond)
                            .radius(4.0)
                            .color(egui::Color32::from_rgb(80, 220, 120))
                            .name("FDE corrected"),
                    );
                }
            });
    }

    // ── Error time series ─────────────────────────────────────────────────────

    fn draw_error_plot(&self, ui: &mut egui::Ui) {
        const SMOOTH_WIN: usize = 30;

        let base_pts: Vec<[f64; 2]> = self
            .history
            .iter()
            .map(|s| [s.gps_time_s, s.base_error_m])
            .collect();
        let base_smooth = rolling_mean(&base_pts, SMOOTH_WIN);

        let fde_pts: Vec<[f64; 2]> = self
            .history
            .iter()
            .filter_map(|s| {
                let err = s.raim.as_ref()?.fde_error_m?;
                Some([s.gps_time_s, err])
            })
            .collect();
        let fde_smooth = rolling_mean(&fde_pts, SMOOTH_WIN);

        Plot::new("error_plot")
            .legend(Legend::default())
            .y_axis_label("Error (m)")
            .x_axis_label("GPS SOW (s)")
            .show(ui, |plot_ui| {
                // Raw: thin, semi-transparent
                plot_ui.line(
                    Line::new(PlotPoints::new(base_pts))
                        .color(egui::Color32::from_rgba_premultiplied(255, 220, 50, 60))
                        .width(1.0),
                );
                // Smoothed: bold, appears in legend
                plot_ui.line(
                    Line::new(PlotPoints::new(base_smooth))
                        .name("Base GPS")
                        .color(egui::Color32::from_rgb(255, 220, 50))
                        .width(2.5),
                );
                // FDE corrected error
                if !fde_pts.is_empty() {
                    plot_ui.line(
                        Line::new(PlotPoints::new(fde_smooth))
                            .name("FDE corrected")
                            .color(egui::Color32::from_rgb(80, 220, 120))
                            .width(2.5),
                    );
                }
            });
    }

    // ── Satellite table ───────────────────────────────────────────────────────

    fn draw_sat_table(&mut self, ui: &mut egui::Ui) {
        // Clone so we can mutably borrow self.faulted_prns inside the loop.
        let sats: Vec<SatSnapshot> = self
            .latest
            .as_ref()
            .map(|s| {
                let mut v = s.satellites.clone();
                v.sort_by(|a, b| b.elevation_deg.partial_cmp(&a.elevation_deg).unwrap());
                v
            })
            .unwrap_or_default();

        egui::ScrollArea::horizontal().show(ui, |ui| {
            egui::Grid::new("sat_table")
                .num_columns(6)
                .striped(true)
                .spacing([12.0, 4.0])
                .show(ui, |ui| {
                    ui.strong("PRN");
                    ui.strong("Elevation (°)");
                    ui.strong("Azimuth (°)");
                    ui.strong("Iono (m)");
                    ui.strong("Trop (m)");
                    ui.strong("Fault");
                    ui.end_row();

                    if sats.is_empty() {
                        ui.label("—");
                        ui.end_row();
                    }
                    for sat in &sats {
                        let faulted = self.faulted_prns.contains_key(&sat.prn);
                        let prn_label =
                            RichText::new(format!("G{:02}", sat.prn)).color(if faulted {
                                egui::Color32::from_rgb(255, 80, 80)
                            } else {
                                egui::Color32::WHITE
                            });
                        ui.label(prn_label);
                        ui.label(format!("{:.1}", sat.elevation_deg));
                        ui.label(format!("{:.1}", sat.azimuth_deg));
                        ui.label(format!("{:.2}", sat.iono_m));
                        ui.label(format!("{:.2}", sat.trop_m));
                        if faulted {
                            if ui
                                .button(
                                    RichText::new("Clear")
                                        .color(egui::Color32::from_rgb(255, 80, 80)),
                                )
                                .clicked()
                            {
                                self.faulted_prns.remove(&sat.prn);
                            }
                        } else if ui.button("+100 m").clicked() {
                            self.faulted_prns.insert(sat.prn, 100.0);
                        }
                        ui.end_row();
                    }
                });
        });
    }

    // ── Integrity panel ───────────────────────────────────────────────────────

    fn draw_integrity_panel(&self, ui: &mut egui::Ui) {
        let snap = match &self.latest {
            Some(s) => s,
            None => {
                ui.label("No data yet — press Run.");
                return;
            }
        };

        ui.heading("RAIM");
        ui.separator();
        match &snap.raim {
            Some(r) => {
                let (status, color) = if r.fault_detected {
                    ("FAULT DETECTED", egui::Color32::from_rgb(255, 80, 80))
                } else {
                    ("OK", egui::Color32::from_rgb(80, 220, 80))
                };
                ui.colored_label(color, RichText::new(status).strong());
                ui.label(format!("HPL: {:.1} m", r.hpl));
                ui.label(format!("VPL: {:.1} m", r.vpl));
                ui.label(format!("SS: {:.2} / {:.2}", r.test_statistic, r.threshold));
                if !r.excluded_prns.is_empty() {
                    let labels: Vec<String> = r.excluded_prns.iter()
                        .map(|p| format!("G{:02}", p))
                        .collect();
                    ui.label(format!("Excluded: {}", labels.join(", ")));
                }
                if let Some(err) = r.fde_error_m {
                    ui.label(format!("Post-FDE error: {:.2} m", err));
                }
            }
            None => {
                ui.label("< 5 satellites");
            }
        }
    }

    // ── Control bar ───────────────────────────────────────────────────────────

    fn draw_controls(&mut self, ui: &mut egui::Ui) {
        let avg_n = self.history.len().min(30);
        let avg_base_error = if avg_n > 0 {
            self.history
                .iter()
                .rev()
                .take(avg_n)
                .map(|s| s.base_error_m)
                .sum::<f64>()
                / avg_n as f64
        } else {
            0.0
        };
        let snap_info = self
            .latest
            .as_ref()
            .map(|s| (s.satellites.len(), avg_base_error, s.base_clock_bias_m));

        let btn_label = if self.running { "⏸ Pause" } else { "▶ Run" };
        if ui.button(btn_label).clicked() {
            self.running = !self.running;
        }

        ui.separator();
        ui.label("Speed:");
        ui.add(
            egui::Slider::new(&mut self.sim_speed, 1.0..=3600.0)
                .logarithmic(true)
                .suffix(" GPS-s/s")
                .text(""),
        );
        ui.separator();

        if ui.button("↺ Reset").clicked() {
            self.sim_t = 50_400.0;
            self.true_pos = [4_177_984.9, 855_793.5, 4_727_443.1];
            self.history.clear();
            self.latest = None;
            self.rng = rand::rngs::StdRng::seed_from_u64(42);
            self.faulted_prns.clear();
        }

        ui.separator();
        ui.label(format!(
            "GPS SOW: {:.1} s  ({:.4} h)",
            self.sim_t,
            self.sim_t / 3600.0
        ));

        if let Some((sats, err, bias)) = snap_info {
            ui.separator();
            ui.label(format!("Sats: {}", sats));
            ui.separator();
            ui.label(format!("Base error: {:.2} m (30s avg)", err));
            ui.separator();
            ui.label(format!("Clock bias: {:.3} m", bias));
        }
    }
}

// ── eframe::App ───────────────────────────────────────────────────────────────

impl eframe::App for GpsApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        let dt = ctx.input(|i| i.unstable_dt).min(0.1);
        if self.running {
            self.tick(dt);
        }

        // ── Control bar ──────────────────────────────────────────────────────
        egui::TopBottomPanel::top("controls")
            .min_height(32.0)
            .show(ctx, |ui| {
                ui.horizontal_wrapped(|ui| {
                    self.draw_controls(ui);
                });
            });

        // ── Satellite table ──────────────────────────────────────────────────
        egui::TopBottomPanel::bottom("sat_table")
            .resizable(true)
            .min_height(80.0)
            .default_height(160.0)
            .show(ctx, |ui| {
                ui.heading("Satellites");
                self.draw_sat_table(ui);
            });

        // ── Left panel: position scatter ─────────────────────────────────────
        egui::SidePanel::left("left_panel")
            .resizable(true)
            .default_width(320.0)
            .min_width(200.0)
            .show(ctx, |ui| {
                ui.heading("Position Scatter");
                self.draw_position_scatter(ui);
            });

        // ── Central: error chart + RAIM ───────────────────────────────────────
        egui::CentralPanel::default().show(ctx, |ui| {
            let available_h = ui.available_height();
            ui.allocate_ui(egui::vec2(ui.available_width(), available_h * 0.70), |ui| {
                ui.heading("Position Error Over Time");
                self.draw_error_plot(ui);
            });
            ui.separator();
            self.draw_integrity_panel(ui);
        });

        ctx.request_repaint();
    }
}
