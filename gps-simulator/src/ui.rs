use egui::RichText;
use egui_plot::{Bar, BarChart, Legend, Line, LineStyle, MarkerShape, Plot, PlotPoint, Points, Text};
use std::collections::VecDeque;
use std::f64::consts::TAU;

use gps_core::engine::{Fault, SimConfig, SimEngine, SimFrame};
use gps_core::geodesy;
use gps_core::rinex;
use gps_core::satellite::C;

const MAX_HISTORY: usize = 1800; // ~30 s at 60 fps for RMS window
const TRUE_POS: [f64; 3] = [4_177_984.9, 855_793.5, 4_727_443.1];
const SIM_T: f64 = 50_400.0;

const COL_BASE: egui::Color32 = egui::Color32::from_rgb(255, 220, 50);
const COL_FDE: egui::Color32 = egui::Color32::from_rgb(80, 220, 120);
const COL_FAULT: egui::Color32 = egui::Color32::from_rgb(255, 80, 80);
const COL_OK: egui::Color32 = egui::Color32::from_rgb(80, 220, 80);
const COL_SAT: egui::Color32 = egui::Color32::from_rgb(100, 180, 255);
const COL_EXCLUDED: egui::Color32 = egui::Color32::GRAY;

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

pub struct GpsApp {
    engine: SimEngine,
    running: bool,
    history: VecDeque<(f64, SimFrame)>, // (wall-time seconds, frame) for time-windowed RMS
    // Fault injection dialog state
    fault_prn: u32,
    fault_bias_m: f64,
    fault_rate_mps: f64,
    status_msg: Option<String>,
}

impl GpsApp {
    pub fn new(_cc: &eframe::CreationContext) -> Self {
        let nav =
            rinex::parse("ephemeris/brdc3360.13n").expect("failed to load RINEX navigation file");
        Self {
            engine: SimEngine::new(nav, SimConfig::default(), TRUE_POS, SIM_T, 42),
            running: false,
            history: VecDeque::with_capacity(MAX_HISTORY),
            fault_prn: 1,
            fault_bias_m: 100.0,
            fault_rate_mps: 1.0,
            status_msg: None,
        }
    }

    fn reset(&mut self) {
        self.engine.reset();
        self.history.clear();
        self.status_msg = None;
    }

    fn latest(&self) -> Option<&SimFrame> {
        self.history.back().map(|(_, f)| f)
    }

    // ── Sky plot ────────────────────────────────────────────────────────────

    fn draw_sky_plot(&self, ui: &mut egui::Ui, frame: Option<&SimFrame>) {
        let mask_deg = self.engine.config.elevation_mask_deg;
        Plot::new("sky_plot")
            .data_aspect(1.0)
            .show_axes([false, false])
            .show_grid(false)
            .show_background(false)
            .include_x(-1.15)
            .include_x(1.15)
            .include_y(-1.15)
            .include_y(1.15)
            .legend(Legend::default())
            .show(ui, |plot_ui| {
                // Elevation rings (0/30/60°) and azimuth spokes.
                for el_ring in [0.0_f64, 30.0, 60.0] {
                    let r = (90.0 - el_ring) / 90.0;
                    let pts: Vec<[f64; 2]> = (0..=72)
                        .map(|i| {
                            let a = i as f64 / 72.0 * TAU;
                            [r * a.sin(), r * a.cos()]
                        })
                        .collect();
                    plot_ui.line(
                        Line::new(pts)
                            .color(egui::Color32::from_gray(70))
                            .width(0.75),
                    );
                }
                for k in 0..12 {
                    let a = k as f64 / 12.0 * TAU;
                    plot_ui.line(
                        Line::new(vec![[0.0, 0.0], [a.sin(), a.cos()]])
                            .color(egui::Color32::from_gray(50))
                            .width(0.5),
                    );
                }
                // Elevation mask circle (dashed).
                let mr = (90.0 - mask_deg) / 90.0;
                let mpts: Vec<[f64; 2]> = (0..=72)
                    .map(|i| {
                        let a = i as f64 / 72.0 * TAU;
                        [mr * a.sin(), mr * a.cos()]
                    })
                    .collect();
                plot_ui.line(
                    Line::new(mpts)
                        .color(COL_FAULT)
                        .width(1.0)
                        .style(LineStyle::Dashed { length: 6.0 })
                        .name(format!("Mask {:.0}°", mask_deg)),
                );
                // Cardinal labels.
                for (label, x, y) in [("N", 0.0, 1.06), ("E", 1.06, 0.0), ("S", 0.0, -1.06), ("W", -1.06, 0.0)] {
                    plot_ui.text(
                        Text::new(PlotPoint::new(x, y), RichText::new(label).color(egui::Color32::GRAY)),
                    );
                }
                // Satellites: polar transform, zenith at center.
                if let Some(f) = frame {
                    let mut first = true;
                    for sat in &f.sats {
                        let r = (90.0 - sat.elevation_deg) / 90.0;
                        let az = sat.azimuth_deg.to_radians();
                        let (x, y) = (r * az.sin(), r * az.cos());
                        let (color, label) = if sat.excluded {
                            (COL_EXCLUDED, "Excluded")
                        } else if sat.fault_bias_m != 0.0 {
                            (COL_FAULT, "Faulted")
                        } else {
                            (COL_SAT, "Tracked")
                        };
                        let mut pts = Points::new(vec![[x, y]])
                            .shape(MarkerShape::Circle)
                            .radius(6.0)
                            .color(color);
                        if first {
                            pts = pts.name(label);
                        }
                        plot_ui.points(pts);
                        plot_ui.text(
                            Text::new(
                                PlotPoint::new(x, y + 0.055),
                                RichText::new(format!("G{:02}", sat.prn))
                                    .color(egui::Color32::WHITE)
                                    .size(10.0),
                            ),
                        );
                        first = false;
                    }
                }
            });
    }

    // ── Position scatter plot ───────────────────────────────────────────────

    fn draw_position_scatter(&self, ui: &mut egui::Ui) {
        let history_pts: Vec<[f64; 2]> = self
            .history
            .iter()
            .map(|(_, s)| [s.error_enu[0], s.error_enu[1]])
            .collect();

        let fde_pts: Vec<[f64; 2]> = self
            .history
            .iter()
            .filter_map(|(_, s)| s.fde_enu.map(|e| [e[0], e[1]]))
            .collect();

        Plot::new("pos_scatter")
            .data_aspect(1.0)
            .x_axis_label("East error (m)")
            .y_axis_label("North error (m)")
            .legend(Legend::default())
            .show(ui, |plot_ui| {
                plot_ui.points(
                    Points::new(vec![[0.0_f64, 0.0]])
                        .shape(MarkerShape::Cross)
                        .radius(10.0)
                        .color(egui::Color32::WHITE)
                        .name("True position"),
                );
                if !history_pts.is_empty() {
                    plot_ui.points(
                        Points::new(history_pts)
                            .shape(MarkerShape::Circle)
                            .radius(3.0)
                            .color(COL_BASE)
                            .name("Base GPS"),
                    );
                }
                if !fde_pts.is_empty() {
                    plot_ui.points(
                        Points::new(fde_pts)
                            .shape(MarkerShape::Diamond)
                            .radius(4.0)
                            .color(COL_FDE)
                            .name("FDE corrected"),
                    );
                }
            });
    }

    // ── Error time series ───────────────────────────────────────────────────

    fn draw_error_plot(&self, ui: &mut egui::Ui) {
        const SMOOTH_WIN: usize = 30;

        let base_pts: Vec<[f64; 2]> = self
            .history
            .iter()
            .map(|(_, s)| [s.gps_time_s, s.error_m])
            .collect();
        let base_smooth = rolling_mean(&base_pts, SMOOTH_WIN);

        let fde_pts: Vec<[f64; 2]> = self
            .history
            .iter()
            .filter_map(|(_, s)| s.fde_error_m.map(|e| [s.gps_time_s, e]))
            .collect();
        let fde_smooth = rolling_mean(&fde_pts, SMOOTH_WIN);

        Plot::new("error_plot")
            .legend(Legend::default())
            .y_axis_label("Error (m)")
            .x_axis_label("GPS SOW (s)")
            .show(ui, |plot_ui| {
                plot_ui.line(
                    Line::new(base_pts)
                        .color(egui::Color32::from_rgba_premultiplied(255, 220, 50, 60))
                        .width(1.0),
                );
                plot_ui.line(
                    Line::new(base_smooth)
                        .name("Base GPS")
                        .color(COL_BASE)
                        .width(2.5),
                );
                if !fde_pts.is_empty() {
                    plot_ui.line(
                        Line::new(fde_smooth)
                            .name("FDE corrected")
                            .color(COL_FDE)
                            .width(2.5),
                    );
                }
            });
    }

    // ── Clock estimate error ────────────────────────────────────────────────

    fn draw_clock_plot(&self, ui: &mut egui::Ui) {
        let pts: Vec<[f64; 2]> = self
            .history
            .iter()
            .map(|(_, s)| [s.gps_time_s, s.solution.clock_bias - s.receiver_clock_truth_s * C])
            .collect();
        if pts.is_empty() {
            ui.label("No data yet.");
            return;
        }
        Plot::new("clock_plot")
            .y_axis_label("Clock est err (m)")
            .x_axis_label("GPS SOW (s)")
            .show(ui, |plot_ui| {
                plot_ui.line(Line::new(pts).color(COL_SAT).width(1.5));
            });
    }

    // ── Per-satellite bar charts ────────────────────────────────────────────

    fn draw_residual_bars(&self, ui: &mut egui::Ui, frame: &SimFrame) {
        let prns: Vec<u32> = frame.sats.iter().map(|s| s.prn).collect();
        let bars: Vec<Bar> = frame
            .sats
            .iter()
            .enumerate()
            .map(|(i, s)| {
                let color = if s.excluded {
                    COL_EXCLUDED
                } else if s.fault_bias_m != 0.0 {
                    COL_FAULT
                } else {
                    COL_BASE
                };
                Bar::new(i as f64, s.residual_m).width(0.6).fill(color)
            })
            .collect();

        Plot::new("residual_bars")
            .y_axis_label("Residual (m)")
            .x_axis_formatter(move |mark, _| {
                let i = mark.value.round() as usize;
                prns.get(i).map(|p| format!("G{:02}", p)).unwrap_or_default()
            })
            .show(ui, |plot_ui| {
                plot_ui.bar_chart(BarChart::new(bars).name("Post-fit residual"));
            });
    }

    fn draw_delay_bars(&self, ui: &mut egui::Ui, frame: &SimFrame) {
        let prns: Vec<u32> = frame.sats.iter().map(|s| s.prn).collect();
        let iono: Vec<Bar> = frame
            .sats
            .iter()
            .enumerate()
            .map(|(i, s)| Bar::new(i as f64 - 0.21, s.iono_true_m).width(0.4).fill(COL_SAT))
            .collect();
        let trop: Vec<Bar> = frame
            .sats
            .iter()
            .enumerate()
            .map(|(i, s)| Bar::new(i as f64 + 0.21, s.trop_true_m).width(0.4).fill(COL_FDE))
            .collect();

        Plot::new("delay_bars")
            .y_axis_label("Delay (m)")
            .legend(Legend::default())
            .x_axis_formatter(move |mark, _| {
                let i = mark.value.round() as usize;
                prns.get(i).map(|p| format!("G{:02}", p)).unwrap_or_default()
            })
            .show(ui, |plot_ui| {
                plot_ui.bar_chart(BarChart::new(iono).name("Iono (true)"));
                plot_ui.bar_chart(BarChart::new(trop).name("Trop (true)"));
            });
    }

    // ── Satellite table ─────────────────────────────────────────────────────

    fn draw_sat_table(&mut self, ui: &mut egui::Ui) {
        let sats = self.latest().map(|f| f.sats.clone()).unwrap_or_default();

        egui::ScrollArea::horizontal().show(ui, |ui| {
            egui::Grid::new("sat_table")
                .num_columns(8)
                .striped(true)
                .spacing([12.0, 4.0])
                .show(ui, |ui| {
                    ui.strong("PRN");
                    ui.strong("El (°)");
                    ui.strong("Az (°)");
                    ui.strong("Iono T/M (m)");
                    ui.strong("Trop T/M (m)");
                    ui.strong("Resid (m)");
                    ui.strong("Status");
                    ui.strong("Fault");
                    ui.end_row();

                    if sats.is_empty() {
                        ui.label("—");
                        ui.end_row();
                    }
                    for sat in &sats {
                        let faulted = sat.fault_bias_m != 0.0 || self.engine.faults.contains_key(&sat.prn);
                        let color = if sat.excluded {
                            COL_EXCLUDED
                        } else if faulted {
                            COL_FAULT
                        } else {
                            egui::Color32::WHITE
                        };
                        ui.label(RichText::new(format!("G{:02}", sat.prn)).color(color));
                        ui.label(format!("{:.1}", sat.elevation_deg));
                        ui.label(format!("{:.1}", sat.azimuth_deg));
                        ui.label(format!("{:.2} / {:.2}", sat.iono_true_m, sat.iono_model_m));
                        ui.label(format!("{:.2} / {:.2}", sat.trop_true_m, sat.trop_model_m));
                        ui.label(format!("{:+.2}", sat.residual_m));
                        ui.label(if sat.excluded {
                            RichText::new("EXCLUDED").color(COL_EXCLUDED)
                        } else if faulted {
                            RichText::new("FAULTED").color(COL_FAULT)
                        } else {
                            RichText::new("ok").color(egui::Color32::DARK_GRAY)
                        });
                        if faulted {
                            if ui.button(RichText::new("Clear").color(COL_FAULT)).clicked() {
                                self.engine.faults.remove(&sat.prn);
                            }
                        } else if ui.button("+100 m").clicked() {
                            self.engine
                                .faults
                                .insert(sat.prn, Fault::Step { bias_m: 100.0 });
                        }
                        ui.end_row();
                    }
                });
        });
    }

    // ── Integrity panel ─────────────────────────────────────────────────────

    fn draw_integrity_panel(&self, ui: &mut egui::Ui, now: f64) {
        let frame = match self.latest() {
            Some(f) => f,
            None => {
                ui.label("No data yet — press Run (Space).");
                return;
            }
        };
        let sol = &frame.solution;

        ui.horizontal(|ui| {
            ui.heading("RAIM");
            ui.separator();
            match &frame.raim {
                Some(r) => {
                    let (status, color) = if r.fault_detected {
                        ("FAULT DETECTED", COL_FAULT)
                    } else {
                        ("OK", COL_OK)
                    };
                    ui.colored_label(color, RichText::new(status).strong());
                    ui.separator();
                    ui.label(format!("SS: {:.2} / {:.2}", r.test_statistic, r.threshold));
                    ui.separator();
                    ui.label(format!("HPL: {:.1} m", r.hpl));
                    ui.separator();
                    ui.label(format!("VPL: {:.1} m", r.vpl));
                    let excluded: Vec<String> = frame
                        .sats
                        .iter()
                        .filter(|s| s.excluded)
                        .map(|s| format!("G{:02}", s.prn))
                        .collect();
                    if !excluded.is_empty() {
                        ui.separator();
                        ui.label(format!("Excluded: {}", excluded.join(", ")));
                    }
                    if let Some(err) = frame.fde_error_m {
                        ui.separator();
                        ui.colored_label(COL_FDE, format!("Post-FDE error: {:.2} m", err));
                    } else if r.fault_detected {
                        ui.separator();
                        ui.colored_label(COL_FAULT, "⚠ could not isolate — fix untrusted");
                    }
                }
                None => {
                    ui.label("< 5 satellites — integrity unavailable");
                }
            }
        });
        ui.horizontal(|ui| {
            ui.label(format!(
                "DOP: G {:.2}  P {:.2}  H {:.2}  V {:.2}",
                sol.gdop, sol.pdop, sol.hdop, sol.vdop
            ));
            ui.separator();
            ui.label(format!(
                "Clock: est {:+.1} m / true {:+.1} m (err {:+.2} m)",
                sol.clock_bias,
                frame.receiver_clock_truth_s * C,
                sol.clock_bias - frame.receiver_clock_truth_s * C
            ));
        });
        if let Some(v) = frame.vel_enu {
            ui.horizontal(|ui| {
                ui.label(format!("Velocity ENU: E {:+.2}  N {:+.2}  U {:+.2} m/s", v[0], v[1], v[2]));
            });
        }
        if let Some((r3, rh, rv)) = self.accuracy_rms(now, 30.0) {
            ui.horizontal(|ui| {
                ui.label(format!(
                    "Accuracy (30 s RMS): 3D {:.2} m · H {:.2} m · V {:.2} m",
                    r3, rh, rv
                ));
            });
        }
    }

    // ── Settings panel ──────────────────────────────────────────────────────

    fn draw_settings(&mut self, ui: &mut egui::Ui) {
        egui::ScrollArea::vertical().show(ui, |ui| {
            let cfg = &mut self.engine.config;

            ui.heading("Models & Corrections");
            ui.checkbox(&mut cfg.apply_corrections, "Iono/trop corrections")
                .on_hover_text("Apply Klobuchar + Saastamoinen model corrections like a real receiver");
            ui.checkbox(&mut cfg.multipath_enabled, "Multipath");
            ui.horizontal(|ui| {
                ui.label("Multipath τ:");
                ui.add(egui::Slider::new(&mut cfg.multipath_tau_s, 0.0..=300.0).suffix(" s"))
                    .on_hover_text("Correlation time; 0 = white noise");
            });
            ui.checkbox(&mut cfg.receiver_clock, "Receiver clock (offset + drift)");
            ui.horizontal(|ui| {
                ui.label("Elevation mask:");
                ui.add(egui::Slider::new(&mut cfg.elevation_mask_deg, 0.0..=30.0).suffix("°"));
            });
            ui.horizontal(|ui| {
                ui.label("Humidity (truth):");
                ui.add(egui::Slider::new(&mut cfg.humidity, 0.0..=1.0).custom_formatter(|v, _| format!("{:.0}%", v * 100.0)))
                    .on_hover_text("Actual humidity for the trop truth; the model always assumes 50%");
            });
            ui.horizontal(|ui| {
                ui.label("σ thermal:");
                ui.add(egui::Slider::new(&mut cfg.sigma_thermal, 0.0..=2.0).suffix(" m"));
            });
            ui.horizontal(|ui| {
                ui.label("σ SV clock/orbit:");
                ui.add(egui::Slider::new(&mut cfg.sigma_sv, 0.0..=5.0).suffix(" m"));
            });

            ui.separator();
            ui.heading("RAIM");
            ui.horizontal(|ui| {
                ui.label("σ UERE:");
                ui.add(egui::Slider::new(&mut cfg.sigma_uere, 0.5..=10.0).suffix(" m"));
            });
            egui::ComboBox::from_label("False-alarm prob.")
                .selected_text(format!("{:.0e}", cfg.p_fa))
                .show_ui(ui, |ui| {
                    for p in [1e-3_f64, 1e-4, 1e-5] {
                        ui.selectable_value(&mut cfg.p_fa, p, format!("{:.0e}", p));
                    }
                });

            ui.separator();
            ui.heading("Movement");
            ui.checkbox(&mut cfg.movement_enabled, "Enabled");
            ui.horizontal(|ui| {
                ui.label("Speed:");
                ui.add(egui::Slider::new(&mut cfg.movement_speed_ms, 0.0..=50.0).suffix(" m/s"));
            });
            ui.horizontal(|ui| {
                ui.label("Heading:");
                ui.add(egui::Slider::new(&mut cfg.movement_heading_deg, 0.0..=360.0).suffix("°"));
            });

            ui.separator();
            ui.heading("Fault Injection");
            ui.horizontal(|ui| {
                ui.label("PRN:");
                ui.add(egui::DragValue::new(&mut self.fault_prn).range(1..=32).prefix("G"));
            });
            ui.horizontal(|ui| {
                ui.label("Bias:");
                ui.add(egui::DragValue::new(&mut self.fault_bias_m).range(-1000.0..=1000.0).suffix(" m"));
                if ui.button("Add step").clicked() {
                    self.engine.faults.insert(
                        self.fault_prn,
                        Fault::Step { bias_m: self.fault_bias_m },
                    );
                }
            });
            ui.horizontal(|ui| {
                ui.label("Rate:");
                ui.add(egui::DragValue::new(&mut self.fault_rate_mps).range(0.05..=20.0).suffix(" m/s"));
                if ui.button("Add ramp").clicked() {
                    self.engine.faults.insert(
                        self.fault_prn,
                        Fault::Ramp {
                            bias0_m: 0.0,
                            rate_mps: self.fault_rate_mps,
                            start_s: self.engine.sim_time(),
                        },
                    );
                }
            });
            let active: Vec<(u32, Fault)> =
                self.engine.faults.iter().map(|(k, v)| (*k, *v)).collect();
            for (prn, fault) in active {
                ui.horizontal(|ui| {
                    let desc = match fault {
                        Fault::Step { bias_m } => format!("G{:02}: step {:+.0} m", prn, bias_m),
                        Fault::Ramp { rate_mps, start_s, .. } => {
                            format!("G{:02}: ramp {:+.1} m/s @ {:.0}s", prn, rate_mps, start_s)
                        }
                    };
                    ui.colored_label(COL_FAULT, desc);
                    if ui.button("✕").clicked() {
                        self.engine.faults.remove(&prn);
                    }
                });
            }
            if !self.engine.faults.is_empty() && ui.button("Clear all faults").clicked() {
                self.engine.faults.clear();
            }

            ui.separator();
            ui.heading("Receiver");
            let geo = geodesy::ecef_to_geodetic(&self.engine.true_pos);
            ui.label(format!("Lat: {:.5}° N", geo.lat.to_degrees()));
            ui.label(format!("Lon: {:.5}° E", geo.lon.to_degrees()));
            ui.label(format!("Height: {:.1} m", geo.height));
            ui.label(format!(
                "Clock truth: {:+.1} m",
                self.engine.receiver_clock_truth_s() * C
            ));

            ui.separator();
            if ui.button("💾 Export history to CSV").clicked() {
                self.status_msg = Some(match self.export_csv() {
                    Ok(msg) => msg,
                    Err(e) => format!("Export failed: {}", e),
                });
            }
            if let Some(msg) = &self.status_msg {
                ui.label(msg);
            }
        });
    }

    fn export_csv(&self) -> std::io::Result<String> {
        let mut out = String::from(
            "gps_sow,err_east_m,err_north_m,err_up_m,err_3d_m,gdop,pdop,hdop,vdop,hpl_m,vpl_m,fde_err_m\n",
        );
        for (_, f) in &self.history {
            let s = &f.solution;
            let (hpl, vpl) = f.raim.as_ref().map(|r| (r.hpl, r.vpl)).unwrap_or((f64::NAN, f64::NAN));
            let fde = f.fde_error_m.unwrap_or(f64::NAN);
            out.push_str(&format!(
                "{:.1},{:.4},{:.4},{:.4},{:.4},{:.4},{:.4},{:.4},{:.4},{:.3},{:.3},{:.3}\n",
                f.gps_time_s, f.error_enu[0], f.error_enu[1], f.error_enu[2], f.error_m,
                s.gdop, s.pdop, s.hdop, s.vdop, hpl, vpl, fde
            ));
        }
        let path = "gps_sim_export.csv";
        std::fs::write(path, &out)?;
        Ok(format!("Wrote {} ({} rows)", path, self.history.len()))
    }

    // ── Control bar ─────────────────────────────────────────────────────────

    fn accuracy_rms(&self, now: f64, window_s: f64) -> Option<(f64, f64, f64)> {
        let mut n = 0usize;
        let mut s3 = 0.0f64;
        let mut sh = 0.0f64;
        let mut sv = 0.0f64;
        for (t, f) in self.history.iter().rev() {
            if now - t > window_s {
                break;
            }
            n += 1;
            s3 += f.error_m.powi(2);
            let h = f.error_enu[0].powi(2) + f.error_enu[1].powi(2);
            sh += h;
            sv += f.error_enu[2].powi(2);
        }
        (n >= 2).then(|| {
            (
                (s3 / n as f64).sqrt(),
                (sh / n as f64).sqrt(),
                (sv / n as f64).sqrt(),
            )
        })
    }

    fn draw_controls(&mut self, ui: &mut egui::Ui, now: f64) {
        let btn_label = if self.running { "⏸ Pause" } else { "▶ Run" };
        if ui.button(btn_label).clicked() {
            self.running = !self.running;
        }

        ui.separator();
        ui.label("Speed:");
        ui.add(
            egui::Slider::new(&mut self.engine.config.sim_speed, 1.0..=3600.0)
                .logarithmic(true)
                .suffix(" GPS-s/s")
                .text(""),
        );
        ui.separator();

        if ui.button("↺ Reset").clicked() {
            self.reset();
        }

        ui.separator();
        ui.label(format!(
            "GPS SOW: {:.1} s ({:.2} h)",
            self.engine.sim_time(),
            self.engine.sim_time() / 3600.0
        ));

        if let Some(f) = self.latest() {
            ui.separator();
            ui.label(format!("Sats: {}", f.sats.len()));
            ui.separator();
            ui.label(format!("Now: {:.2} m", f.error_m));
            if let Some((r3, _, _)) = self.accuracy_rms(now, 30.0) {
                ui.label(format!("RMS(30s): {:.2} m", r3));
            }
            if let Some(s) = f.speed_mps {
                let kmh = s * 3.6;
                if self.engine.config.movement_enabled {
                    ui.label(format!("Speed: {:.1} m/s ({:.0} km/h)  true {:.1} m/s",
                        s, kmh, self.engine.config.movement_speed_ms));
                } else {
                    ui.label(format!("Speed: {:.1} m/s ({:.0} km/h)", s, kmh));
                }
            }
            ui.separator();
            ui.label(format!("GDOP: {:.2}", f.solution.gdop));
            if !self.engine.faults.is_empty() {
                ui.separator();
                ui.colored_label(COL_FAULT, format!("⚠ {} fault(s)", self.engine.faults.len()));
            }
        }
        ui.separator();
        ui.label(RichText::new("Space: run/pause · R: reset").color(egui::Color32::DARK_GRAY).size(10.0));
    }
}

// ── eframe::App ───────────────────────────────────────────────────────────────

impl eframe::App for GpsApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        // Keyboard shortcuts (ignored while typing in a text field).
        if !ctx.wants_keyboard_input() {
            if ctx.input(|i| i.key_pressed(egui::Key::Space)) {
                self.running = !self.running;
            }
            if ctx.input(|i| i.key_pressed(egui::Key::R)) {
                self.reset();
            }
        }

        let now = ctx.input(|i| i.time);
        let dt = ctx.input(|i| i.unstable_dt).min(0.1);
        if self.running {
            if let Some(frame) = self.engine.tick(dt as f64) {
                if self.history.len() >= MAX_HISTORY {
                    self.history.pop_front();
                }
                self.history.push_back((now, frame));
            }
        }
        let latest = self.latest().cloned();

        // ── Control bar ──────────────────────────────────────────────────────
        egui::TopBottomPanel::top("controls")
            .min_height(32.0)
            .show(ctx, |ui| {
                ui.horizontal_wrapped(|ui| self.draw_controls(ui, now));
            });

        // ── Satellite table ──────────────────────────────────────────────────
        egui::TopBottomPanel::bottom("sat_table")
            .resizable(true)
            .min_height(80.0)
            .default_height(150.0)
            .show(ctx, |ui| {
                ui.heading("Satellites");
                self.draw_sat_table(ui);
            });

        // ── Right panel: settings ────────────────────────────────────────────
        egui::SidePanel::right("settings")
            .resizable(true)
            .default_width(250.0)
            .min_width(200.0)
            .show(ctx, |ui| self.draw_settings(ui));

        // ── Left panel: sky plot + scatter ───────────────────────────────────
        egui::SidePanel::left("left_panel")
            .resizable(true)
            .default_width(360.0)
            .min_width(240.0)
            .show(ctx, |ui| {
                let h = ui.available_height();
                ui.allocate_ui(egui::vec2(ui.available_width(), h * 0.52), |ui| {
                    ui.heading("Sky Plot");
                    self.draw_sky_plot(ui, latest.as_ref());
                });
                ui.separator();
                ui.heading("Position Scatter");
                self.draw_position_scatter(ui);
            });

        // ── Central: error chart + bars + integrity ──────────────────────────
        egui::CentralPanel::default().show(ctx, |ui| {
            let h = ui.available_height();
            ui.allocate_ui(egui::vec2(ui.available_width(), h * 0.42), |ui| {
                ui.heading("Position Error Over Time");
                self.draw_error_plot(ui);
            });
            ui.allocate_ui(egui::vec2(ui.available_width(), h * 0.30), |ui| {
                ui.columns(2, |cols| {
                    cols[0].heading("Pseudorange Residuals");
                    if let Some(f) = &latest {
                        self.draw_residual_bars(&mut cols[0], f);
                    } else {
                        cols[0].label("No data yet.");
                    }
                    cols[1].heading("Ionosphere / Troposphere Delays");
                    if let Some(f) = &latest {
                        self.draw_delay_bars(&mut cols[1], f);
                    } else {
                        cols[1].label("No data yet.");
                    }
                });
            });
            ui.separator();
            self.draw_integrity_panel(ui, now);
            ui.separator();
            ui.heading("Receiver Clock Estimate Error");
            self.draw_clock_plot(ui);
        });

        ctx.request_repaint();
    }
}
