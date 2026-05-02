//! RINEX 2.11 navigation file parser.
//!
//! Parses column-fixed GPS broadcast navigation files (`.nnN` format) into
//! [`Ephemeris`] records and optional [`KlobucharParams`].
//!
//! All fields of [`Ephemeris`] and [`KlobucharParams`] are `pub`, so you can
//! construct records directly without a file for testing or simulation.

use chrono::NaiveDate;

/// Eight Klobuchar ionospheric model coefficients broadcast in the RINEX header.
///
/// These are extracted from the `ION ALPHA` / `ION BETA` or `IONOSPHERIC CORR`
/// header records. When absent from the file, [`RinexNav::klobuchar`] is `None`
/// and [`crate::errors::iono_fallback`] should be used instead.
pub struct KlobucharParams {
    /// Alpha coefficients α₀–α₃ of the Klobuchar model (IS-GPS-200 §20.3.3.5.2.5).
    pub alpha: [f64; 4],
    /// Beta coefficients β₀–β₃ of the Klobuchar model (IS-GPS-200 §20.3.3.5.2.5).
    pub beta: [f64; 4],
}

/// GPS broadcast ephemeris record for a single satellite epoch.
///
/// Field names and units follow IS-GPS-200 Table 20-III / Table 20-IV.
/// All angles are in radians; distances in meters; time in GPS seconds-of-week.
///
/// Records can be constructed directly without parsing a file:
/// ```rust
/// use gps_core::rinex::Ephemeris;
/// let eph = Ephemeris {
///     prn: 1,
///     toc: 388800.0,
///     toe: 388800.0,
///     af0: 0.0, af1: 0.0, af2: 0.0,
///     iode: 0.0,
///     crs: 0.0, delta_n: 0.0, m0: 0.0,
///     cuc: 0.0, e: 0.001, cus: 0.0,
///     sqrt_a: 5153.7,
///     cic: 0.0, omega0: 0.0, cis: 0.0,
///     i0: 0.95, crc: 0.0, omega: 0.0,
///     omega_dot: -8.0e-9, idot: 0.0,
///     gps_week: 1800.0, tgd: 0.0,
/// };
/// ```
pub struct Ephemeris {
    /// Satellite PRN number (1–32 for GPS Block II/IIR/IIF).
    pub prn: u32,
    /// Time of clock — GPS seconds-of-week at the clock polynomial reference epoch.
    pub toc: f64,
    /// Time of ephemeris — GPS seconds-of-week at the orbital elements reference epoch.
    pub toe: f64,
    /// Clock bias coefficient a_f0 (seconds).
    pub af0: f64,
    /// Clock drift coefficient a_f1 (seconds/second).
    pub af1: f64,
    /// Clock drift rate a_f2 (seconds/second²).
    pub af2: f64,
    /// Issue of data ephemeris (IODE).
    pub iode: f64,
    /// Amplitude of sine correction to orbit radius (meters).
    pub crs: f64,
    /// Mean motion difference from computed value Δn (radians/second).
    pub delta_n: f64,
    /// Mean anomaly at reference time M₀ (radians).
    pub m0: f64,
    /// Amplitude of cosine correction to argument of latitude (radians).
    pub cuc: f64,
    /// Orbital eccentricity e (dimensionless).
    pub e: f64,
    /// Amplitude of sine correction to argument of latitude (radians).
    pub cus: f64,
    /// Square root of semi-major axis √A (meters^0.5).
    pub sqrt_a: f64,
    /// Amplitude of cosine correction to inclination (radians).
    pub cic: f64,
    /// Longitude of ascending node at weekly epoch Ω₀ (radians).
    pub omega0: f64,
    /// Amplitude of sine correction to inclination (radians).
    pub cis: f64,
    /// Inclination angle at reference time i₀ (radians).
    pub i0: f64,
    /// Amplitude of cosine correction to orbit radius (meters).
    pub crc: f64,
    /// Argument of perigee ω (radians).
    pub omega: f64,
    /// Rate of right ascension dΩ/dt (radians/second).
    pub omega_dot: f64,
    /// Rate of inclination di/dt (radians/second).
    pub idot: f64,
    /// GPS week number (continuous, not modulo 1024).
    pub gps_week: f64,
    /// Group delay differential T_GD (seconds). Correct L1 pseudoranges by subtracting T_GD × c.
    pub tgd: f64,
}

/// Parsed contents of a RINEX 2.11 GPS navigation file.
pub struct RinexNav {
    /// Klobuchar ionospheric correction parameters from the file header, if present.
    pub klobuchar: Option<KlobucharParams>,
    /// All ephemeris records in file order. Multiple records per PRN are common;
    /// callers should select the record whose [`Ephemeris::toe`] is closest to the
    /// desired simulation time.
    pub records: Vec<Ephemeris>,
}

/// Parse a 19-char fixed-width field from a RINEX line.
/// Uses `.get()` so it never panics on short lines (returns 0.0 instead).
fn field(line: &str, start: usize, end: usize) -> f64 {
    line.get(start..end)
        .unwrap_or("")
        .trim()
        .parse::<f64>()
        .unwrap_or(0.0)
}

/// Parse the four 19-char broadcast orbit fields from a continuation line.
///
/// Fields occupy byte ranges [4..23], [23..42], [42..61], [61..80].
/// Fixed-column slicing is mandatory: adjacent negatives (e.g. `1.23e-09-4.56e+00`)
/// are not whitespace-separated and will silently merge if `split_whitespace()` is used.
fn parse_orb_line(line: &str) -> [f64; 4] {
    [field(line, 4, 23), field(line, 23, 42), field(line, 42, 61), field(line, 61, 80)]
}

/// Convert a calendar date + time-of-day to GPS seconds-of-week.
///
/// GPS week 0 started on 1980-01-06 (Sunday). Returns the number of seconds
/// elapsed since the most recent Sunday midnight.
fn to_gps_sow(year: i32, month: u32, day: u32, hour: f64, minute: f64, second: f64) -> f64 {
    let gps_epoch = NaiveDate::from_ymd_opt(1980, 1, 6).unwrap();
    let date = NaiveDate::from_ymd_opt(year, month, day).unwrap();
    let days = (date - gps_epoch).num_days();
    let dow = (days % 7) as f64;
    dow * 86400.0 + hour * 3600.0 + minute * 60.0 + second
}

/// Parse a RINEX 2.11 GPS navigation file from disk.
///
/// Reads the IONOSPHERIC CORR header records (GPSA/GPSB) to populate
/// [`RinexNav::klobuchar`], then parses all broadcast orbit records into
/// [`RinexNav::records`].
///
/// # Errors
///
/// Returns [`std::io::Error`] if the file cannot be read. Parse errors within
/// individual records are silently skipped (malformed fields default to `0.0`).
///
/// # Example
///
/// ```rust,no_run
/// let nav = gps_core::rinex::parse("ephemeris/brdc3360.13n")
///     .expect("failed to load RINEX navigation file");
/// println!("Loaded {} records", nav.records.len());
/// ```
pub fn parse<P: AsRef<std::path::Path>>(path: P) -> Result<RinexNav, std::io::Error> {
    let content = std::fs::read_to_string(path)?;

    let mut lines_iter = content.lines();
    let mut klobuchar: Option<KlobucharParams> = None;
    let mut gpsa: Option<[f64; 4]> = None;
    let mut gpsb: Option<[f64; 4]> = None;

    // ── Header ──────────────────────────────────────────────────────────────
    for line in &mut lines_iter {
        let label = line.get(60..).unwrap_or("").trim();
        if label.starts_with("END OF HEADER") {
            break;
        }
        if label.starts_with("IONOSPHERIC CORR") {
            let corr_type = line.get(0..4).unwrap_or("").trim();
            let vals: Vec<f64> = line
                .get(5..)
                .unwrap_or("")
                .split_whitespace()
                .take(4)
                .map(|s| s.parse::<f64>().unwrap_or(0.0))
                .collect();
            if vals.len() == 4 {
                let arr = [vals[0], vals[1], vals[2], vals[3]];
                match corr_type {
                    "GPSA" => gpsa = Some(arr),
                    "GPSB" => gpsb = Some(arr),
                    _ => {}
                }
            }
        }
    }
    if let (Some(alpha), Some(beta)) = (gpsa, gpsb) {
        klobuchar = Some(KlobucharParams { alpha, beta });
    }

    // ── Records ─────────────────────────────────────────────────────────────
    let body: Vec<&str> = lines_iter.collect();
    let mut records = Vec::new();
    let mut i = 0;

    while i < body.len() {
        let line = body[i];

        // Detect GPS epoch line: 'G' + 2 ASCII digits at cols 0-2, long enough for parsing
        let is_epoch = line.len() >= 23
            && line.starts_with('G')
            && line[1..2].chars().all(|c| c.is_ascii_digit())
            && line[2..3].chars().all(|c| c.is_ascii_digit());

        if !is_epoch || i + 7 >= body.len() {
            i += 1;
            continue;
        }

        // ── Epoch line ──────────────────────────────────────────────────────
        // Format: G<PRN> <YYYY> <MM> <DD> <HH> <mm> <ss><af0><af1><af2>
        // Column offsets (0-based, 19-char clock fields):
        //   PRN 1..3  Year 4..8  Month 9..11  Day 12..14
        //   Hour 15..17  Min 18..20  Sec 21..23
        //   af0 23..42   af1 42..61   af2 61..80
        let prn: u32 = line[1..3].trim().parse().unwrap_or(0);
        let year: i32 = line[4..8].trim().parse().unwrap_or(0);
        let month: u32 = line[9..11].trim().parse().unwrap_or(0);
        let day: u32 = line[12..14].trim().parse().unwrap_or(0);
        let hour: f64 = line[15..17].trim().parse().unwrap_or(0.0);
        let minute: f64 = line[18..20].trim().parse().unwrap_or(0.0);
        let second: f64 = line[21..23].trim().parse().unwrap_or(0.0);
        let toc = to_gps_sow(year, month, day, hour, minute, second);
        let af0 = field(line, 23, 42);
        let af1 = field(line, 42, 61);
        let af2 = field(line, 61, 80);

        // ── Broadcast orbit lines (L2–L8) ───────────────────────────────────
        // L2: [iode, crs, delta_n, m0]
        // L3: [cuc, e, cus, sqrt_a]
        // L4: [toe, cic, omega0, cis]
        // L5: [i0, crc, omega, omega_dot]
        // L6: [idot, codes_on_l2, gps_week, l2_p_flag]
        // L7: [sv_accuracy, sv_health, tgd, iodc]
        // L8: [transmission_time, fit_interval, spare, spare]
        let l2 = parse_orb_line(body[i + 1]);
        let l3 = parse_orb_line(body[i + 2]);
        let l4 = parse_orb_line(body[i + 3]);
        let l5 = parse_orb_line(body[i + 4]);
        let l6 = parse_orb_line(body[i + 5]);
        let l7 = parse_orb_line(body[i + 6]);

        records.push(Ephemeris {
            prn,
            toc,
            toe: l4[0],
            af0,
            af1,
            af2,
            iode: l2[0],
            crs: l2[1],
            delta_n: l2[2],
            m0: l2[3],
            cuc: l3[0],
            e: l3[1],
            cus: l3[2],
            sqrt_a: l3[3],
            cic: l4[1],
            omega0: l4[2],
            cis: l4[3],
            i0: l5[0],
            crc: l5[1],
            omega: l5[2],
            omega_dot: l5[3],
            idot: l6[0],
            gps_week: l6[2],
            tgd: l7[2],
        });

        i += 8;
    }

    Ok(RinexNav { klobuchar, records })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn load() -> RinexNav {
        parse("../ephemeris/brdc3360.13n").unwrap()
    }

    #[test]
    fn record_count() {
        assert_eq!(load().records.len(), 422);
    }

    #[test]
    fn klobuchar_absent() {
        assert!(load().klobuchar.is_none());
    }

    #[test]
    fn first_record_g29() {
        let nav = load();
        let g29 = nav.records.iter().find(|r| r.prn == 29).unwrap();
        assert!((g29.toc - 28800.0).abs() < 1.0, "toc = {}", g29.toc);
        assert!((g29.toe - 28800.0).abs() < 1.0, "toe = {}", g29.toe);
        assert!((g29.af0 - 4.914994351566e-04).abs() < 1e-16, "af0 = {}", g29.af0);
        assert!((g29.e - 1.486256369390e-03).abs() < 1e-16, "e = {}", g29.e);
        assert!((g29.sqrt_a - 5.153788955688e+03).abs() < 1e-8, "sqrt_a = {}", g29.sqrt_a);
    }

    #[test]
    fn adjacent_negative_fields() {
        // G25 line 2: `     2.400000000000e+01-1.269062500000e+02 3.936235337676e-09-2.923193544779e+00`
        // Field at [23..42] must be -1.269062500000e+02 (adjacent to preceding positive).
        let nav = load();
        let g25 = nav.records.iter().find(|r| r.prn == 25).unwrap();
        assert!(
            (g25.crs - (-1.269062500000e+02)).abs() < 1e-8,
            "crs = {} (adjacent-negative field)",
            g25.crs
        );
    }

    #[test]
    fn gps_week_field() {
        let nav = load();
        let g29 = nav.records.iter().find(|r| r.prn == 29).unwrap();
        assert!((g29.gps_week - 1769.0).abs() < 0.5, "gps_week = {}", g29.gps_week);
    }

    #[test]
    fn parse_orb_line_adjacent_negative() {
        let line = "     2.400000000000e+01-1.269062500000e+02 3.936235337676e-09-2.923193544779e+00";
        let f = parse_orb_line(line);
        assert!((f[0] - 24.0).abs() < 1e-10);
        assert!((f[1] - (-126.90625)).abs() < 1e-6);
        assert!((f[2] - 3.936235337676e-09).abs() < 1e-20);
        assert!((f[3] - (-2.923193544779)).abs() < 1e-10);
    }
}
