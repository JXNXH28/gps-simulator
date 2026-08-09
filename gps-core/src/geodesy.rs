//! WGS-84 geodetic coordinate conversions and local ENU frames.
//!
//! The simulation works in ECEF, but elevation/azimuth, mapping functions, and
//! error displays are naturally expressed in a local East-North-Up frame defined
//! by the *geodetic* (ellipsoid normal) latitude. Using the geocentric radial
//! direction instead misplaces "up" by up to ~0.19° at mid latitudes.

use nalgebra::Matrix3;

/// WGS-84 semi-major axis (m).
pub const WGS84_A: f64 = 6_378_137.0;
/// WGS-84 flattening.
pub const WGS84_F: f64 = 1.0 / 298.257223563;
/// WGS-84 first eccentricity squared.
pub const WGS84_E2: f64 = WGS84_F * (2.0 - WGS84_F);

/// Geodetic coordinates (WGS-84).
#[derive(Debug, Clone, Copy)]
pub struct Geodetic {
    /// Geodetic latitude (rad), positive north.
    pub lat: f64,
    /// Longitude (rad), positive east.
    pub lon: f64,
    /// Height above the ellipsoid (m).
    pub height: f64,
}

/// ECEF (m) → geodetic via Bowring's closed form (cm-level for typical heights).
///
/// Note: the height formula degenerates within ~1 km of the poles; irrelevant
/// for terrestrial receiver simulation.
pub fn ecef_to_geodetic(pos: &[f64; 3]) -> Geodetic {
    let b = WGS84_A * (1.0 - WGS84_F);
    let ep2 = (WGS84_A * WGS84_A - b * b) / (b * b);
    let (x, y, z) = (pos[0], pos[1], pos[2]);
    let p = (x * x + y * y).sqrt();
    let theta = f64::atan2(z * WGS84_A, p * b);
    let (st, ct) = theta.sin_cos();
    let lat = f64::atan2(
        z + ep2 * b * st * st * st,
        p - WGS84_E2 * WGS84_A * ct * ct * ct,
    );
    let lon = f64::atan2(y, x);
    let n = WGS84_A / (1.0 - WGS84_E2 * lat.sin() * lat.sin()).sqrt();
    let height = p / lat.cos() - n;
    Geodetic { lat, lon, height }
}

/// Geodetic → ECEF (m).
pub fn geodetic_to_ecef(geo: &Geodetic) -> [f64; 3] {
    let (slat, clat) = geo.lat.sin_cos();
    let (slon, clon) = geo.lon.sin_cos();
    let n = WGS84_A / (1.0 - WGS84_E2 * slat * slat).sqrt();
    [
        (n + geo.height) * clat * clon,
        (n + geo.height) * clat * slon,
        (n * (1.0 - WGS84_E2) + geo.height) * slat,
    ]
}

/// ECEF→ENU rotation matrix at geodetic (lat, lon). Rows are the E, N, U unit
/// vectors expressed in ECEF: `v_enu = R * v_ecef`.
pub fn enu_rotation(lat: f64, lon: f64) -> Matrix3<f64> {
    let (sl, cl) = lon.sin_cos();
    let (sp, cp) = lat.sin_cos();
    Matrix3::new(
        -sl, cl, 0.0,
        -sp * cl, -sp * sl, cp,
        cp * cl, cp * sl, sp,
    )
}

/// Convert an ECEF displacement to local ENU at the reference ECEF position.
pub fn ecef_to_enu(delta: [f64; 3], ref_ecef: &[f64; 3]) -> [f64; 3] {
    let geo = ecef_to_geodetic(ref_ecef);
    let r = enu_rotation(geo.lat, geo.lon);
    let v = r * nalgebra::Vector3::new(delta[0], delta[1], delta[2]);
    [v[0], v[1], v[2]]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The CLI/GUI "Munich" receiver position used throughout the project.
    const MUNICH: [f64; 3] = [4_177_984.9, 855_793.5, 4_727_443.1];

    #[test]
    fn munich_geodetic_plausible() {
        let g = ecef_to_geodetic(&MUNICH);
        let lat_deg = g.lat.to_degrees();
        let lon_deg = g.lon.to_degrees();
        assert!(lat_deg > 48.0 && lat_deg < 48.3, "lat = {} deg", lat_deg);
        assert!(lon_deg > 11.4 && lon_deg < 11.7, "lon = {} deg", lon_deg);
        assert!(g.height > 0.0 && g.height < 1500.0, "h = {} m", g.height);
    }

    #[test]
    fn roundtrip_ecef_geodetic_ecef() {
        let g0 = Geodetic {
            lat: 48.14_f64.to_radians(),
            lon: 11.57_f64.to_radians(),
            height: 520.0,
        };
        let ecef = geodetic_to_ecef(&g0);
        let g1 = ecef_to_geodetic(&ecef);
        assert!((g1.lat - g0.lat).abs() < 1e-11, "lat err {} rad", (g1.lat - g0.lat).abs());
        assert!((g1.lon - g0.lon).abs() < 1e-11, "lon err {} rad", (g1.lon - g0.lon).abs());
        assert!((g1.height - g0.height).abs() < 1e-3, "h err {} m", (g1.height - g0.height).abs());
    }

    #[test]
    fn enu_rotation_orthonormal() {
        let r = enu_rotation(0.84, 0.20);
        let ident = r * r.transpose();
        for i in 0..3 {
            for j in 0..3 {
                let expect = if i == j { 1.0 } else { 0.0 };
                assert!((ident[(i, j)] - expect).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn ecef_to_enu_vertical_stays_up() {
        // A displacement along the ellipsoid normal must map to pure Up.
        let g = ecef_to_geodetic(&MUNICH);
        let (slat, clat) = g.lat.sin_cos();
        let (slon, clon) = g.lon.sin_cos();
        let up_ecef = [clat * clon * 100.0, clat * slon * 100.0, slat * 100.0];
        let enu = ecef_to_enu(up_ecef, &MUNICH);
        assert!(enu[0].abs() < 1e-6 && enu[1].abs() < 1e-6, "horizontal leak: {:?}", enu);
        assert!((enu[2] - 100.0).abs() < 1e-6, "up = {}", enu[2]);
    }
}
