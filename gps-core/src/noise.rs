//! Stochastic noise sources for GPS pseudorange simulation.
//!
//! Three zero-mean Gaussian samples: receiver thermal noise, elevation-dependent
//! multipath, and SV clock/orbit residual. Call once per satellite per epoch.

use rand::Rng;
use rand_distr::{Distribution, Normal};

/// Receiver thermal noise sample N(0, sigma^2). Typical sigma: 0.3 m.
pub fn receiver_noise(sigma: f64, rng: &mut impl Rng) -> f64 {
    Normal::new(0.0, sigma).unwrap().sample(rng)
}

/// Elevation-dependent multipath sample (RTCA DO-229 model).
///
/// sigma_mp = 0.13 + 0.53 * exp(-el_deg / 10). Ranges from ~0.33 m at 10 deg to 0.13 m at zenith.
pub fn multipath(elevation_rad: f64, rng: &mut impl Rng) -> f64 {
    let sigma_mp = 0.13 + 0.53 * (-elevation_rad.to_degrees() / 10.0).exp();
    Normal::new(0.0, sigma_mp).unwrap().sample(rng)
}

/// Residual SV clock and orbit error after broadcast ephemeris correction. Typical sigma: 1.5 m.
pub fn sv_clock_orbit(sigma: f64, rng: &mut impl Rng) -> f64 {
    Normal::new(0.0, sigma).unwrap().sample(rng)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;

    #[test]
    fn receiver_noise_statistics() {
        let mut rng = rand::rngs::StdRng::seed_from_u64(0);
        let sigma = 0.3;
        let n = 10_000;
        let samples: Vec<f64> = (0..n).map(|_| receiver_noise(sigma, &mut rng)).collect();
        let mean = samples.iter().sum::<f64>() / n as f64;
        let std = (samples.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / n as f64).sqrt();
        assert!(mean.abs() < 0.05, "mean = {:.4}", mean);
        assert!((std - sigma).abs() < sigma * 0.1, "std = {:.4} vs sigma = {:.4}", std, sigma);
    }

    #[test]
    fn sv_clock_orbit_statistics() {
        let mut rng = rand::rngs::StdRng::seed_from_u64(1);
        let sigma = 1.5;
        let n = 10_000;
        let samples: Vec<f64> = (0..n).map(|_| sv_clock_orbit(sigma, &mut rng)).collect();
        let mean = samples.iter().sum::<f64>() / n as f64;
        let std = (samples.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / n as f64).sqrt();
        assert!(mean.abs() < 0.1, "mean = {:.4}", mean);
        assert!((std - sigma).abs() < sigma * 0.1, "std = {:.4} vs sigma = {:.4}", std, sigma);
    }

    #[test]
    fn multipath_larger_at_low_elevation() {
        let mut rng = rand::rngs::StdRng::seed_from_u64(2);
        let n = 10_000;
        let rms_low  = (0..n).map(|_| multipath(10.0_f64.to_radians(), &mut rng).powi(2)).sum::<f64>() / n as f64;
        let rms_high = (0..n).map(|_| multipath(80.0_f64.to_radians(), &mut rng).powi(2)).sum::<f64>() / n as f64;
        assert!(rms_low > rms_high * 3.0, "RMS_low={:.4} RMS_high={:.4}", rms_low.sqrt(), rms_high.sqrt());
    }

    #[test]
    fn multipath_sigma_model() {
        let sigma_10  = 0.13 + 0.53 * (-10.0_f64 / 10.0).exp();
        let sigma_90  = 0.13 + 0.53 * (-90.0_f64 / 10.0).exp();
        assert!((sigma_10 - 0.325).abs() < 0.01, "sigma_10={:.3}", sigma_10);
        assert!((sigma_90 - 0.130).abs() < 0.01, "sigma_90={:.3}", sigma_90);
    }
}
