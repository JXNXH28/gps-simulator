//! Stochastic noise sources for GPS pseudorange simulation.
//!
//! Receiver thermal noise and SV clock/orbit error are modeled as zero-mean
//! Gaussian. Multipath uses the elevation-dependent RTCA DO-229 sigma model and
//! can optionally be time-correlated (first-order Gauss-Markov) — real multipath
//! changes slowly with satellite geometry and does not average out like white
//! noise.

use rand::Rng;
use rand_distr::{Distribution, Normal};

/// Receiver thermal noise sample N(0, sigma²). Typical sigma: 0.3 m.
pub fn receiver_noise(sigma: f64, rng: &mut impl Rng) -> f64 {
    Normal::new(0.0, sigma).unwrap().sample(rng)
}

/// Elevation-dependent multipath 1σ (RTCA DO-229 model).
///
/// sigma_mp = 0.13 + 0.53 · exp(−el_deg / 10). Ranges from ~0.33 m at 10°
/// elevation to 0.13 m at zenith.
pub fn multipath_sigma(elevation_rad: f64) -> f64 {
    0.13 + 0.53 * (-elevation_rad.to_degrees() / 10.0).exp()
}

/// White (epoch-independent) multipath sample. See also [`gauss_markov`] for a
/// time-correlated alternative.
pub fn multipath(elevation_rad: f64, rng: &mut impl Rng) -> f64 {
    Normal::new(0.0, multipath_sigma(elevation_rad)).unwrap().sample(rng)
}

/// First-order Gauss-Markov step: `x_k+1 = α·x_k + σ·√(1−α²)·w`, w ~ N(0, 1).
///
/// `alpha = exp(−dt / τ)` carries the correlation over a step of `dt` seconds
/// for a process with correlation time τ. The stationary variance is σ²
/// regardless of the step size.
pub fn gauss_markov(prev: f64, sigma: f64, alpha: f64, rng: &mut impl Rng) -> f64 {
    let w: f64 = Normal::new(0.0, 1.0).unwrap().sample(rng);
    alpha * prev + sigma * (1.0 - alpha * alpha).max(0.0).sqrt() * w
}

/// Stationary (first) sample of a Gauss-Markov multipath process.
pub fn gauss_markov_init(sigma: f64, rng: &mut impl Rng) -> f64 {
    Normal::new(0.0, sigma).unwrap().sample(rng)
}

/// Aggregate SV clock + orbit error remaining in the corrected pseudorange
/// after the receiver applies the broadcast clock/ephemeris. Typical sigma: 1.5 m.
pub fn sv_clock_orbit(sigma: f64, rng: &mut impl Rng) -> f64 {
    Normal::new(0.0, sigma).unwrap().sample(rng)
}

/// Range-rate (Doppler) measurement noise. Typical sigma: 0.05 m/s.
pub fn doppler_noise(sigma_mps: f64, rng: &mut impl Rng) -> f64 {
    Normal::new(0.0, sigma_mps).unwrap().sample(rng)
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
        let sigma_10  = multipath_sigma(10.0_f64.to_radians());
        let sigma_90  = multipath_sigma(90.0_f64.to_radians());
        assert!((sigma_10 - 0.325).abs() < 0.01, "sigma_10={:.3}", sigma_10);
        assert!((sigma_90 - 0.130).abs() < 0.01, "sigma_90={:.3}", sigma_90);
    }

    #[test]
    fn gauss_markov_stationary_and_correlated() {
        let mut rng = rand::rngs::StdRng::seed_from_u64(3);
        let sigma: f64 = 0.5;
        let tau: f64 = 90.0;
        let dt: f64 = 1.0;
        let alpha = (-dt / tau).exp();
        let n = 20_000;
        let mut x = gauss_markov_init(sigma, &mut rng);
        let mut sum_sq = 0.0;
        let mut sum_lag = 0.0;
        let mut prev = x;
        for _ in 0..n {
            x = gauss_markov(x, sigma, alpha, &mut rng);
            sum_sq += x * x;
            sum_lag += x * prev;
            prev = x;
        }
        let var = sum_sq / n as f64;
        let lag1_corr = (sum_lag / n as f64) / var;
        assert!((var.sqrt() - sigma).abs() < sigma * 0.1, "std = {:.4}", var.sqrt());
        // Lag-1 autocorrelation should be close to alpha = exp(-1/90) ≈ 0.989
        assert!((lag1_corr - alpha).abs() < 0.02, "lag1 = {:.4} vs alpha = {:.4}", lag1_corr, alpha);
    }
}
