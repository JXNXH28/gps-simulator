//! Small special-functions toolkit: regularized incomplete gamma and the
//! chi-squared CDF / quantile used for RAIM thresholds.
//!
//! Implementations follow Numerical Recipes (Lanczos ln Γ; series expansion and
//! Lentz continued fraction for P(a, x)). No external dependencies.

/// Lanczos coefficients (g = 7, n = 9, Godfrey's set).
/// (The extra digits beyond f64 precision are kept for source fidelity.)
#[allow(clippy::excessive_precision)]
const LANCZOS: [f64; 9] = [
    0.99999999999980993,
    676.5203681218851,
    -1259.1392167224028,
    771.32342877765313,
    -176.61502916214059,
    12.507343278686905,
    -0.13857109526572012,
    9.9843695780195716e-6,
    1.5056327351493116e-7,
];

/// Natural logarithm of Γ(x) for x > 0 (Lanczos approximation).
pub fn ln_gamma(x: f64) -> f64 {
    assert!(x > 0.0, "ln_gamma undefined for x <= 0");
    if x < 0.5 {
        // Reflection: Γ(x)·Γ(1−x) = π / sin(πx)
        let s = (std::f64::consts::PI * x).sin();
        return std::f64::consts::PI.ln() - s.ln() - ln_gamma(1.0 - x);
    }
    let t = x + 6.5; // x - 1 + g + 0.5 with g = 7
    let mut a = LANCZOS[0];
    for (k, &c) in LANCZOS.iter().enumerate().skip(1) {
        a += c / (x - 1.0 + k as f64);
    }
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x - 0.5) * t.ln() - t + a.ln()
}

/// Regularized lower incomplete gamma P(a, x) = γ(a, x) / Γ(a).
pub fn gamma_p(a: f64, x: f64) -> f64 {
    assert!(a > 0.0);
    if x <= 0.0 {
        return 0.0;
    }
    let gln = ln_gamma(a);
    if x < a + 1.0 {
        // Series representation (converges fast for x < a+1).
        let mut ap = a;
        let mut term = 1.0 / a;
        let mut sum = term;
        for _ in 0..10_000 {
            ap += 1.0;
            term *= x / ap;
            sum += term;
            if term.abs() < sum.abs() * 1e-15 {
                break;
            }
        }
        (sum * (-x + a * x.ln() - gln).exp()).clamp(0.0, 1.0)
    } else {
        // Continued fraction (Lentz) for Q = 1 − P.
        const TINY: f64 = 1e-300;
        let mut b = x + 1.0 - a;
        let mut c = 1.0 / TINY;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..10_000 {
            let an = -(i as f64) * (i as f64 - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < TINY {
                d = TINY;
            }
            c = b + an / c;
            if c.abs() < TINY {
                c = TINY;
            }
            d = 1.0 / d;
            let delta = d * c;
            h *= delta;
            if (delta - 1.0).abs() < 1e-15 {
                break;
            }
        }
        let q = (-x + a * x.ln() - gln).exp() * h;
        (1.0 - q).clamp(0.0, 1.0)
    }
}

/// Chi-squared CDF with `dof` degrees of freedom.
pub fn chi2_cdf(x: f64, dof: f64) -> f64 {
    gamma_p(0.5 * dof, 0.5 * x)
}

/// Chi-squared quantile (inverse CDF): returns x with P(χ²_dof ≤ x) = p.
///
/// Bisection with automatic bracketing; ~1e-12 relative accuracy.
pub fn chi2_quantile(p: f64, dof: f64) -> f64 {
    assert!(dof > 0.0, "dof must be positive");
    assert!(p > 0.0 && p < 1.0, "p must be in (0, 1)");
    let mut lo = 0.0;
    let mut hi = dof.max(1.0);
    while chi2_cdf(hi, dof) < p {
        hi = hi * 2.0 + 2.0;
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if chi2_cdf(mid, dof) < p {
            lo = mid;
        } else {
            hi = mid;
        }
        if hi - lo < 1e-12 * hi.max(1.0) {
            break;
        }
    }
    0.5 * (lo + hi)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ln_gamma_known_values() {
        assert!(ln_gamma(1.0).abs() < 1e-12, "lnΓ(1) = {}", ln_gamma(1.0));
        // Γ(5) = 4! = 24
        assert!((ln_gamma(5.0) - 24.0_f64.ln()).abs() < 1e-12);
        // Γ(0.5) = √π
        assert!((ln_gamma(0.5) - std::f64::consts::PI.sqrt().ln()).abs() < 1e-12);
    }

    #[test]
    fn gamma_p_limits() {
        assert_eq!(gamma_p(2.0, 0.0), 0.0);
        assert!(gamma_p(2.0, 100.0) > 0.999999);
        // P(a, x) increasing in x
        assert!(gamma_p(3.0, 4.0) < gamma_p(3.0, 5.0));
    }

    #[test]
    fn chi2_quantile_matches_do208_table() {
        // RTCA DO-208 style table at p_fa = 0.001 (i.e. 0.999 quantile).
        let table = [10.83, 13.82, 16.27, 18.47, 20.52, 22.46, 24.32];
        for (i, &expect) in table.iter().enumerate() {
            let dof = (i + 1) as f64;
            let q = chi2_quantile(0.999, dof);
            assert!((q - expect).abs() < 0.01, "dof {}: {} vs {}", dof, q, expect);
        }
    }

    #[test]
    fn chi2_quantile_beyond_table() {
        // No table lookup: DOF 12, p = 0.999 → 32.91 and p = 0.99999 → 45.08
        // (standard chi-squared tables / R qchisq).
        let q1 = chi2_quantile(0.999, 12.0);
        assert!((q1 - 32.91).abs() < 0.01, "q1 = {}", q1);
        let q2 = chi2_quantile(0.99999, 12.0);
        assert!((q2 - 45.08).abs() < 0.01, "q2 = {}", q2);
    }

    #[test]
    fn chi2_cdf_roundtrip() {
        for dof in [1.0, 4.0, 9.0] {
            let x = chi2_quantile(0.95, dof);
            assert!((chi2_cdf(x, dof) - 0.95).abs() < 1e-9, "dof {}", dof);
        }
    }
}
