use std::{f64::consts::PI};

#[derive(Debug)]
pub enum ApproxError {
    ToleranceNotReached { best_error: f64 },
}

/// Chebyshev coefficients of f on [a, b].
pub fn fit(f: impl Fn(f64) -> f64, a: f64, b: f64, degree: usize) -> Vec<f64> {
    let n: usize = degree + 1;
    let angle = |k: usize| PI * (k as f64 + 0.5) / n as f64;
    let ys: Vec<f64> = (0..n)
        .map(|k| f((a + b) / 2.0 + (b - a) / 2.0 * angle(k).cos()))
        .collect();

    (0..n)
        .map(|j: usize| {
            let s: f64 = ys.iter().enumerate()
                .map(|(k, y)| y * (j as f64 * angle(k)).cos())
                .sum();
            if j == 0 { s / n as f64 } else { 2.0 * s / n as f64 }
        })
        .collect()
    }

/// Evaluate the approximation at x (Clenshaw's method).
pub fn eval(coeffs: &[f64], a: f64, b: f64, x: f64) -> f64 {
    let t = (2.0 * x - a - b) / (b - a);
    let (mut b1, mut b2) = (0.0, 0.0);
    for c in coeffs.iter().skip(1).rev() {
        let b0=  c + 2.0 * t * b1 - b2;
        b2 = b1;
        b1 = b0;
    }

    coeffs[0] + t * b1 - b2
}

/// Largest |f(x) - eval(x)| over 1001 evenly spaced points, ends included.
pub fn max_error(f: impl Fn(f64) -> f64, coeffs: &[f64], a: f64, b: f64) -> f64 {
    (0..=1000)
        .map(|i| a + (b - a) * (i as f64) / 1000.0)
        .map(|x| (f(x) - eval(coeffs, a, b, x)).abs())
        .fold(0.0, f64::max)
}

/// Try degrees 0..=50 and return the first fit whose error is <= tol.
pub fn approximate(f: impl Fn(f64) -> f64, a: f64, b: f64, tol: f64)
    -> Result<Vec<f64>, ApproxError> {
    let mut min_err = f64::INFINITY;

    (0..=50)
        .find_map(|deg| {
            let coeffs = fit(&f, a, b, deg);
            let err = max_error(&f, &coeffs, a, b);
            if err <= tol {
                Some(coeffs)
            } else {
                min_err = min_err.min(err);
                None
            }
        })
        .ok_or_else(|| ApproxError::ToleranceNotReached { best_error: min_err })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exp_needs_degree_4() {
        let coeffs = approximate(f64::exp, -1.0, 1.0, 1e-3).unwrap();
        assert_eq!(coeffs.len(), 5); // degree 4 = 5 coefficients
    }

    #[test]
    fn abs_is_too_hard() {
        assert!(approximate(f64::abs, -1.0, 1.0, 1e-3).is_err());
    }
}