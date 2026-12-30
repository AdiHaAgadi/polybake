//! The numerical core: Chebyshev interpolation on an interval `[a, b]`.
//!
//! These functions do not check their inputs. [`Approximation`](crate::Approximation)
//! makes sure the range is finite with `a < b` and that there is at least one
//! coefficient before calling them.

use std::f64::consts::PI;

use crate::ApproxError;

/// How many evenly spaced points, ends included, are used to measure the error.
pub(crate) const ERROR_SAMPLES: usize = 1001;

/// Map `x` in `[a, b]` to `t` in `[-1, 1]`.
fn to_unit(x: f64, a: f64, b: f64) -> f64 {
    (2.0 * x - a - b) / (b - a)
}

/// Map `t` in `[-1, 1]` to `x` in `[a, b]`.
fn from_unit(t: f64, a: f64, b: f64) -> f64 {
    (a + b) / 2.0 + (b - a) / 2.0 * t
}

/// Call `f` at `x`. Fails if the result is NaN or infinite.
pub(crate) fn sample(f: impl Fn(f64) -> f64, x: f64) -> Result<f64, ApproxError> {
    let value = f(x);
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ApproxError::NonFiniteValue { x, value })
    }
}

/// Chebyshev coefficients of the polynomial of degree `degree` that equals `f`
/// at the `degree + 1` Chebyshev nodes of `[a, b]`.
pub(crate) fn fit(
    f: impl Fn(f64) -> f64,
    a: f64,
    b: f64,
    degree: usize,
) -> Result<Vec<f64>, ApproxError> {
    let n = degree + 1;
    let angle = |k: usize| PI * (k as f64 + 0.5) / n as f64;

    // Collecting an iterator of `Result`s into `Result<Vec<_>, _>` stops at
    // the first error, and `?` passes that error to the caller.
    let ys = (0..n)
        .map(|k| sample(&f, from_unit(angle(k).cos(), a, b)))
        .collect::<Result<Vec<f64>, _>>()?;

    let coeffs = (0..n)
        .map(|j| {
            let s: f64 = ys
                .iter()
                .enumerate()
                .map(|(k, y)| y * (j as f64 * angle(k)).cos())
                .sum();
            if j == 0 { s / n as f64 } else { 2.0 * s / n as f64 }
        })
        .collect();

    Ok(coeffs)
}

/// Evaluate the Chebyshev series `coeffs` at `x` using Clenshaw's method.
///
/// `coeffs` must not be empty.
pub(crate) fn eval(coeffs: &[f64], a: f64, b: f64, x: f64) -> f64 {
    let t = to_unit(x, a, b);
    let (mut b1, mut b2) = (0.0, 0.0);
    for c in coeffs.iter().skip(1).rev() {
        let b0 = c + 2.0 * t * b1 - b2;
        b2 = b1;
        b1 = b0;
    }
    coeffs[0] + t * b1 - b2
}

/// Largest `|f(x) - eval(x)|` over [`ERROR_SAMPLES`] evenly spaced points,
/// ends included.
pub(crate) fn max_error(
    f: impl Fn(f64) -> f64,
    coeffs: &[f64],
    a: f64,
    b: f64,
) -> Result<f64, ApproxError> {
    worst_error(a, b, |x| Ok((sample(&f, x)? - eval(coeffs, a, b, x)).abs()))
}

/// Largest `error_at(x)` over [`ERROR_SAMPLES`] evenly spaced points of
/// `[a, b]`, ends included. Stops at the first error.
pub(crate) fn worst_error(
    a: f64,
    b: f64,
    error_at: impl Fn(f64) -> Result<f64, ApproxError>,
) -> Result<f64, ApproxError> {
    let last = (ERROR_SAMPLES - 1) as f64;
    let mut worst = 0.0_f64;
    for i in 0..ERROR_SAMPLES {
        let error = error_at(a + (b - a) * (i as f64 / last))?;
        // `f64::max` quietly ignores NaN, so a NaN error has to be turned
        // into the worst value on purpose.
        worst = if error.is_nan() { f64::INFINITY } else { worst.max(error) };
    }
    Ok(worst)
}

/// Rewrite the Chebyshev series `Σ c_k T_k(t)` as `Σ p_k t^k`.
///
/// Each `T_k` is built in powers of t with the recurrence
/// `T_(k+1) = 2t·T_k − T_(k−1)`, and `c_k` times it is added to the result.
/// The coefficients of `T_k` grow like `2^k` with alternating signs, so the
/// sum cancels more and more digits as the degree goes up.
pub(crate) fn to_power_basis(coeffs: &[f64]) -> Vec<f64> {
    let n = coeffs.len();
    let mut power = vec![0.0; n];
    let mut t_prev = vec![0.0; n]; // T_(k-1), all zero before T_0
    let mut t_k = vec![0.0; n];
    t_k[0] = 1.0; // T_0 = 1

    for (k, &c) in coeffs.iter().enumerate() {
        for (p, &t) in power.iter_mut().zip(&t_k) {
            *p += c * t;
        }
        if k + 1 == n {
            break;
        }
        // T_1 = t·T_0 is the one step without the factor 2.
        let factor = if k == 0 { 1.0 } else { 2.0 };
        let mut t_next = vec![0.0; n];
        for i in 0..n {
            let shifted = if i > 0 { factor * t_k[i - 1] } else { 0.0 };
            t_next[i] = shifted - t_prev[i];
        }
        t_prev = std::mem::replace(&mut t_k, t_next);
    }
    power
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unit_mapping_round_trips() {
        let (a, b) = (2.0, 7.0);
        assert_eq!(to_unit(a, a, b), -1.0);
        assert_eq!(to_unit(b, a, b), 1.0);
        assert_eq!(from_unit(to_unit(3.5, a, b), a, b), 3.5);
    }

    #[test]
    fn degree_0_is_the_value_at_the_midpoint() {
        let coeffs = fit(|x| x * x, 0.0, 4.0, 0).unwrap();
        assert_eq!(coeffs, vec![4.0]);
    }

    #[test]
    fn a_cubic_is_reproduced_exactly() {
        let cubic = |x: f64| x * x * x - 2.0 * x + 1.0;
        let coeffs = fit(cubic, -3.0, 5.0, 3).unwrap();
        assert!(max_error(cubic, &coeffs, -3.0, 5.0).unwrap() < 1e-12);
    }

    #[test]
    fn chebyshev_polynomials_in_powers_of_t() {
        // T2 = 2t² − 1, T3 = 4t³ − 3t, T4 = 8t⁴ − 8t² + 1
        assert_eq!(to_power_basis(&[0.0, 0.0, 1.0]), vec![-1.0, 0.0, 2.0]);
        assert_eq!(to_power_basis(&[0.0, 0.0, 0.0, 1.0]), vec![0.0, -3.0, 0.0, 4.0]);
        assert_eq!(to_power_basis(&[0.0, 0.0, 0.0, 0.0, 1.0]), vec![1.0, 0.0, -8.0, 0.0, 8.0]);
        assert_eq!(to_power_basis(&[3.0, 2.0]), vec![3.0, 2.0]);
        assert_eq!(to_power_basis(&[5.0]), vec![5.0]);
    }

    #[test]
    fn nan_values_are_reported() {
        let err = fit(|_| f64::NAN, 0.0, 1.0, 2).unwrap_err();
        assert!(matches!(err, ApproxError::NonFiniteValue { .. }));
    }
}
