//! The [`Approximation`] type.

use std::fmt;

use crate::{ApproxError, Polynomial, chebyshev};

/// The highest degree [`Approximation::new`] tries before it gives up.
pub const MAX_DEGREE: usize = 50;

/// A polynomial that approximates a function on a range `[a, b]`.
///
/// Make one with [`Approximation::new`], which picks the lowest degree that
/// meets a tolerance, or with [`Approximation::with_degree`], which uses the
/// degree you give it.
///
/// The polynomial is stored as Chebyshev coefficients and evaluated with
/// Clenshaw's method. The fields are private, so every `Approximation` has a
/// valid range and at least one coefficient.
///
/// # Limits
///
/// - [`max_error`](Self::max_error) is measured at 1001 evenly spaced
///   points. The true error between those points can be slightly larger.
/// - Outside `[a, b]`, [`eval`](Self::eval) still returns a value, but its
///   error grows quickly and is not bounded.
///
/// # Example
///
/// ```
/// use polybake::Approximation;
///
/// let sin = Approximation::new(f64::sin, 0.0, 10.0, 1e-6)?;
/// println!("{sin}");
///
/// for x in [0.0, 2.5, 7.0, 10.0] {
///     assert!((sin.eval(x) - x.sin()).abs() <= 1e-6);
/// }
/// # Ok::<(), polybake::ApproxError>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Approximation {
    coeffs: Vec<f64>,
    a: f64,
    b: f64,
    max_error: f64,
}

impl Approximation {
    /// Find the lowest-degree polynomial whose error on `[a, b]` is at most
    /// `tolerance`.
    ///
    /// Degrees 0 to [`MAX_DEGREE`] are tried in order.
    ///
    /// # Errors
    ///
    /// - [`ApproxError::InvalidRange`] if `a` or `b` is not finite, or `a >= b`.
    /// - [`ApproxError::InvalidTolerance`] if `tolerance` is NaN or not above 0.
    /// - [`ApproxError::NonFiniteValue`] if `f` returns NaN or an infinity.
    /// - [`ApproxError::ToleranceNotReached`] if no degree is accurate enough,
    ///   which happens with functions that have kinks or jumps, such as `abs`.
    ///
    /// ```
    /// use polybake::{ApproxError, Approximation};
    ///
    /// let err = Approximation::new(f64::abs, -1.0, 1.0, 1e-3).unwrap_err();
    /// assert!(matches!(err, ApproxError::ToleranceNotReached { .. }));
    /// ```
    pub fn new(
        f: impl Fn(f64) -> f64,
        a: f64,
        b: f64,
        tolerance: f64,
    ) -> Result<Self, ApproxError> {
        check_range(a, b)?;
        // NaN needs its own check: every comparison with NaN is false, so
        // `tolerance <= 0.0` alone would let it through.
        if tolerance.is_nan() || tolerance <= 0.0 {
            return Err(ApproxError::InvalidTolerance { tolerance });
        }

        let mut best = (0, f64::INFINITY);
        for degree in 0..=MAX_DEGREE {
            let approx = Self::fit(&f, a, b, degree)?;
            if approx.max_error <= tolerance {
                return Ok(approx);
            }
            if approx.max_error < best.1 {
                best = (degree, approx.max_error);
            }
        }

        Err(ApproxError::ToleranceNotReached {
            tolerance,
            best_degree: best.0,
            best_error: best.1,
        })
    }

    /// Fit a polynomial of exactly `degree` to `f` on `[a, b]`, however
    /// accurate it turns out to be.
    ///
    /// # Errors
    ///
    /// - [`ApproxError::InvalidRange`] if `a` or `b` is not finite, or `a >= b`.
    /// - [`ApproxError::NonFiniteValue`] if `f` returns NaN or an infinity.
    ///
    /// ```
    /// use polybake::Approximation;
    ///
    /// let cubic = Approximation::with_degree(|x| x * x * x, 0.0, 2.0, 3)?;
    /// assert!(cubic.max_error() < 1e-12);
    /// # Ok::<(), polybake::ApproxError>(())
    /// ```
    pub fn with_degree(
        f: impl Fn(f64) -> f64,
        a: f64,
        b: f64,
        degree: usize,
    ) -> Result<Self, ApproxError> {
        check_range(a, b)?;
        Self::fit(&f, a, b, degree)
    }

    /// Fit and measure, for a range that has already been checked.
    fn fit(f: impl Fn(f64) -> f64, a: f64, b: f64, degree: usize) -> Result<Self, ApproxError> {
        let coeffs = chebyshev::fit(&f, a, b, degree)?;
        let max_error = chebyshev::max_error(&f, &coeffs, a, b)?;
        Ok(Self { coeffs, a, b, max_error })
    }

    /// Evaluate the polynomial at `x`.
    ///
    /// Inside the range the result is within [`max_error`](Self::max_error)
    /// of `f(x)`. Outside it, the result can be far off.
    pub fn eval(&self, x: f64) -> f64 {
        chebyshev::eval(&self.coeffs, self.a, self.b, x)
    }

    /// The degree of the polynomial: one less than the number of coefficients.
    pub fn degree(&self) -> usize {
        self.coeffs.len() - 1
    }

    /// The Chebyshev coefficients, lowest degree first, for the range mapped
    /// onto `[-1, 1]`.
    pub fn coeffs(&self) -> &[f64] {
        &self.coeffs
    }

    /// The range `(a, b)` the polynomial was fitted on.
    pub fn range(&self) -> (f64, f64) {
        (self.a, self.b)
    }

    /// The largest error measured at 1001 evenly spaced points in the range.
    pub fn max_error(&self) -> f64 {
        self.max_error
    }

    /// Convert to a [`Polynomial`] in powers of `t = (x - center) * scale`,
    /// which is faster to evaluate.
    ///
    /// The conversion loses some accuracy, more at high degrees, so check
    /// the result with [`Polynomial::max_error`].
    pub fn to_polynomial(&self) -> Polynomial {
        Polynomial::from_chebyshev(&self.coeffs, self.a, self.b)
    }
}

impl fmt::Display for Approximation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "degree {} approximation on [{}, {}], max error {:.2e}",
            self.degree(),
            self.a,
            self.b,
            self.max_error
        )
    }
}

/// Accept only finite ranges with `a < b` whose width does not overflow.
fn check_range(a: f64, b: f64) -> Result<(), ApproxError> {
    // `a < b` is false when either end is NaN, so NaN is rejected here too.
    if a < b && a.is_finite() && b.is_finite() && (b - a).is_finite() {
        Ok(())
    } else {
        Err(ApproxError::InvalidRange { a, b })
    }
}
