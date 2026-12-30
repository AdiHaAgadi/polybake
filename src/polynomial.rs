//! Polynomials in powers of a scaled variable, evaluated with Horner's method.

use crate::{ApproxError, Float, chebyshev};

/// A polynomial in powers of `t = (x - center) * scale`, evaluated with
/// Horner's method.
///
/// This is the fast form of an [`Approximation`](crate::Approximation).
/// Make one with [`Approximation::to_polynomial`](crate::Approximation::to_polynomial),
/// then optionally round it to `f32` with [`to_f32`](Polynomial::to_f32) or
/// give it a fixed size with [`to_fixed`](Polynomial::to_fixed).
///
/// # Why powers of t and not powers of x
///
/// `center` and `scale` map the range `[a, b]` onto `[-1, 1]`. Writing the
/// polynomial in powers of plain `x` would be badly conditioned for a range
/// such as `[100, 101]`: the coefficients would be huge, with alternating
/// signs, and adding them up would cancel away most of the digits. Powers of
/// `t` keep the coefficients a reasonable size for any range, for the cost of
/// one subtraction and one multiplication.
///
/// # Accuracy
///
/// Converting from Chebyshev coefficients loses some accuracy, more at high
/// degrees, and rounding to `f32` loses more. Check the polynomial you will
/// actually use with [`max_error`](Polynomial::max_error).
///
/// # Example
///
/// ```
/// use polybake::Approximation;
///
/// let poly = Approximation::new(f64::exp, -1.0, 1.0, 1e-6)?.to_polynomial();
/// assert!(poly.max_error(f64::exp)? <= 1e-6);
///
/// let fast = poly.to_f32();
/// println!("f32 error: {:e}", fast.max_error(f64::exp)?);
/// # Ok::<(), polybake::ApproxError>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Polynomial<T: Float = f64> {
    coeffs: Vec<T>,
    center: T,
    scale: T,
    a: f64,
    b: f64,
}

impl Polynomial<f64> {
    /// Rewrite a Chebyshev series on `[a, b]` in powers of `t`.
    pub(crate) fn from_chebyshev(coeffs: &[f64], a: f64, b: f64) -> Self {
        Self {
            coeffs: chebyshev::to_power_basis(coeffs),
            center: (a + b) / 2.0,
            scale: 2.0 / (b - a),
            a,
            b,
        }
    }

    /// Round every number to `f32`.
    ///
    /// `f32` has about 7 significant digits, against about 16 for `f64`, so
    /// the error can't get much below `1e-7` times the size of the result.
    pub fn to_f32(&self) -> Polynomial<f32> {
        Polynomial {
            coeffs: self.coeffs.iter().map(|&c| c as f32).collect(),
            center: self.center as f32,
            scale: self.scale as f32,
            a: self.a,
            b: self.b,
        }
    }
}

impl<T: Float> Polynomial<T> {
    /// Evaluate the polynomial at `x`.
    #[inline]
    pub fn eval(&self, x: T) -> T {
        horner(&self.coeffs, (x - self.center) * self.scale)
    }

    /// Evaluate the polynomial at every `x` in `xs`, writing to `out`.
    ///
    /// # Panics
    ///
    /// If `xs` and `out` have different lengths.
    pub fn eval_slice(&self, xs: &[T], out: &mut [T]) {
        eval_slice(|x| self.eval(x), xs, out);
    }

    /// The degree: one less than the number of coefficients.
    pub fn degree(&self) -> usize {
        self.coeffs.len() - 1
    }

    /// The coefficients of `t^0`, `t^1`, `t^2`, and so on.
    pub fn coeffs(&self) -> &[T] {
        &self.coeffs
    }

    /// The middle of the range, subtracted from `x`.
    pub fn center(&self) -> T {
        self.center
    }

    /// `2 / (b - a)`, multiplied into `x - center`.
    pub fn scale(&self) -> T {
        self.scale
    }

    /// The range `(a, b)` the polynomial was fitted on.
    pub fn range(&self) -> (f64, f64) {
        (self.a, self.b)
    }

    /// The largest error of this exact polynomial, in its own float type,
    /// at 1001 evenly spaced points in the range.
    ///
    /// Each point is first rounded to `T`, and `f` is called at the rounded
    /// point, because that's the input the polynomial really gets.
    ///
    /// # Errors
    ///
    /// [`ApproxError::NonFiniteValue`] if `f` returns NaN or an infinity.
    pub fn max_error(&self, f: impl Fn(f64) -> f64) -> Result<f64, ApproxError> {
        chebyshev::worst_error(self.a, self.b, |x| {
            let x = T::from_f64(x);
            let exact = chebyshev::sample(&f, x.to_f64())?;
            Ok((exact - self.eval(x).to_f64()).abs())
        })
    }

    /// Copy the coefficients into an array of exactly `N` numbers.
    ///
    /// When `N` is known at compile time, the compiler can unroll Horner's
    /// loop completely. `N` must be at least `degree + 1`. Any extra
    /// coefficients are set to zero: the results stay the same, but the
    /// work goes up.
    ///
    /// Returns `None` if `N` is too small.
    ///
    /// ```
    /// use polybake::Approximation;
    ///
    /// let poly = Approximation::new(f64::exp, -1.0, 1.0, 1e-6)?.to_polynomial();
    /// assert_eq!(poly.degree(), 7);
    ///
    /// let fixed = poly.to_fixed::<8>().unwrap();
    /// assert_eq!(fixed.eval(0.5), poly.eval(0.5));
    /// assert!(poly.to_fixed::<7>().is_none());
    /// # Ok::<(), polybake::ApproxError>(())
    /// ```
    pub fn to_fixed<const N: usize>(&self) -> Option<FixedPolynomial<T, N>> {
        if N < self.coeffs.len() {
            return None;
        }
        let mut coeffs = [T::ZERO; N];
        coeffs[..self.coeffs.len()].copy_from_slice(&self.coeffs);
        Some(FixedPolynomial { coeffs, center: self.center, scale: self.scale })
    }
}

/// A [`Polynomial`] with exactly `N` coefficients, stored in an array.
///
/// Make one with [`Polynomial::to_fixed`]. It does the same arithmetic in
/// the same order as the `Polynomial` it came from, so it gives exactly the
/// same results and has the same [`max_error`](Polynomial::max_error).
/// Because `N` is part of the type, the compiler can unroll the loop and keep
/// everything in registers.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FixedPolynomial<T: Float, const N: usize> {
    coeffs: [T; N],
    center: T,
    scale: T,
}

impl<T: Float, const N: usize> FixedPolynomial<T, N> {
    /// Evaluate the polynomial at `x`.
    #[inline]
    pub fn eval(&self, x: T) -> T {
        horner(&self.coeffs, (x - self.center) * self.scale)
    }

    /// Evaluate the polynomial at every `x` in `xs`, writing to `out`.
    ///
    /// # Panics
    ///
    /// If `xs` and `out` have different lengths.
    pub fn eval_slice(&self, xs: &[T], out: &mut [T]) {
        eval_slice(|x| self.eval(x), xs, out);
    }

    /// The coefficients of `t^0` to `t^(N-1)`.
    pub fn coeffs(&self) -> &[T; N] {
        &self.coeffs
    }
}

/// Horner's method: `c0 + t*(c1 + t*(c2 + ... + t*cn))`, evaluated from the
/// inside out. `coeffs` must not be empty.
fn horner<T: Float>(coeffs: &[T], t: T) -> T {
    let (&last, rest) = coeffs.split_last().expect("a polynomial has at least one coefficient");
    rest.iter().rev().fold(last, |acc, &c| acc * t + c)
}

fn eval_slice<T: Float>(eval: impl Fn(T) -> T, xs: &[T], out: &mut [T]) {
    assert_eq!(xs.len(), out.len(), "xs and out must have the same length");
    for (y, &x) in out.iter_mut().zip(xs) {
        *y = eval(x);
    }
}
