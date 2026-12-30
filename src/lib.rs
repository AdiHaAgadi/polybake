//! Turn a slow formula, a range and a maximum error into a small, fast polynomial.
//!
//! Give Polybake a function `f`, a range `[a, b]` and a tolerance. It finds
//! the lowest-degree polynomial that stays within the tolerance of `f`
//! everywhere in the range, checked at 1001 evenly spaced points.
//!
//! ```
//! use polybake::Approximation;
//!
//! let approx = Approximation::new(f64::exp, -1.0, 1.0, 1e-3)?;
//!
//! assert_eq!(approx.degree(), 4);
//! assert!((approx.eval(0.5) - 0.5_f64.exp()).abs() <= 1e-3);
//! # Ok::<(), polybake::ApproxError>(())
//! ```
//!
//! # How it works
//!
//! The function is sampled at the Chebyshev nodes of the range. Those samples
//! are turned into the coefficients of a sum of Chebyshev polynomials, and the
//! degree goes up until the measured error is small enough. See
//! [`Approximation`] for the details and limits.
//!
//! # Fast evaluation
//!
//! [`Approximation::to_polynomial`] rewrites the result in plain powers,
//! which [`Polynomial`] evaluates with Horner's method. From there,
//! [`Polynomial::to_f32`] rounds it to `f32`, and [`Polynomial::to_fixed`]
//! gives it a size known at compile time. Each step can lose accuracy, so
//! measure the polynomial you'll really use with [`Polynomial::max_error`].
//!
//! ```
//! use polybake::Approximation;
//!
//! let poly = Approximation::new(f64::exp, -1.0, 1.0, 1e-6)?.to_polynomial().to_f32();
//! let fixed = poly.to_fixed::<8>().unwrap();
//!
//! assert!(poly.max_error(f64::exp)? < 2e-6);
//! assert_eq!(fixed.eval(0.25_f32), poly.eval(0.25_f32));
//! # Ok::<(), polybake::ApproxError>(())
//! ```

#![warn(missing_docs)]

mod approximation;
mod chebyshev;
mod error;
mod float;
mod polynomial;

pub use approximation::{Approximation, MAX_DEGREE};
pub use error::ApproxError;
pub use float::Float;
pub use polynomial::{FixedPolynomial, Polynomial};