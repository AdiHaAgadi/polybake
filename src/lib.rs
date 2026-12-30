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

#![warn(missing_docs)]

mod approximation;
mod chebyshev;
mod error;

pub use approximation::{Approximation, MAX_DEGREE};
pub use error::ApproxError;