//! The error type for everything that can go wrong while approximating.

use std::fmt;

use crate::MAX_DEGREE;

/// Why an [`Approximation`](crate::Approximation) could not be made.
///
/// The enum is `#[non_exhaustive]`, so later versions can add variants
/// without breaking code that matches on it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ApproxError {
    /// The range was unusable: an end was NaN or infinite, `a >= b`, or
    /// `b - a` overflowed.
    InvalidRange {
        /// Start of the range that was given.
        a: f64,
        /// End of the range that was given.
        b: f64,
    },

    /// The tolerance was NaN, zero or negative.
    InvalidTolerance {
        /// The tolerance that was given.
        tolerance: f64,
    },

    /// The function returned NaN or an infinity inside the range.
    NonFiniteValue {
        /// Where the function was called.
        x: f64,
        /// What it returned.
        value: f64,
    },

    /// No degree up to [`MAX_DEGREE`] was accurate enough.
    ToleranceNotReached {
        /// The tolerance that was asked for.
        tolerance: f64,
        /// The degree that came closest.
        best_degree: usize,
        /// The measured error of that degree.
        best_error: f64,
    },
}

impl fmt::Display for ApproxError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidRange { a, b } => write!(
                f,
                "invalid range [{a}, {b}]: both ends must be finite and the start must be below the end"
            ),
            Self::InvalidTolerance { tolerance } => {
                write!(f, "invalid tolerance {tolerance}: it must be greater than 0")
            }
            Self::NonFiniteValue { x, value } => {
                write!(f, "the function returned {value} at x = {x}")
            }
            Self::ToleranceNotReached { tolerance, best_degree, best_error } => write!(
                f,
                "no polynomial up to degree {MAX_DEGREE} reached the tolerance {tolerance:e}; \
                 the best was degree {best_degree} with error {best_error:e}"
            ),
        }
    }
}

/// Lets `?` turn an `ApproxError` into a `Box<dyn std::error::Error>`, and
/// lets crates such as `anyhow` wrap it.
impl std::error::Error for ApproxError {}
