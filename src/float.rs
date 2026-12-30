//! The [`Float`] trait: what `f32` and `f64` have in common.

use std::fmt::Debug;
use std::ops::{Add, Mul, Sub};

mod private {
    /// Only this crate can implement this trait, so only this crate can
    /// implement [`Float`](super::Float).
    pub trait Sealed {}
    impl Sealed for f32 {}
    impl Sealed for f64 {}
}

/// A floating-point type a [`Polynomial`](crate::Polynomial) can use:
/// `f32` or `f64`.
///
/// The trait is sealed, so it can't be implemented outside this crate. That
/// keeps it free to gain methods later without breaking anyone.
pub trait Float:
    private::Sealed
    + Copy
    + Debug
    + PartialEq
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
{
    /// Zero.
    const ZERO: Self;

    /// Convert from `f64`, rounding to the nearest value.
    fn from_f64(x: f64) -> Self;

    /// Convert to `f64`. This is exact for both `f32` and `f64`.
    fn to_f64(self) -> f64;
}

impl Float for f32 {
    const ZERO: Self = 0.0;

    fn from_f64(x: f64) -> Self {
        x as f32
    }

    fn to_f64(self) -> f64 {
        f64::from(self)
    }
}

impl Float for f64 {
    const ZERO: Self = 0.0;

    fn from_f64(x: f64) -> Self {
        x
    }

    fn to_f64(self) -> f64 {
        self
    }
}
