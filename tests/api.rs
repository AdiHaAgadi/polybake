//! Tests that use only the public API, the way a user of the crate would.

use std::f64::consts::PI;

use polybake::{ApproxError, Approximation, MAX_DEGREE};

#[test]
fn exp_needs_degree_4() {
    let approx = Approximation::new(f64::exp, -1.0, 1.0, 1e-3).unwrap();
    assert_eq!(approx.degree(), 4);
    assert_eq!(approx.coeffs().len(), 5);
    assert!(approx.max_error() <= 1e-3);
}

#[test]
fn abs_is_too_hard() {
    match Approximation::new(f64::abs, -1.0, 1.0, 1e-3) {
        Err(ApproxError::ToleranceNotReached { best_degree, best_error, .. }) => {
            assert!(best_degree <= MAX_DEGREE);
            assert!(best_error > 1e-3);
        }
        other => panic!("expected ToleranceNotReached, got {other:?}"),
    }
}

#[test]
fn works_on_a_shifted_range() {
    let approx = Approximation::new(f64::sin, 0.0, 10.0, 1e-6).unwrap();
    assert_eq!(approx.range(), (0.0, 10.0));
    for i in 0..=100 {
        let x = i as f64 / 10.0;
        assert!((approx.eval(x) - x.sin()).abs() <= 1e-6, "too far off at x = {x}");
    }
}

#[test]
fn with_degree_uses_the_given_degree() {
    let approx = Approximation::with_degree(f64::exp, -1.0, 1.0, 2).unwrap();
    assert_eq!(approx.degree(), 2);
    assert!(approx.max_error() > 1e-3);
}

#[test]
fn bad_ranges_are_rejected() {
    let ranges = [
        (1.0, -1.0),
        (1.0, 1.0),
        (f64::NAN, 1.0),
        (0.0, f64::NAN),
        (0.0, f64::INFINITY),
        (f64::NEG_INFINITY, 0.0),
        (-f64::MAX, f64::MAX),
    ];
    for (a, b) in ranges {
        assert!(
            matches!(
                Approximation::new(f64::exp, a, b, 1e-3),
                Err(ApproxError::InvalidRange { .. })
            ),
            "range [{a}, {b}] was accepted"
        );
        assert!(matches!(
            Approximation::with_degree(f64::exp, a, b, 3),
            Err(ApproxError::InvalidRange { .. })
        ));
    }
}

#[test]
fn bad_tolerances_are_rejected() {
    for tolerance in [f64::NAN, 0.0, -1e-3] {
        assert!(
            matches!(
                Approximation::new(f64::exp, -1.0, 1.0, tolerance),
                Err(ApproxError::InvalidTolerance { .. })
            ),
            "tolerance {tolerance} was accepted"
        );
    }
}

#[test]
fn nan_from_the_function_is_reported() {
    // sqrt is NaN for negative x.
    let err = Approximation::new(f64::sqrt, -1.0, 1.0, 1e-3).unwrap_err();
    match err {
        ApproxError::NonFiniteValue { x, value } => {
            assert!(x < 0.0);
            assert!(value.is_nan());
        }
        other => panic!("expected NonFiniteValue, got {other:?}"),
    }
}

#[test]
fn infinity_from_the_function_is_reported() {
    // 1/x is infinite at 0, which only the error check samples.
    let err = Approximation::new(|x| 1.0 / x, -1.0, 1.0, 1e-3).unwrap_err();
    assert!(matches!(err, ApproxError::NonFiniteValue { x: 0.0, .. }));
}

#[test]
fn errors_have_readable_messages() {
    let err = Approximation::new(f64::exp, 1.0, -1.0, 1e-3).unwrap_err();
    assert_eq!(
        err.to_string(),
        "invalid range [1, -1]: both ends must be finite and the start must be below the end"
    );

    // ApproxError implements std::error::Error, so it can be boxed.
    let boxed: Box<dyn std::error::Error> = Box::new(err);
    assert!(boxed.to_string().starts_with("invalid range"));
}

#[test]
fn approximations_display_a_summary() {
    let approx = Approximation::new(f64::exp, -1.0, 1.0, 1e-3).unwrap();
    assert_eq!(approx.to_string(), "degree 4 approximation on [-1, 1], max error 6.40e-4");
}