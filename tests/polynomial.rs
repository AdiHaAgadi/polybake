//! Tests for the power-basis Polynomial, FixedPolynomial and f32 rounding.

use polybake::Approximation;

fn runge(x: f64) -> f64 {
    1.0 / (1.0 + 25.0 * x * x)
}

#[test]
fn x_squared_in_powers_of_t() {
    // On [2, 4], t = x - 3, and x² = (t + 3)² = 9 + 6t + t².
    let poly = Approximation::with_degree(|x| x * x, 2.0, 4.0, 2).unwrap().to_polynomial();
    assert_eq!((poly.center(), poly.scale()), (3.0, 1.0));
    for (got, want) in poly.coeffs().iter().zip([9.0, 6.0, 1.0]) {
        assert!((got - want).abs() < 1e-12, "{:?}", poly.coeffs());
    }
}

#[test]
fn matches_the_chebyshev_form() {
    let approx = Approximation::new(f64::exp, -1.0, 1.0, 1e-9).unwrap();
    let poly = approx.to_polynomial();
    assert_eq!(poly.degree(), approx.degree());
    assert_eq!(poly.range(), approx.range());
    for i in 0..=100 {
        let x = -1.0 + i as f64 / 50.0;
        assert!((poly.eval(x) - approx.eval(x)).abs() < 1e-14);
    }
    assert!(poly.max_error(f64::exp).unwrap() <= 1e-9);
}

#[test]
fn a_far_off_center_range_stays_accurate() {
    // In powers of plain x, this would cancel away most of the digits.
    let poly = Approximation::new(f64::ln, 100.0, 101.0, 1e-12).unwrap().to_polynomial();
    assert!(poly.max_error(f64::ln).unwrap() < 1e-12);
}

#[test]
fn converting_loses_accuracy_at_high_degree() {
    let approx = Approximation::with_degree(runge, -1.0, 1.0, 50).unwrap();
    let converted = approx.to_polynomial().max_error(runge).unwrap();
    assert!(approx.max_error() < 1e-4);
    assert!(converted > 1e-3, "converted error {converted:e}");
}

#[test]
fn f32_is_limited_by_its_precision() {
    // Degree 15 is accurate to about 4e-15 in f64, but f32 has only
    // about 7 significant digits, and exp(1) ≈ 2.7.
    let poly = Approximation::with_degree(f64::exp, -1.0, 1.0, 15).unwrap().to_polynomial();
    let error64 = poly.max_error(f64::exp).unwrap();
    let error32 = poly.to_f32().max_error(f64::exp).unwrap();
    assert!(error64 < 1e-14);
    assert!(error32 > 1e-7 && error32 < 1e-6, "f32 error {error32:e}");
}

#[test]
fn f32_breaks_down_when_coefficients_are_large() {
    // At degree 30 the Runge coefficients reach about 1e8, and rounding them
    // to f32 leaves errors far bigger than the function itself.
    let poly = Approximation::with_degree(runge, -1.0, 1.0, 30).unwrap().to_polynomial();
    assert!(poly.max_error(runge).unwrap() < 1e-2);
    assert!(poly.to_f32().max_error(runge).unwrap() > 1.0);
}

#[test]
fn fixed_gives_exactly_the_same_results() {
    let poly = Approximation::new(f64::sin, -3.0, 3.0, 1e-6).unwrap().to_polynomial();
    assert_eq!(poly.degree(), 11);
    let fixed = poly.to_fixed::<12>().unwrap();
    let padded = poly.to_fixed::<16>().unwrap();
    let poly32 = poly.to_f32();
    let fixed32 = poly32.to_fixed::<12>().unwrap();

    for i in 0..=600 {
        let x = -3.0 + i as f64 / 100.0;
        assert_eq!(fixed.eval(x), poly.eval(x));
        assert_eq!(padded.eval(x), poly.eval(x));
        assert_eq!(fixed32.eval(x as f32), poly32.eval(x as f32));
    }
}

#[test]
fn fixed_needs_room_for_every_coefficient() {
    let poly = Approximation::with_degree(f64::exp, -1.0, 1.0, 5).unwrap().to_polynomial();
    assert!(poly.to_fixed::<5>().is_none());
    assert!(poly.to_fixed::<0>().is_none());
    assert!(poly.to_fixed::<6>().is_some());
}

#[test]
fn eval_slice_matches_eval() {
    let poly = Approximation::new(f64::exp, -1.0, 1.0, 1e-6).unwrap().to_polynomial().to_f32();
    let xs: Vec<f32> = (0..64).map(|i| -1.0 + i as f32 / 32.0).collect();
    let mut out = vec![0.0; xs.len()];
    poly.eval_slice(&xs, &mut out);
    for (&x, &y) in xs.iter().zip(&out) {
        assert_eq!(y, poly.eval(x));
    }
}

#[test]
#[should_panic(expected = "same length")]
fn eval_slice_rejects_mismatched_lengths() {
    let poly = Approximation::new(f64::exp, -1.0, 1.0, 1e-3).unwrap().to_polynomial();
    poly.eval_slice(&[0.0, 0.5], &mut [0.0]);
}
