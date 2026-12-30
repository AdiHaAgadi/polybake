//! Compare the speed of std, the Chebyshev form and the polynomial forms.
//!
//! Run with `cargo bench`. Criterion saves an HTML report in
//! `target/criterion/report/index.html`. Run `cargo bench -- exp` to run
//! only the benchmarks whose name contains "exp".

use std::f64::consts::PI;
use std::hint::black_box;
use std::time::Duration;

use criterion::measurement::WallTime;
use criterion::{BenchmarkGroup, Criterion, Throughput, criterion_group, criterion_main};
use polybake::Approximation;

/// How many inputs the "many" benchmarks evaluate per iteration.
const INPUTS: usize = 1024;

/// Time evaluating `eval` on every element of `xs`, one call at a time.
///
/// This is how std's `exp` and `sin` are timed. For the polynomials it is
/// several times slower than `eval_slice`, which the compiler turns into SIMD
/// code (see `examples/asm.rs`); this loop apparently doesn't get that.
fn many<T: Copy + Default>(
    group: &mut BenchmarkGroup<'_, WallTime>,
    name: &str,
    xs: &[T],
    eval: impl Fn(T) -> T,
) {
    let mut out = vec![T::default(); xs.len()];
    group.bench_function(name, |b| {
        b.iter(|| {
            for (y, &x) in out.iter_mut().zip(black_box(xs)) {
                *y = eval(x);
            }
            black_box(&mut out);
        })
    });
}

/// Time a function that fills `out` from `xs` in one call, like `eval_slice`.
///
/// The inputs don't depend on each other, so the compiler can use SIMD to
/// evaluate 4 at once (8 with AVX, from `-C target-cpu=native`).
fn slice<T: Copy + Default>(
    group: &mut BenchmarkGroup<'_, WallTime>,
    name: &str,
    xs: &[T],
    eval_slice: impl Fn(&[T], &mut [T]),
) {
    let mut out = vec![T::default(); xs.len()];
    group.bench_function(name, |b| {
        b.iter(|| {
            eval_slice(black_box(xs), &mut out);
            black_box(&mut out);
        })
    });
}

/// Time one evaluation. `black_box` hides the input from the compiler so it
/// can't work the answer out at compile time.
fn one<T: Copy>(group: &mut BenchmarkGroup<'_, WallTime>, name: &str, x: T, eval: impl Fn(T) -> T) {
    group.bench_function(name, |b| b.iter(|| eval(black_box(x))));
}

/// `INPUTS` evenly spaced points inside `[a, b]`.
fn inputs(a: f64, b: f64) -> Vec<f64> {
    (0..INPUTS).map(|i| a + (b - a) * (i as f64 + 0.5) / INPUTS as f64).collect()
}

/// Generates one benchmark function for a formula. A macro, because the
/// array size `N` has to be a constant written in the code.
macro_rules! bench_formula {
    ($fn_name:ident, $label:literal, $f64:expr, $f32:expr, $a:expr, $b:expr, $tol:expr, $n:literal) => {
        fn $fn_name(c: &mut Criterion) {
            let (a, b): (f64, f64) = ($a, $b);
            let approx = Approximation::new($f64, a, b, $tol).unwrap();
            let poly = approx.to_polynomial();
            let fixed = poly.to_fixed::<$n>().expect("N must be degree + 1");
            let poly32 = poly.to_f32();
            let fixed32 = poly32.to_fixed::<$n>().unwrap();

            println!(
                "{}: degree {}, error f64 {:.1e}, f32 {:.1e}",
                $label,
                poly.degree(),
                poly.max_error($f64).unwrap(),
                poly32.max_error($f64).unwrap(),
            );

            let xs = inputs(a, b);
            let xs32: Vec<f32> = xs.iter().map(|&x| x as f32).collect();
            let x = (a + b) / 2.0 + (b - a) / 7.0;

            let mut g = c.benchmark_group(concat!($label, ", ", stringify!($n), " coefficients, 1024 inputs"));
            g.throughput(Throughput::Elements(INPUTS as u64));
            many(&mut g, "f64 std", &xs, $f64);
            many(&mut g, "f64 chebyshev", &xs, |x| approx.eval(x));
            many(&mut g, "f64 horner", &xs, |x| poly.eval(x));
            many(&mut g, "f64 horner fixed", &xs, |x| fixed.eval(x));
            many(&mut g, "f32 std", &xs32, $f32);
            many(&mut g, "f32 horner", &xs32, |x| poly32.eval(x));
            many(&mut g, "f32 horner fixed", &xs32, |x| fixed32.eval(x));
            slice(&mut g, "f64 horner fixed eval_slice", &xs, |xs, out| fixed.eval_slice(xs, out));
            slice(&mut g, "f32 horner fixed eval_slice", &xs32, |xs, out| fixed32.eval_slice(xs, out));
            g.finish();

            let mut g = c.benchmark_group(concat!($label, ", ", stringify!($n), " coefficients, one input"));
            one(&mut g, "f64 std", x, $f64);
            one(&mut g, "f64 chebyshev", x, |x| approx.eval(x));
            one(&mut g, "f64 horner", x, |x| poly.eval(x));
            one(&mut g, "f64 horner fixed", x, |x| fixed.eval(x));
            one(&mut g, "f32 std", x as f32, $f32);
            one(&mut g, "f32 horner fixed", x as f32, |x| fixed32.eval(x));
            g.finish();
        }
    };
}

bench_formula!(bench_exp, "exp on [-1, 1]", f64::exp, f32::exp, -1.0, 1.0, 1e-6, 8);
bench_formula!(bench_sin, "sin on [-pi, pi]", f64::sin, f32::sin, -PI, PI, 1e-6, 12);

fn config() -> Criterion {
    Criterion::default()
        .warm_up_time(Duration::from_secs(1))
        .measurement_time(Duration::from_secs(2))
}

criterion_group! {
    name = benches;
    config = config();
    targets = bench_exp, bench_sin
}
criterion_main!(benches);
