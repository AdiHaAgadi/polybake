//! A small function to read the assembly of, to see whether a loop uses SIMD.
//!
//! Emit the assembly with:
//!
//! ```text
//! cargo rustc --release --example asm -- --emit asm -C llvm-args=-x86-asm-syntax=intel
//! ```
//!
//! Then search the `.s` file under `target/` for `eval_many_f32`. Packed
//! instructions such as `mulps` and `addps` work on 4 `f32`s at once (8 with
//! `vmulps ymm`); scalar ones such as `mulss` work on one.
//!
//! Add `-C target-cpu=native` to let the compiler use every instruction your
//! CPU has, such as AVX2 and FMA. The program then may not run on older CPUs.
 
use polybake::{Approximation, FixedPolynomial};

/// `#[inline(never)]` keeps this as its own function, so it is easy to find.
#[inline(never)]
pub fn eval_many_f32(poly: &FixedPolynomial<f32, 8>, xs: &[f32], out: &mut [f32]) {
    poly.eval_slice(xs, out);
}

fn main() {
    let poly = Approximation::new(f64::exp, -1.0, 1.0, 1e-6)
        .unwrap()
        .to_polynomial()
        .to_f32()
        .to_fixed::<8>()
        .unwrap();
    let xs: Vec<f32> = (0..1024).map(|i| -1.0 + i as f32 / 512.0).collect();
    let mut out = vec![0.0; xs.len()];
    eval_many_f32(&poly, &xs, &mut out);
    println!("exp(0.5) ≈ {}", out[768]);
}
