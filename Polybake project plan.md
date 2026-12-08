# Polybake project plan

Dec 8, 2026 · @Adi

Polybake turns a slow formula, a range and a maximum error into a small, fast polynomial function. It is also a way to learn Rust, in seven stages over about 3 months.

## How it differs from polyfit

The existing Rust crate [polyfit](https://docs.rs/polyfit/latest/polyfit/) solves a different problem: it fits curves to data.

|  | polyfit | Polybake |
| --- | --- | --- |
| Starts from | Data points, often noisy | A formula you already know |
| Goal | Find the trend and avoid overfitting | Stay within a maximum error |
| Output | A fitted curve with statistics and plots | A small, fast function as source code |

The polyfit documentation does not mention minimax fitting, generating source code or a command-line tool. It is bigger and more mature, but it does not cover this idea.

## Name

The working name is `polybake`: it "bakes" a formula into a polynomial ahead of time, and `polybake "exp(x)"` reads well as a command.

Alternatives:

- `fastenough`: funny, and it describes the trade-off
- `nearfn`: short, "a nearby function"
- `chebake`: Chebyshev + bake

All four were unused on crates.io on December 8, 2026. GitHub and trademarks have not been checked.

## Stages and what you learn

The first release comes after roughly 2 months. Times are rough guesses at about 5 hours a week.

| Stage | Time | Build | Rust you learn | Maths and other skills |
| --- | --- | --- | --- | --- |
| 1. Core | 1–2 weeks | `max_error` and `approximate` | Ownership, borrowing, closures, `Result`, tests | Chebyshev basics |
| 2. Clean API | 1 week | An `Approximation` struct, plus errors for bad ranges and `NaN` | Structs, `impl`, traits, modules, doc comments | API design |
| 3. Speed | 2 weeks | Convert to powers of x, evaluate fast, benchmark against `std` | Slices, const generics, Criterion, release builds | Horner's method, `f32` rounding, SIMD, reading the assembly |
| 4. Formula parser | 2 weeks | Turn `"exp(-x*x)"` into a tree and evaluate it | Enums, `match`, `Box`, recursion, lifetimes | Tokenizers and parsers |
| 5. CLI, release 0.1 | 1–2 weeks | Print a Rust function, then C | Workspaces, `clap`, strings, publishing | Code generation, writing a README |
| 6. Remez | 2–3 weeks | The smallest possible maximum error for each degree | Larger refactors, generics, numeric debugging | Minimax, solving linear systems |
| 7. Macro, release 0.2 | 2 weeks | `approx! { ... }` | Procedural macros, `syn`, `quote`, compiler errors | Compile-time design |

## Done when

- [x] Stage 1: both tests pass
- [ ] Stage 2: `cargo doc` shows a usable library
- [ ] Stage 3: you can say when it's faster, and by how much
- [ ] Stage 4: the parser handles nesting, precedence and bad input
- [ ] Stage 5: a stranger can install and use it
- [ ] Stage 6: Remez never does worse than stage 1
- [ ] Stage 7: a bad formula gives a clear compile error

Stage 3 is the checkpoint. If the benchmarks disappoint, you find out before building the CLI and macro, and you have still learned most of everyday Rust.

## Rules to keep throughout

- **Measure the error on the final code**, not on the ideal polynomial. Rounding to `f32` and converting to powers of x both add error, and the conversion gets unreliable at high degrees.
- **Publish at stage 5.** Stages 6 and 7 are improvements, and real users may ask for something else first.

## First step

Run `cargo new --lib polybake`, paste the step 1 starter code into `src/lib.rs`, and write `max_error`.

## Later ideas

- Proven error bounds
- Splitting a range into pieces
- C# or TypeScript output
- A web demo using WebAssembly
