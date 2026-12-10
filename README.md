# goldilocks

[![ci](https://github.com/eliasbasalt/goldilocks/actions/workflows/ci.yml/badge.svg)](https://github.com/eliasbasalt/goldilocks/actions/workflows/ci.yml)
![rust 1.85+](https://img.shields.io/badge/rust-1.85%2B-orange)
![no dependencies](https://img.shields.io/badge/dependencies-0-brightgreen)
![license MIT](https://img.shields.io/badge/license-MIT-blue)

Arithmetic over the Goldilocks prime field, p = 2^64 - 2^32 + 1, with the NTT machinery a STARK prover needs: forward and inverse transforms, coset transforms for low-degree extension, and batch inversion. No dependencies and no `unsafe`.

Goldilocks is the field behind Plonky2, Plonky3 and several other provers. Two properties make it fast. Since 2^64 is 2^32 - 1 mod p, a 128-bit product reduces with a couple of subtractions instead of a division. And p - 1 has a factor of 2^32, so there are NTTs of every power-of-two size up to 2^32.

```rust
use goldilocks::{Fp, ntt, intt};

let a = Fp::new(5);
assert_eq!(a * a.inverse().unwrap(), Fp::ONE);

// (1 + 2x + 3x^2)(4 + 5x) by pointwise multiplication in evaluation form
let mut p = [1, 2, 3, 0, 0, 0, 0, 0].map(Fp::new);
let mut q = [4, 5, 0, 0, 0, 0, 0, 0].map(Fp::new);
ntt(&mut p);
ntt(&mut q);
let mut r: Vec<Fp> = p.iter().zip(&q).map(|(x, y)| *x * *y).collect();
intt(&mut r);
assert_eq!(r, [4, 13, 22, 15, 0, 0, 0, 0].map(Fp::new));
```

This example is compiled and run as part of `cargo test`.

## Install

Nothing is on crates.io yet. Depend on the repository:

```toml
[dependencies]
goldilocks = { git = "https://github.com/eliasbasalt/goldilocks" }
```

Requires Rust 1.85 or later.

## Example: low-degree extension

[`examples/lde.rs`](examples/lde.rs) runs the step every STARK prover applies to each trace column before committing to it. It takes a Fibonacci trace of 2^16 rows, interpolates it with `intt`, and evaluates the polynomial on a coset eight times larger with `coset_ntt`. The coset keeps the extended domain disjoint from the trace domain, which the later quotient step depends on. It then checks extended points against direct evaluation of the polynomial.

```text
$ cargo run --release --example lde
trace rows       65536
extended points  524288
interpolate + extend  31.30ms
spot checks      4/4 match direct evaluation
points shared with the trace domain  0
```

CI runs this example on every push.

## API

All of it lives on one type, `Fp`, a `Copy` wrapper around a `u64` that is always below p.

| Item | What it does |
| --- | --- |
| `Fp::new(x)`, `From<u64>` | Reduce a `u64` into the field. |
| `From<u128>` | Reduce a 128-bit value, so a sum of many `u64` products can be reduced once at the end. |
| `From<i64>` | Negative values map to their additive inverse: `Fp::from(-1i64) == -Fp::ONE`. |
| `value()` | The canonical `u64`. |
| `+ - * /`, unary `-`, `+= -= *= /=` | Field operations. Division panics on zero, the same as integer division. |
| `Sum`, `Product` | Over owned and borrowed iterators: `a.iter().zip(&b).map(\|(x, y)\| *x * *y).sum::<Fp>()`. |
| `square()`, `pow(e)` | Squaring and square-and-multiply exponentiation. |
| `inverse()` | `None` for zero. Use it instead of `/` when zero is an expected input. |
| `Fp::batch_inverse(&xs)` | Inverts a slice with one inversion and 3(n - 1) multiplications. `None` if any element is zero. |
| `sqrt()` | A square root by Tonelli-Shanks, or `None` for a non-square. |
| `Fp::root_of_unity(k)` | A primitive 2^k-th root of unity, for k up to 32. |
| `ntt(&mut a)`, `intt(&mut a)` | In-place transforms, natural order in and out. Length must be a power of two. |
| `coset_ntt(&mut a, s)`, `coset_intt(&mut a, s)` | The same over the coset `s·⟨w⟩`. The generator, 7, is the usual shift. |
| `P`, `TWO_ADICITY` | The modulus and 32. |

## How the reduction works

A product of two field elements is a 128-bit number `hi · 2^64 + lo`. Split `hi` into its top and bottom 32 bits. Because 2^64 ≡ 2^32 - 1 and 2^96 ≡ -1 (mod p), the product is

```text
lo - hi_hi + hi_lo · (2^32 - 1)   (mod p)
```

That's one subtraction, one 32-by-32-bit multiply and one addition, each followed by a single carry or borrow fix. A final conditional subtraction keeps the result canonical, which is why `==` and `Hash` can compare the raw `u64`.

The NTT is iterative radix-2 Cooley-Tukey: a bit-reversal permutation, then log2(n) butterfly passes. The twiddle factors are computed once per transform and read at a stride by each pass. `intt` runs the same transform with the inverse root and scales by 1/n.

## Test vectors

[`test-vectors.json`](test-vectors.json) holds known answers for checking another implementation: p, the primitive 2^k-th root of unity for every k from 0 to 32, sample products and inverses including the edge values p - 1 and p - 2, and an 8-point NTT.

A unit test regenerates the file and fails if it drifts. [`scripts/check_vectors.py`](scripts/check_vectors.py) recomputes every value with Python's arbitrary-precision integers, including a naive DFT for the NTT, and CI runs it. That check shares nothing with the Rust code.

## Performance

Release build, one thread, on a 6-core Zen 2 desktop CPU. Reproduce with `cargo run --release --example bench`.

| Operation | Time |
| --- | ---: |
| multiply | 3 to 4 ns |
| `inverse` | 290 ns |
| `batch_inverse`, per element | 9 ns |
| `sqrt` | 1.8 µs |
| `ntt`, 2^12 points | 0.11 ms |
| `ntt`, 2^16 points | 2.4 ms |
| `ntt`, 2^20 points | 64 ms |

Batch inversion is about 30 times cheaper per element than inverting one at a time, which is why provers use it for every column of denominators.

## Limits

- **Not constant-time.** Addition, subtraction and reduction branch on carries, and `pow` branches on the exponent. Don't use it where an attacker can time operations on secret values.
- Scalar code only: no SIMD, no Montgomery form, no threads.
- Power-of-two NTT sizes only. There is no mixed-radix transform and no extension field.

## Changelog and license

See [CHANGELOG.md](CHANGELOG.md). MIT licensed.
