# goldilocks

[![ci](https://github.com/eliasbasalt/goldilocks/actions/workflows/ci.yml/badge.svg)](https://github.com/eliasbasalt/goldilocks/actions/workflows/ci.yml)

Arithmetic over the Goldilocks field (p = 2^64 - 2^32 + 1) and a radix-2 NTT, with no dependencies.

Goldilocks is the field behind Plonky2 and a few other STARK provers. Its shape makes reduction cheap: 2^64 is 2^32 - 1 mod p, so a 128-bit product reduces with a couple of subtractions instead of a division. It also has a multiplicative subgroup of order 2^32, which is what makes NTTs up to that size possible.

I wrote this to understand where the time goes in a prover's FFT step. It's correct and tested against a u128 reference, but it isn't vectorised and makes no claim to be fast.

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

`Fp` implements `Sum` and `Product` over owned and borrowed iterators, so an inner product is `a.iter().zip(&b).map(|(x, y)| *x * *y).sum::<Fp>()`.

`/` and `/=` multiply by the inverse and panic on division by zero, the same as integer division. Use `inverse()` when zero is a value you expect and want to handle.

`Fp` also converts from `u128`, reduced mod p, which lets you add up many `u64` products and reduce once. It converts from `i64` too, where negative values become their additive inverse.

`Fp::sqrt` returns a square root or `None` for a non-square, using Tonelli-Shanks. The 2^32 factor in p - 1 means the main loop can run up to 32 rounds, so the worst case is around two thousand multiplications, roughly 20 inversions.

`coset_ntt(&mut a, shift)` evaluates on the coset `shift * <w>` instead of the subgroup itself, and `coset_intt` undoes it. That's the low-degree extension step in a STARK prover, where the evaluation domain has to avoid the trace domain. The generator, 7, is the usual shift.

`cargo test` runs everything.

## Install

Nothing is published yet, so depend on the repo:

```toml
[dependencies]
goldilocks = { git = "https://github.com/eliasbasalt/goldilocks" }
```

## API

`Fp` is a `Copy` wrapper around a `u64` that is always below p.

- `Fp::new(x)` reduces any `u64`, and `From<u64>` does the same. `value()` gives the canonical `u64` back.
- `+`, `-`, `*`, unary `-` and their `*Assign` forms. There is no `/`; multiply by `inverse()`.
- `square()`, `pow(exp)`, and `inverse()`, which returns `None` for zero.
- `Fp::root_of_unity(log_n)` is a primitive 2^log_n-th root of unity, built from the generator 7. It panics above `TWO_ADICITY` (32).
- `ntt(&mut a)` and `intt(&mut a)` transform in place, with input and output both in natural order. The length must be a power of two, up to 2^32. Anything else panics.
- `P` and `TWO_ADICITY` are exported as constants.

## How the reduction works

A product of two field elements is a 128-bit number `hi * 2^64 + lo`. Split `hi` into its top and bottom 32 bits. Since 2^64 is 2^32 - 1 mod p and 2^96 is -1 mod p, the product is `lo - hi_hi + hi_lo * (2^32 - 1)` mod p. That's one subtraction, one 32 by 32 bit multiply and one addition, each with a single carry or borrow fix. A final conditional subtraction keeps the result canonical, which is why `==` and `Hash` can compare the raw value.

The NTT is iterative radix-2 Cooley-Tukey: a bit-reversal permutation, then log2(n) butterfly passes. `intt` runs the same transform with the inverse root and scales by 1/n.

## Limits

- Not constant-time. Addition, subtraction and reduction branch on carries, so don't use it where timing leaks matter.
- Scalar code only: no SIMD, no Montgomery form, no threads.
- The NTT needs a power-of-two length. There is no mixed-radix or coset variant yet.

MIT licensed.
