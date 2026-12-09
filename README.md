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

MIT licensed.
