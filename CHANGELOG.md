# Changelog

## Unreleased

### Added

- `Fp2`, the quadratic extension F_p[x] / (x^2 - 7). A STARK over Goldilocks draws its challenges from an extension field, since 64 bits alone isn't enough soundness.
- `Fp2::evaluate`, which evaluates a base-field polynomial at an extension point.

## 0.2.0

### Added

- `coset_ntt` and `coset_intt`, for low-degree extension.
- `Fp::batch_inverse`, using Montgomery's trick.
- `Fp::sqrt`, by Tonelli-Shanks.
- `Div` and `DivAssign` for `Fp`; division by zero panics.
- `Sum` and `Product` over owned and borrowed iterators.
- `From<u128>` and `From<i64>` for `Fp`.
- `examples/lde.rs`, a low-degree extension of a 2^16-row trace, and `examples/bench.rs`.
- The README example runs as a doctest.
- CI: build, test, clippy with warnings denied, and the LDE example.

### Changed

- The NTT computes its twiddle factors once per transform instead of once per block, which made a 2^20-point transform about 32% faster.

## 0.1.0

- Goldilocks field arithmetic with canonical representation, and an in-place radix-2 NTT and inverse.
