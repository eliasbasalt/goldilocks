# Security

## Reporting a problem

Please report a wrong result from any field operation or transform, or a way to make one panic outside its documented conditions, through GitHub's private vulnerability reporting: the **Report a vulnerability** button on the [Security tab](https://github.com/eliasbasalt/goldilocks/security). That keeps the details private until a fix is out. Ordinary bugs can go in the issue tracker.

## What the crate claims

- **Correct arithmetic.** Every `Fp` is kept below p, and `+`, `-`, `*`, negation and the 128-bit reduction match a plain `u128` reference on hundreds of random and edge-case inputs.
- **Correct transforms.** `ntt` matches a naive DFT and `intt` undoes it, for every tested power-of-two size.
- **Documented panics only.** `root_of_unity` panics above 2^32, the transforms panic on a length that isn't a power of two, and `/` panics on division by zero. Use `inverse` when zero is a value you expect.

## What it doesn't claim

- **Constant time.** Addition, subtraction and reduction branch on carries, and `pow` branches on the exponent's bits. Don't run it on secret values where an attacker can measure timing.
- **Canonical decoding from `Fp::new`.** `new` reduces any `u64`, so `x` and `x + p` give the same element. Check that input is below `P` before converting it if two encodings of one value would be a problem.
- **Side-channel or fault resistance** of any kind. It's plain scalar Rust.
