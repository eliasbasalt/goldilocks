//! Arithmetic over the Goldilocks prime field, p = 2^64 - 2^32 + 1, plus a radix-2 NTT.
//!
//! Elements are always kept in canonical form (< p), so `==` and `Hash` work on the raw value.

// Runs the README's code blocks as doctests, so the example there can't drift from the API.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;

use std::fmt;
use std::iter::{Product, Sum};
use std::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign};

mod ntt;
pub use ntt::{coset_intt, coset_ntt, intt, ntt};

pub const P: u64 = 0xffff_ffff_0000_0001;

/// 2^64 mod p, which is also 2^32 - 1.
const EPSILON: u64 = 0xffff_ffff;

/// 7 generates the multiplicative group, whose order p - 1 = 2^32 * 3 * 5 * 17 * 257 * 65537.
const GENERATOR: u64 = 7;

pub const TWO_ADICITY: u32 = 32;

#[derive(Clone, Copy, PartialEq, Eq, Hash, Default, PartialOrd, Ord)]
pub struct Fp(u64);

impl Fp {
    pub const ZERO: Fp = Fp(0);
    pub const ONE: Fp = Fp(1);

    pub const fn new(x: u64) -> Fp {
        Fp(if x >= P { x - P } else { x })
    }

    pub const fn value(self) -> u64 {
        self.0
    }

    pub fn is_zero(self) -> bool {
        self.0 == 0
    }

    pub fn square(self) -> Fp {
        self * self
    }

    pub fn pow(self, mut exp: u64) -> Fp {
        let mut base = self;
        let mut acc = Fp::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                acc *= base;
            }
            base = base.square();
            exp >>= 1;
        }
        acc
    }

    /// Fermat inversion. `None` for zero.
    pub fn inverse(self) -> Option<Fp> {
        if self.is_zero() {
            None
        } else {
            Some(self.pow(P - 2))
        }
    }

    /// Inverts every element with one field inversion and 3(n - 1) multiplications
    /// (Montgomery's trick). `None` if any element is zero.
    pub fn batch_inverse(xs: &[Fp]) -> Option<Vec<Fp>> {
        let mut prefix = Vec::with_capacity(xs.len());
        let mut acc = Fp::ONE;
        for &x in xs {
            prefix.push(acc);
            acc *= x;
        }
        let mut inv = acc.inverse()?;
        for (x, p) in xs.iter().zip(prefix.iter_mut()).rev() {
            *p *= inv;
            inv *= *x;
        }
        Some(prefix)
    }

    /// A square root, or `None` if `self` is not a square. Tonelli-Shanks over
    /// p - 1 = 2^32 * (2^32 - 1), using the generator 7 as the non-residue. Which of the two
    /// roots comes back is unspecified.
    pub fn sqrt(self) -> Option<Fp> {
        if self.is_zero() {
            return Some(Fp::ZERO);
        }
        if self.pow((P - 1) / 2) != Fp::ONE {
            return None;
        }
        let q = (P - 1) >> TWO_ADICITY;
        let mut m = TWO_ADICITY;
        let mut c = Fp(GENERATOR).pow(q);
        let mut t = self.pow(q);
        let mut r = self.pow(q.div_ceil(2));
        while t != Fp::ONE {
            let mut i = 0;
            let mut t2i = t;
            while t2i != Fp::ONE {
                t2i = t2i.square();
                i += 1;
            }
            let b = c.pow(1 << (m - i - 1));
            m = i;
            c = b.square();
            t *= c;
            r *= b;
        }
        Some(r)
    }

    /// A primitive 2^log_n-th root of unity.
    ///
    /// Panics if `log_n > TWO_ADICITY`.
    pub fn root_of_unity(log_n: u32) -> Fp {
        assert!(log_n <= TWO_ADICITY, "Goldilocks has no subgroup of order 2^{log_n}");
        Fp(GENERATOR).pow((P - 1) >> log_n)
    }
}

/// Reduce a 128-bit product mod p using 2^64 = 2^32 - 1 and 2^96 = -1 (mod p).
fn reduce128(x: u128) -> u64 {
    let lo = x as u64;
    let hi = (x >> 64) as u64;
    let hi_hi = hi >> 32;
    let hi_lo = hi & EPSILON;

    let (mut t0, borrow) = lo.overflowing_sub(hi_hi);
    if borrow {
        t0 = t0.wrapping_sub(EPSILON);
    }
    let t1 = hi_lo * EPSILON;
    let (mut res, carry) = t0.overflowing_add(t1);
    if carry {
        res = res.wrapping_add(EPSILON);
    }
    if res >= P { res - P } else { res }
}

impl Add for Fp {
    type Output = Fp;
    fn add(self, rhs: Fp) -> Fp {
        let (mut sum, carry) = self.0.overflowing_add(rhs.0);
        if carry {
            sum += EPSILON;
        }
        Fp::new(sum)
    }
}

impl Sub for Fp {
    type Output = Fp;
    fn sub(self, rhs: Fp) -> Fp {
        if self.0 >= rhs.0 {
            Fp(self.0 - rhs.0)
        } else {
            Fp(self.0.wrapping_sub(rhs.0).wrapping_add(P))
        }
    }
}

impl Mul for Fp {
    type Output = Fp;
    fn mul(self, rhs: Fp) -> Fp {
        Fp(reduce128(self.0 as u128 * rhs.0 as u128))
    }
}

/// Panics on division by zero, like integer division.
impl Div for Fp {
    type Output = Fp;
    #[allow(clippy::suspicious_arithmetic_impl)]
    fn div(self, rhs: Fp) -> Fp {
        self * rhs.inverse().expect("division by zero in Fp")
    }
}

impl Neg for Fp {
    type Output = Fp;
    fn neg(self) -> Fp {
        Fp::ZERO - self
    }
}

impl AddAssign for Fp {
    fn add_assign(&mut self, rhs: Fp) {
        *self = *self + rhs;
    }
}

impl SubAssign for Fp {
    fn sub_assign(&mut self, rhs: Fp) {
        *self = *self - rhs;
    }
}

impl DivAssign for Fp {
    fn div_assign(&mut self, rhs: Fp) {
        *self = *self / rhs;
    }
}

impl MulAssign for Fp {
    fn mul_assign(&mut self, rhs: Fp) {
        *self = *self * rhs;
    }
}

impl Sum for Fp {
    fn sum<I: Iterator<Item = Fp>>(iter: I) -> Fp {
        iter.fold(Fp::ZERO, Add::add)
    }
}

impl<'a> Sum<&'a Fp> for Fp {
    fn sum<I: Iterator<Item = &'a Fp>>(iter: I) -> Fp {
        iter.copied().sum()
    }
}

impl Product for Fp {
    fn product<I: Iterator<Item = Fp>>(iter: I) -> Fp {
        iter.fold(Fp::ONE, Mul::mul)
    }
}

impl<'a> Product<&'a Fp> for Fp {
    fn product<I: Iterator<Item = &'a Fp>>(iter: I) -> Fp {
        iter.copied().product()
    }
}

impl From<u64> for Fp {
    fn from(x: u64) -> Fp {
        Fp::new(x)
    }
}

/// Reduces any 128-bit value, such as a sum of `u64` products accumulated without reducing.
impl From<u128> for Fp {
    fn from(x: u128) -> Fp {
        Fp(reduce128(x))
    }
}

/// Negative values map to their additive inverse, so `Fp::from(-1i64) == -Fp::ONE`.
impl From<i64> for Fp {
    fn from(x: i64) -> Fp {
        let magnitude = Fp::new(x.unsigned_abs());
        if x < 0 { -magnitude } else { magnitude }
    }
}

impl fmt::Debug for Fp {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Fp({})", self.0)
    }
}

impl fmt::Display for Fp {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // xorshift, so the tests don't need a rand dependency
    fn values(n: usize) -> Vec<u64> {
        let mut s = 0x9e37_79b9_7f4a_7c15u64;
        let mut out = vec![0, 1, P - 1, P - 2, EPSILON, EPSILON + 1, u64::MAX];
        while out.len() < n {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            out.push(s);
        }
        out
    }

    #[test]
    fn matches_u128_reference() {
        let p = P as u128;
        let xs = values(500);
        for w in xs.windows(2) {
            let (a, b) = (w[0], w[1]);
            let (fa, fb) = (Fp::new(a), Fp::new(b));
            let (ra, rb) = (a as u128 % p, b as u128 % p);
            assert_eq!((fa + fb).value() as u128, (ra + rb) % p);
            assert_eq!((fa - fb).value() as u128, (ra + p - rb) % p);
            assert_eq!((fa * fb).value() as u128, ra * rb % p);
        }
    }

    #[test]
    fn reduce128_handles_the_extremes() {
        let p = P as u128;
        for x in [u128::MAX, u128::MAX - 1, 1u128 << 96, (1u128 << 96) - 1, p * p, p * (p - 1)] {
            assert_eq!(reduce128(x) as u128, x % p, "x = {x:#x}");
        }
    }

    #[test]
    fn sum_and_product_match_u128_reference() {
        let p = P as u128;
        let xs: Vec<Fp> = values(100).into_iter().map(Fp::new).collect();
        let sum = xs.iter().fold(0u128, |acc, x| (acc + x.value() as u128) % p);
        let product = xs.iter().filter(|x| !x.is_zero()).fold(1u128, |acc, x| acc * x.value() as u128 % p);
        assert_eq!(xs.iter().sum::<Fp>().value() as u128, sum);
        assert_eq!(xs.iter().copied().sum::<Fp>().value() as u128, sum);
        assert_eq!(xs.iter().filter(|x| !x.is_zero()).product::<Fp>().value() as u128, product);
        assert_eq!(std::iter::empty::<Fp>().sum::<Fp>(), Fp::ZERO);
        assert_eq!(std::iter::empty::<Fp>().product::<Fp>(), Fp::ONE);
    }

    #[test]
    fn division_undoes_multiplication() {
        let xs = values(100);
        for w in xs.windows(2) {
            let (a, b) = (Fp::new(w[0]), Fp::new(w[1]));
            if b.is_zero() {
                continue;
            }
            assert_eq!(a * b / b, a);
            let mut c = a * b;
            c /= b;
            assert_eq!(c, a);
        }
    }

    #[test]
    #[should_panic(expected = "division by zero")]
    fn division_by_zero_panics() {
        let _ = Fp::ONE / Fp::ZERO;
    }

    #[test]
    fn from_u128_and_i64_match_reference() {
        let p = P as u128;
        for w in values(100).windows(2) {
            let x = (w[0] as u128) << 64 | w[1] as u128;
            assert_eq!(Fp::from(x).value() as u128, x % p, "x = {x:#x}");
        }
        assert_eq!(Fp::from(u128::MAX).value() as u128, u128::MAX % p);
        assert_eq!(Fp::from(-1i64), -Fp::ONE);
        assert_eq!(Fp::from(i64::MIN), -Fp::new(1 << 63));
        assert_eq!(Fp::from(i64::MAX), Fp::new(i64::MAX as u64));
        assert_eq!(Fp::from(-5i64) + Fp::from(5i64), Fp::ZERO);
    }

    #[test]
    fn sqrt_of_a_square_squares_back() {
        for x in values(200) {
            let sq = Fp::new(x).square();
            let r = sq.sqrt().expect("a square has a root");
            assert_eq!(r.square(), sq, "x = {x}");
        }
        assert_eq!(Fp::ZERO.sqrt(), Some(Fp::ZERO));
    }

    #[test]
    fn sqrt_rejects_non_squares() {
        assert_eq!(Fp::new(GENERATOR).sqrt(), None);
        assert_eq!((Fp::new(GENERATOR) * Fp::new(4)).sqrt(), None);
        assert_eq!((-Fp::ONE).sqrt().map(Fp::square), Some(-Fp::ONE));
    }

    fn vectors_json() -> String {
        let list = |xs: &[Fp]| xs.iter().map(|x| x.value().to_string()).collect::<Vec<_>>().join(", ");
        let samples = [0u64, 1, 2, 7, 12_345_678_901, P - 1, P - 2, u64::MAX - P];
        let mut out = String::from("{\n");
        out += &format!("  \"p\": {P},\n");
        let roots: Vec<Fp> = (0..=TWO_ADICITY).map(Fp::root_of_unity).collect();
        out += &format!("  \"roots_of_unity\": [{}],\n", list(&roots));
        out += "  \"products\": [\n";
        for (k, w) in samples.windows(2).enumerate() {
            let (a, b) = (Fp::new(w[0]), Fp::new(w[1]));
            let comma = if k + 2 < samples.len() { "," } else { "" };
            out += &format!("    [{}, {}, {}]{comma}\n", a.value(), b.value(), (a * b).value());
        }
        out += "  ],\n";
        let invertible: Vec<Fp> = samples.iter().map(|&x| Fp::new(x)).filter(|x| !x.is_zero()).collect();
        let inverses: Vec<Fp> = invertible.iter().map(|x| x.inverse().unwrap()).collect();
        out += &format!("  \"inverses\": [[{}], [{}]],\n", list(&invertible), list(&inverses));
        let coeffs: Vec<Fp> = (1..=8u64).map(Fp::new).collect();
        let mut evals = coeffs.clone();
        ntt(&mut evals);
        out += &format!("  \"ntt\": [[{}], [{}]]\n", list(&coeffs), list(&evals));
        out + "}\n"
    }

    #[test]
    fn test_vectors_file_matches_the_implementation() {
        let expected = vectors_json();
        let file = include_str!("../test-vectors.json").replace("\r\n", "\n");
        if std::env::var_os("WRITE_VECTORS").is_some() {
            std::fs::write(concat!(env!("CARGO_MANIFEST_DIR"), "/test-vectors.json"), &expected).unwrap();
            return;
        }
        assert_eq!(file, expected, "regenerate with WRITE_VECTORS=1 cargo test");
    }

    #[test]
    fn inverse() {
        assert_eq!(Fp::ZERO.inverse(), None);
        for x in values(200) {
            let a = Fp::new(x);
            if let Some(inv) = a.inverse() {
                assert_eq!(a * inv, Fp::ONE);
            }
        }
    }

    #[test]
    fn batch_inverse_matches_single() {
        let xs: Vec<Fp> = values(200).into_iter().map(Fp::new).filter(|x| !x.is_zero()).collect();
        let expected: Vec<Fp> = xs.iter().map(|x| x.inverse().unwrap()).collect();
        assert_eq!(Fp::batch_inverse(&xs), Some(expected));
        assert_eq!(Fp::batch_inverse(&[]), Some(vec![]));
    }

    #[test]
    fn batch_inverse_rejects_zero() {
        assert_eq!(Fp::batch_inverse(&[Fp::new(3), Fp::ZERO, Fp::new(5)]), None);
    }

    #[test]
    fn root_of_unity_has_exact_order() {
        for log_n in [1, 2, 8, 16, TWO_ADICITY] {
            let w = Fp::root_of_unity(log_n);
            assert_eq!(w.pow(1 << log_n), Fp::ONE);
            assert_ne!(w.pow(1 << (log_n - 1)), Fp::ONE);
        }
        assert_eq!(Fp::root_of_unity(1), -Fp::ONE);
    }

    #[test]
    #[should_panic]
    fn no_root_beyond_two_adicity() {
        Fp::root_of_unity(TWO_ADICITY + 1);
    }
}
