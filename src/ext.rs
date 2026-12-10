//! The quadratic extension F_p[x] / (x^2 - 7).
//!
//! A STARK over Goldilocks draws its random challenges from an extension field, because 64 bits
//! of field size isn't enough soundness on its own. 7 has no square root mod p, so x^2 - 7 is
//! irreducible and the quotient is a field with p^2 elements, about 2^128.

use std::fmt;
use std::ops::{Add, AddAssign, Mul, MulAssign, Neg, Sub, SubAssign};

use crate::Fp;

const W: Fp = Fp::new(7);

/// `a + b·x` with x^2 = 7.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct Fp2 {
    pub a: Fp,
    pub b: Fp,
}

impl Fp2 {
    pub const ZERO: Fp2 = Fp2 { a: Fp::ZERO, b: Fp::ZERO };
    pub const ONE: Fp2 = Fp2 { a: Fp::ONE, b: Fp::ZERO };

    pub const fn new(a: Fp, b: Fp) -> Fp2 {
        Fp2 { a, b }
    }

    pub fn is_zero(self) -> bool {
        self == Fp2::ZERO
    }

    /// `a - b·x`, the image under the Frobenius map.
    pub fn conjugate(self) -> Fp2 {
        Fp2 { a: self.a, b: -self.b }
    }

    /// `a^2 - 7·b^2`, which is `self · conjugate(self)` and lies in the base field.
    pub fn norm(self) -> Fp {
        self.a.square() - W * self.b.square()
    }

    /// `None` for zero. One base-field inversion: `1 / z = conjugate(z) / norm(z)`.
    pub fn inverse(self) -> Option<Fp2> {
        let n = self.norm().inverse()?;
        Some(Fp2 { a: self.a * n, b: -self.b * n })
    }

    pub fn square(self) -> Fp2 {
        self * self
    }

    pub fn pow(self, mut exp: u64) -> Fp2 {
        let mut base = self;
        let mut acc = Fp2::ONE;
        while exp > 0 {
            if exp & 1 == 1 {
                acc *= base;
            }
            base = base.square();
            exp >>= 1;
        }
        acc
    }
}

impl Fp2 {
    /// Evaluates a base-field polynomial (coefficients lowest degree first) at an extension
    /// point by Horner's rule. This is the out-of-domain step of a STARK: the verifier picks `z`
    /// from the extension, and the prover opens every trace polynomial there.
    pub fn evaluate(coeffs: &[Fp], z: Fp2) -> Fp2 {
        coeffs.iter().rev().fold(Fp2::ZERO, |acc, &c| {
            let t = acc * z;
            Fp2 { a: t.a + c, b: t.b }
        })
    }
}

impl From<Fp> for Fp2 {
    fn from(a: Fp) -> Fp2 {
        Fp2 { a, b: Fp::ZERO }
    }
}

impl Add for Fp2 {
    type Output = Fp2;
    fn add(self, rhs: Fp2) -> Fp2 {
        Fp2 { a: self.a + rhs.a, b: self.b + rhs.b }
    }
}

impl Sub for Fp2 {
    type Output = Fp2;
    fn sub(self, rhs: Fp2) -> Fp2 {
        Fp2 { a: self.a - rhs.a, b: self.b - rhs.b }
    }
}

impl Mul for Fp2 {
    type Output = Fp2;
    fn mul(self, rhs: Fp2) -> Fp2 {
        Fp2 { a: self.a * rhs.a + W * self.b * rhs.b, b: self.a * rhs.b + self.b * rhs.a }
    }
}

impl Mul<Fp> for Fp2 {
    type Output = Fp2;
    fn mul(self, rhs: Fp) -> Fp2 {
        Fp2 { a: self.a * rhs, b: self.b * rhs }
    }
}

impl Neg for Fp2 {
    type Output = Fp2;
    fn neg(self) -> Fp2 {
        Fp2 { a: -self.a, b: -self.b }
    }
}

impl AddAssign for Fp2 {
    fn add_assign(&mut self, rhs: Fp2) {
        *self = *self + rhs;
    }
}

impl SubAssign for Fp2 {
    fn sub_assign(&mut self, rhs: Fp2) {
        *self = *self - rhs;
    }
}

impl MulAssign for Fp2 {
    fn mul_assign(&mut self, rhs: Fp2) {
        *self = *self * rhs;
    }
}

impl fmt::Debug for Fp2 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Fp2({} + {}·x)", self.a, self.b)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::P;

    fn sample(n: usize) -> Vec<Fp2> {
        let mut s = 0x2545_f491_4f6c_dd1du64;
        (0..n)
            .map(|_| {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                let a = s;
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                Fp2::new(Fp::new(a), Fp::new(s))
            })
            .collect()
    }

    #[test]
    fn x_squared_is_seven() {
        let x = Fp2::new(Fp::ZERO, Fp::ONE);
        assert_eq!(x.square(), Fp2::from(Fp::new(7)));
        assert_eq!(Fp::new(7).sqrt(), None, "x^2 - 7 must be irreducible");
    }

    #[test]
    fn field_laws_hold() {
        let xs = sample(60);
        for w in xs.windows(3) {
            let (a, b, c) = (w[0], w[1], w[2]);
            assert_eq!(a * b, b * a);
            assert_eq!((a * b) * c, a * (b * c));
            assert_eq!(a * (b + c), a * b + a * c);
            assert_eq!(a - a, Fp2::ZERO);
            assert_eq!(a + (-a), Fp2::ZERO);
        }
    }

    #[test]
    fn inverse_and_norm() {
        assert_eq!(Fp2::ZERO.inverse(), None);
        for z in sample(100) {
            assert_eq!(z * z.inverse().unwrap(), Fp2::ONE);
            assert_eq!(z * z.conjugate(), Fp2::from(z.norm()));
        }
    }

    #[test]
    fn frobenius_is_the_p_th_power() {
        for z in sample(20) {
            assert_eq!(z.pow(P), z.conjugate());
        }
    }

    #[test]
    fn evaluate_matches_the_factored_polynomial() {
        let (r, s) = (Fp::new(3), Fp::new(P - 11));
        // (x - r)(x - s) = x^2 - (r + s)x + rs
        let coeffs = [r * s, -(r + s), Fp::ONE];
        for z in sample(20) {
            let factored = (z - Fp2::from(r)) * (z - Fp2::from(s));
            assert_eq!(Fp2::evaluate(&coeffs, z), factored);
        }
        assert_eq!(Fp2::evaluate(&coeffs, Fp2::from(r)), Fp2::ZERO);
        assert_eq!(Fp2::evaluate(&[], Fp2::ONE), Fp2::ZERO);
    }

    #[test]
    fn evaluate_on_the_base_field_agrees_with_fp() {
        let coeffs = [5, 0, 7, 1, P - 2].map(Fp::new);
        for x in [0, 1, 2, 12_345, P - 1] {
            let x = Fp::new(x);
            let direct = coeffs.iter().rev().fold(Fp::ZERO, |acc, &c| acc * x + c);
            assert_eq!(Fp2::evaluate(&coeffs, Fp2::from(x)), Fp2::from(direct));
        }
    }

    #[test]
    fn base_field_embeds() {
        let (a, b) = (Fp::new(123_456_789), Fp::new(P - 5));
        assert_eq!(Fp2::from(a) * Fp2::from(b), Fp2::from(a * b));
        assert_eq!(Fp2::from(a) + Fp2::from(b), Fp2::from(a + b));
        assert_eq!(Fp2::new(a, b) * Fp::new(3), Fp2::new(a * Fp::new(3), b * Fp::new(3)));
    }
}
