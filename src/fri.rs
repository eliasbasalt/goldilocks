//! One round of FRI folding.
//!
//! FRI proves that a list of evaluations comes from a low-degree polynomial by halving it
//! repeatedly. Write f(x) = f_even(x^2) + x · f_odd(x^2). Given f on a coset s·⟨w⟩ of size n and
//! a verifier challenge β, one round produces f_even + β · f_odd on the coset s^2·⟨w^2⟩ of size
//! n / 2, a polynomial of half the degree.

use crate::Fp;

/// Folds evaluations of f on the coset `shift·⟨w⟩` (natural order, `w` the primitive root of
/// order `evals.len()`) into evaluations of `f_even + beta · f_odd` on `shift^2·⟨w^2⟩`.
///
/// Points i and i + n/2 are x and -x, since w^(n/2) = -1, so each output needs one inversion of
/// 2x; those are batched into a single field inversion.
///
/// Panics unless `evals.len()` is a power of two of at least 2, or if `shift` is zero.
pub fn fri_fold(evals: &[Fp], shift: Fp, beta: Fp) -> Vec<Fp> {
    let n = evals.len();
    assert!(n >= 2 && n.is_power_of_two(), "FRI fold needs a power-of-two length of at least 2, got {n}");
    assert!(!shift.is_zero(), "coset shift must be non-zero");
    let half = n / 2;
    let w = Fp::root_of_unity(n.trailing_zeros());
    let two = Fp::new(2);

    let mut denominators = Vec::with_capacity(half);
    let mut x = shift;
    for _ in 0..half {
        denominators.push(two * x);
        x *= w;
    }
    let inv_two_x = Fp::batch_inverse(&denominators).expect("2x is non-zero for a non-zero shift");
    let inv_two = two.inverse().expect("2 is invertible");

    (0..half)
        .map(|i| {
            let (a, b) = (evals[i], evals[i + half]);
            (a + b) * inv_two + beta * (a - b) * inv_two_x[i]
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{coset_ntt, evaluate_for_tests as evaluate};

    #[test]
    fn fold_matches_even_plus_beta_odd() {
        let shift = Fp::new(7);
        let beta = Fp::new(123_456_789);
        for log_n in 1..=6 {
            let n = 1usize << log_n;
            let coeffs: Vec<Fp> = (0..n as u64).map(|i| Fp::new(i * i * 97 + 13)).collect();
            let mut evals = coeffs.clone();
            coset_ntt(&mut evals, shift);
            let folded = fri_fold(&evals, shift, beta);

            let even: Vec<Fp> = coeffs.iter().step_by(2).copied().collect();
            let odd: Vec<Fp> = coeffs.iter().skip(1).step_by(2).copied().collect();
            let w2 = Fp::root_of_unity(log_n - 1);
            let s2 = shift.square();
            for (i, &y) in folded.iter().enumerate() {
                let x = s2 * w2.pow(i as u64);
                assert_eq!(y, evaluate(&even, x) + beta * evaluate(&odd, x), "n = {n}, i = {i}");
            }
        }
    }

    #[test]
    fn folding_a_low_degree_polynomial_all_the_way_leaves_a_constant() {
        let mut shift = Fp::new(7);
        let coeffs: Vec<Fp> = (1..=8u64).map(Fp::new).collect();
        let mut evals = coeffs.clone();
        evals.resize(64, Fp::ZERO);
        coset_ntt(&mut evals, shift);
        for beta in [3, 5, 11].map(Fp::new) {
            evals = fri_fold(&evals, shift, beta);
            shift = shift.square();
        }
        // Degree below 8 folded three times is a constant, so all 8 remaining values agree.
        assert_eq!(evals.len(), 8);
        assert!(evals.iter().all(|&e| e == evals[0]));
    }

    #[test]
    #[should_panic(expected = "power-of-two length of at least 2")]
    fn rejects_a_single_value() {
        fri_fold(&[Fp::ONE], Fp::new(7), Fp::ONE);
    }
}
