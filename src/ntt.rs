use crate::Fp;

/// In-place forward NTT: evaluates the polynomial with coefficients `a` at the powers of a
/// primitive n-th root of unity. `a.len()` must be a power of two.
pub fn ntt(a: &mut [Fp]) {
    transform(a, Fp::root_of_unity(log2(a.len())));
}

/// Inverse of [`ntt`].
pub fn intt(a: &mut [Fp]) {
    let w_inv = Fp::root_of_unity(log2(a.len())).inverse().unwrap();
    transform(a, w_inv);
    let n_inv = Fp::new(a.len() as u64).inverse().unwrap();
    for x in a.iter_mut() {
        *x *= n_inv;
    }
}

/// Forward NTT over the coset `shift * <w>`: evaluates the polynomial at `shift * w^i`.
/// Provers use this for low-degree extension, where the evaluation domain must not meet the
/// trace domain. `shift` is usually the field generator, 7.
pub fn coset_ntt(a: &mut [Fp], shift: Fp) {
    scale_by_powers(a, shift);
    ntt(a);
}

/// Inverse of [`coset_ntt`]. Panics if `shift` is zero.
pub fn coset_intt(a: &mut [Fp], shift: Fp) {
    intt(a);
    scale_by_powers(a, shift.inverse().expect("coset shift must be non-zero"));
}

fn scale_by_powers(a: &mut [Fp], shift: Fp) {
    let mut s = Fp::ONE;
    for x in a.iter_mut() {
        *x *= s;
        s *= shift;
    }
}

/// Low-degree extension: takes the evaluations of a polynomial of degree below `n` on the
/// order-`n` subgroup and returns its evaluations on the coset `shift * <w>` of order
/// `n * blowup`. This is what a STARK prover does to each trace column before committing to it.
///
/// Panics unless `evals.len()` and `blowup` are powers of two whose product is at most 2^32.
pub fn low_degree_extend(evals: &[Fp], blowup: usize, shift: Fp) -> Vec<Fp> {
    assert!(blowup.is_power_of_two(), "blowup {blowup} is not a power of two");
    let mut coeffs = evals.to_vec();
    intt(&mut coeffs);
    coeffs.resize(evals.len() * blowup, Fp::ZERO);
    coset_ntt(&mut coeffs, shift);
    coeffs
}

fn log2(n: usize) -> u32 {
    assert!(n.is_power_of_two(), "NTT length {n} is not a power of two");
    n.trailing_zeros()
}

fn transform(a: &mut [Fp], w: Fp) {
    let n = a.len();
    if n == 1 {
        return;
    }
    let bits = n.trailing_zeros();
    for i in 0..n {
        let j = i.reverse_bits() >> (usize::BITS - bits);
        if i < j {
            a.swap(i, j);
        }
    }

    // w^0 .. w^(n/2 - 1), computed once. The stage with blocks of length `len` uses every
    // (n / len)-th entry, so no stage recomputes its twiddles per block.
    let mut twiddles = Vec::with_capacity(n / 2);
    let mut wk = Fp::ONE;
    for _ in 0..n / 2 {
        twiddles.push(wk);
        wk *= w;
    }

    let mut len = 2;
    while len <= n {
        let half = len / 2;
        let stride = n / len;
        for start in (0..n).step_by(len) {
            for k in 0..half {
                let u = a[start + k];
                let v = a[start + k + half] * twiddles[k * stride];
                a[start + k] = u + v;
                a[start + k + half] = u - v;
            }
        }
        len *= 2;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn naive_dft(coeffs: &[Fp]) -> Vec<Fp> {
        let w = Fp::root_of_unity(coeffs.len().trailing_zeros());
        (0..coeffs.len())
            .map(|i| {
                let x = w.pow(i as u64);
                coeffs.iter().rev().fold(Fp::ZERO, |acc, &c| acc * x + c)
            })
            .collect()
    }

    fn sample(n: usize) -> Vec<Fp> {
        (0..n as u64).map(|i| Fp::new(i * i * 31 + 7)).collect()
    }

    #[test]
    fn matches_naive_dft() {
        for n in [1, 2, 4, 8, 32] {
            let coeffs = sample(n);
            let mut fast = coeffs.clone();
            ntt(&mut fast);
            assert_eq!(fast, naive_dft(&coeffs), "n = {n}");
        }
    }

    #[test]
    fn round_trip() {
        let coeffs = sample(1 << 10);
        let mut a = coeffs.clone();
        ntt(&mut a);
        intt(&mut a);
        assert_eq!(a, coeffs);
    }

    #[test]
    fn polynomial_multiplication() {
        // (1 + 2x + 3x^2)(4 + 5x) = 4 + 13x + 22x^2 + 15x^3
        let mut a = [1, 2, 3, 0, 0, 0, 0, 0].map(Fp::new);
        let mut b = [4, 5, 0, 0, 0, 0, 0, 0].map(Fp::new);
        ntt(&mut a);
        ntt(&mut b);
        let mut c: Vec<Fp> = a.iter().zip(&b).map(|(x, y)| *x * *y).collect();
        intt(&mut c);
        assert_eq!(c, [4, 13, 22, 15, 0, 0, 0, 0].map(Fp::new));
    }

    #[test]
    fn coset_ntt_evaluates_on_the_shifted_domain() {
        let shift = Fp::new(7);
        for n in [1, 2, 8, 32] {
            let coeffs = sample(n);
            let w = Fp::root_of_unity(n.trailing_zeros());
            let expected: Vec<Fp> = (0..n)
                .map(|i| {
                    let x = shift * w.pow(i as u64);
                    coeffs.iter().rev().fold(Fp::ZERO, |acc, &c| acc * x + c)
                })
                .collect();
            let mut a = coeffs.clone();
            coset_ntt(&mut a, shift);
            assert_eq!(a, expected, "n = {n}");
            coset_intt(&mut a, shift);
            assert_eq!(a, coeffs, "n = {n}");
        }
    }

    #[test]
    fn low_degree_extend_matches_direct_evaluation() {
        let shift = Fp::new(7);
        for (n, blowup) in [(1, 1), (4, 2), (16, 8)] {
            let coeffs = sample(n);
            let mut evals = coeffs.clone();
            ntt(&mut evals);
            let lde = low_degree_extend(&evals, blowup, shift);
            assert_eq!(lde.len(), n * blowup);
            let w = Fp::root_of_unity((n * blowup).trailing_zeros());
            for (i, &y) in lde.iter().enumerate() {
                let x = shift * w.pow(i as u64);
                let direct = coeffs.iter().rev().fold(Fp::ZERO, |acc, &c| acc * x + c);
                assert_eq!(y, direct, "n = {n}, blowup = {blowup}, i = {i}");
            }
        }
    }

    #[test]
    #[should_panic(expected = "blowup 3 is not a power of two")]
    fn low_degree_extend_rejects_odd_blowup() {
        low_degree_extend(&sample(4), 3, Fp::new(7));
    }

    #[test]
    #[should_panic(expected = "not a power of two")]
    fn rejects_odd_lengths() {
        ntt(&mut sample(6));
    }
}
