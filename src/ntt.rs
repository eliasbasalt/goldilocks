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

/// Swaps every element with the one at its bit-reversed index. `ntt` and `intt` take and return
/// natural order; provers that commit to evaluations in bit-reversed order, as FRI does, so that
/// the two points folded together sit next to each other, use this to get there.
///
/// Panics unless the length is a power of two.
pub fn bit_reverse_permute<T>(a: &mut [T]) {
    let n = a.len();
    let bits = log2(n);
    if bits == 0 {
        return;
    }
    for i in 0..n {
        let j = i.reverse_bits() >> (usize::BITS - bits);
        if i < j {
            a.swap(i, j);
        }
    }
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
    bit_reverse_permute(a);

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
    fn bit_reverse_permute_matches_reversed_indices_and_undoes_itself() {
        let mut a: Vec<usize> = (0..16).collect();
        bit_reverse_permute(&mut a);
        assert_eq!(a, [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15]);
        bit_reverse_permute(&mut a);
        assert_eq!(a, (0..16).collect::<Vec<_>>());
        let mut one = [42];
        bit_reverse_permute(&mut one);
        assert_eq!(one, [42]);
    }

    #[test]
    #[should_panic(expected = "not a power of two")]
    fn rejects_odd_lengths() {
        ntt(&mut sample(6));
    }
}
