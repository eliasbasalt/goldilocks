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

/// Divides evaluations on the coset `shift·⟨w⟩` (natural order, size `evals.len()`) by the
/// vanishing polynomial of the trace domain, Z(x) = x^n - 1, in place. This is the quotient step
/// of a STARK: a constraint that holds on every trace row is divisible by Z, and the prover
/// commits to the quotient.
///
/// Z only takes `evals.len() / n` distinct values on the coset, because x^n repeats with that
/// period, so this costs that many inversions rather than one per point.
///
/// Panics unless `n` and `evals.len()` are powers of two with `n < evals.len()`, or if
/// `shift^n = 1`, which would put the coset on top of the trace domain where Z is zero.
pub fn divide_by_vanishing(evals: &mut [Fp], n: usize, shift: Fp) {
    let m = evals.len();
    assert!(
        n.is_power_of_two() && m.is_power_of_two() && n < m,
        "need power-of-two sizes with n < evals.len(), got n = {n}, len = {m}"
    );
    let period = m / n;
    // At x = shift·w^i, x^n = shift^n · (w^n)^i, and w^n has order `period`.
    let w_n = Fp::root_of_unity(m.trailing_zeros()).pow(n as u64);
    let shift_n = shift.pow(n as u64);
    let mut z = Vec::with_capacity(period);
    let mut x_n = shift_n;
    for _ in 0..period {
        z.push(x_n - Fp::ONE);
        x_n *= w_n;
    }
    let z_inv = Fp::batch_inverse(&z).expect("the coset must not meet the trace domain");
    for (i, e) in evals.iter_mut().enumerate() {
        *e *= z_inv[i % period];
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
    fn divide_by_vanishing_recovers_the_quotient() {
        let shift = Fp::new(7);
        for (log_n, log_blowup) in [(1, 1), (3, 2), (4, 3)] {
            let (n, m) = (1usize << log_n, 1usize << (log_n + log_blowup));
            let q = sample(m - n);
            // p = q · (x^n - 1)
            let mut p = vec![Fp::ZERO; m];
            for (i, &c) in q.iter().enumerate() {
                p[i] -= c;
                p[i + n] += c;
            }
            let mut quotient = p;
            coset_ntt(&mut quotient, shift);
            divide_by_vanishing(&mut quotient, n, shift);
            let mut expected = q.clone();
            expected.resize(m, Fp::ZERO);
            coset_ntt(&mut expected, shift);
            assert_eq!(quotient, expected, "n = {n}, len = {m}");
        }
    }

    #[test]
    #[should_panic(expected = "must not meet the trace domain")]
    fn divide_by_vanishing_rejects_a_shift_on_the_trace_domain() {
        let mut evals = sample(8);
        divide_by_vanishing(&mut evals, 4, Fp::ONE);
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
    #[should_panic(expected = "not a power of two")]
    fn rejects_odd_lengths() {
        ntt(&mut sample(6));
    }
}
