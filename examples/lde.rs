//! Low-degree extension of an execution trace, the step a STARK prover runs on every column
//! before committing to it.
//!
//! The trace here is a Fibonacci column of 2^16 rows. The prover interpolates it into a
//! polynomial of degree below 2^16, then evaluates that polynomial on a coset 8 times larger.
//! The coset keeps the new domain disjoint from the trace domain, which the later quotient
//! step needs. Run with `cargo run --release --example lde`.

use std::time::Instant;

use goldilocks::{Fp, intt, low_degree_extend};

const LOG_ROWS: u32 = 16;
const BLOWUP: usize = 8;

fn main() {
    let rows = 1 << LOG_ROWS;
    let mut trace = vec![Fp::ONE, Fp::ONE];
    while trace.len() < rows {
        let next = trace[trace.len() - 1] + trace[trace.len() - 2];
        trace.push(next);
    }

    let shift = Fp::new(7);
    let start = Instant::now();
    let lde = low_degree_extend(&trace, BLOWUP, shift);
    let elapsed = start.elapsed();

    // Interpolate separately, only to have something to check the extension against.
    let mut coeffs = trace.clone();
    intt(&mut coeffs);

    // Spot-check a few extended points against direct evaluation of the polynomial.
    let w = Fp::root_of_unity(LOG_ROWS + BLOWUP.trailing_zeros());
    for i in [0, 1, 12_345, rows * BLOWUP - 1] {
        let x = shift * w.pow(i as u64);
        let direct = coeffs.iter().rev().fold(Fp::ZERO, |acc, &c| acc * x + c);
        assert_eq!(lde[i], direct, "point {i}");
    }

    // Every BLOWUP-th point of the unshifted extension would be the trace itself; on the coset
    // none of them are, which is the point.
    let overlaps = (0..rows).filter(|&i| lde[i * BLOWUP] == trace[i]).count();

    println!("trace rows       {rows}");
    println!("extended points  {}", lde.len());
    println!("interpolate + extend  {elapsed:.2?}");
    println!("spot checks      4/4 match direct evaluation");
    println!("points shared with the trace domain  {overlaps}");
}
