//! Rough timings for field operations and the NTT. Run with `cargo run --release --example bench`.

use std::hint::black_box;
use std::time::{Duration, Instant};

use goldilocks::{Fp, ntt};

fn per_op(total: Duration, ops: u32) -> Duration {
    total / ops
}

fn main() {
    let xs: Vec<Fp> = (1..=1u64 << 20).map(|i| Fp::new(i.wrapping_mul(0x9e37_79b9_7f4a_7c15))).collect();

    let t = Instant::now();
    let mut acc = Fp::ONE;
    for &x in &xs {
        acc = black_box(acc * x);
    }
    println!("mul               {:>10.2?}", per_op(t.elapsed(), xs.len() as u32));

    let t = Instant::now();
    for &x in &xs[..10_000] {
        black_box(x.inverse());
    }
    println!("inverse           {:>10.2?}", per_op(t.elapsed(), 10_000));

    let t = Instant::now();
    black_box(Fp::batch_inverse(&xs));
    println!("batch_inverse     {:>10.2?} per element", per_op(t.elapsed(), xs.len() as u32));

    let t = Instant::now();
    for &x in &xs[..10_000] {
        black_box(x.square().sqrt());
    }
    println!("sqrt              {:>10.2?}", per_op(t.elapsed(), 10_000));

    for log_n in [12u32, 16, 20] {
        let mut a: Vec<Fp> = xs[..1 << log_n].to_vec();
        let t = Instant::now();
        ntt(&mut a);
        println!("ntt 2^{log_n:<2}          {:>10.2?}", t.elapsed());
    }
}
