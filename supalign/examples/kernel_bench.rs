//! Micro-benchmark of the matrix kernels: `cargo run --release --example kernel_bench`.
use std::time::Instant;
use supalign::kernels;

fn main() {
    let cases = [
        (128usize, 480usize, 480usize),
        (128, 480, 1920),
        (128, 1920, 480),
        (400, 400, 24),
    ];
    for (rows, n_in, n_out) in cases {
        let a: Vec<f32> = (0..rows * n_in).map(|i| (i % 17) as f32 * 0.01).collect();
        let w: Vec<f32> = (0..n_out * n_in).map(|i| (i % 13) as f32 * 0.01).collect();
        let bias = vec![0.1f32; n_out];
        let mut out = vec![0.0f32; rows * n_out];
        let repeats = (2_000_000_000 / (rows * n_in * n_out)).max(1);
        let clock = Instant::now();
        for _ in 0..repeats {
            kernels::matmul_bt(&a, &w, &bias, n_in, n_out, &mut out);
        }
        let seconds = clock.elapsed().as_secs_f64();
        let macs = (repeats * rows * n_in * n_out) as f64;
        let mut data = vec![0.0f32; kernels::packed_len(n_in, n_out)];
        kernels::pack_weights(&w, n_in, n_out, &mut data);
        let packed = kernels::PackedWeights {
            n_in,
            n_out,
            data: &data,
        };
        let clock = Instant::now();
        for _ in 0..repeats {
            kernels::matmul_packed(&a, packed, &bias, &mut out);
        }
        let packed_seconds = clock.elapsed().as_secs_f64();
        println!(
            "rows {rows:4} n_in {n_in:4} n_out {n_out:4}: dot {:.1}, packed {:.1} G multiply-adds/s",
            macs / seconds / 1e9,
            macs / packed_seconds / 1e9,
        );
    }
}
