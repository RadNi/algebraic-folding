//! One process per format and shape. See paper/bench/compare.py.
use algebraic_folding::{Mode, Protocol, Result, Ring, Row};
use std::{env, time::Instant};

fn main() -> Result<()> {
    let args: Vec<_> = env::args().collect();
    let k: usize = args[1].parse().unwrap();
    let d: usize = args[2].parse().unwrap();
    let m: usize = args[3].parse().unwrap();
    let mode = match args[4].as_str() {
        "dense" => Mode::Dense,
        "sparse" => Mode::Sparse,
        "regular" => Mode::RegularCommitted,
        "compact" => Mode::SparseCommitted,
        _ => panic!("expected dense, sparse, regular or compact"),
    };
    let repetitions: usize = args[5].parse().unwrap();
    // Two rows (w_i-w_1)(w_2-w_3) w_0^(d-2). Alternate the vanishing factor.
    let rows: Vec<Row> = [0, 4]
        .into_iter()
        .map(|i| {
            [(i, 2, 1), (i, 3, -1), (1, 2, -1), (1, 3, 1)]
                .into_iter()
                .map(|(a, b, c)| {
                    let mut factors = vec![a, b];
                    factors.resize(d, 0);
                    (c, factors)
                })
                .collect()
        })
        .collect();
    let p = Protocol::with_mode(k, m, rows, [1; 32], mode)?;
    let fresh: Vec<_> = (0..k)
        .map(|j| {
            let mut w: Vec<_> = (0..m)
                .map(|i| {
                    Ring::from_signed(std::array::from_fn(|t| ((i + 2 * j + t) % 3) as i64 - 1))
                })
                .collect();
            if j % 2 == 0 {
                w[0] = w[1];
                w[4] = w[1];
            } else {
                w[3] = w[2];
            }
            w
        })
        .collect();
    let public = fresh
        .iter()
        .map(|w| p.commit_witness(w))
        .collect::<Result<Vec<_>>>()?;
    let (state, opening) = p.start();
    for trial in 0..=repetitions {
        let start = Instant::now();
        let step = p.prove(&state, &opening, &fresh)?;
        let prove = start.elapsed().as_nanos();
        let start = Instant::now();
        let next = p.verify(&state, &public, &step.proof)?;
        let verify = start.elapsed().as_nanos();
        assert_eq!(next, step.accumulator);
        assert_eq!(step.proof.len(), p.proof_size());
        p.decide(&next, &step.opening)?;
        if trial > 0 {
            println!(
                "{},{},{},{},{prove},{verify}",
                p.domain_size(),
                p.quotient_elements(),
                p.bootstrap_elements(),
                step.proof.len()
            );
        }
    }
    Ok(())
}
