// Evaluate the canonical quotients by divided differences. This benchmark
// produces values at one point, not the coefficient table used for commitment.
use super::super::linear_combination;
use super::{folded, residual, simplex, slot, FoldingEvaluator, FoldingProverTrace};
use ff::WithSmallOrderMulGroup;
use std::time::Instant;

fn at_point<F: WithSmallOrderMulGroup<3>>(
    ev: &FoldingEvaluator<'_, F>,
    traces: &[&FoldingProverTrace<F>],
    weights: &[F],
    endpoints: &[F],
    y: &[F],
) -> (Vec<F>, F) {
    let k = y.len();
    assert_eq!(traces.len(), k + 1);
    assert_eq!(endpoints.len(), k + 1);
    let cols: Vec<_> = traces.iter().map(|tr| tr.poly_values()).collect();
    let challenges: Vec<_> = traces.iter().map(|tr| tr.challenges()).collect();
    let mut tail = linear_combination(
        FoldingProverTrace::zero_like(traces[k]),
        &[traces[k]],
        &[F::ONE],
    );
    let mut mixed = FoldingProverTrace::zero_like(traces[k]);
    // U[r,s] has the coordinates 0 before r, 1 from r through s-1, and y thereafter.
    let mut u = vec![vec![F::ZERO; k + 1]; k + 1];
    for (row, &endpoint) in u.iter_mut().zip(endpoints) {
        row[k] = endpoint;
    }
    for s in (0..k).rev() {
        for (c, out) in tail.poly_values_mut().into_iter().enumerate() {
            for (j, v) in out.iter_mut().enumerate() {
                *v += y[s] * (cols[s][c][j] - cols[s + 1][c][j]);
            }
        }
        let mut tc = tail.challenges();
        for (j, v) in tc.iter_mut().enumerate() {
            *v += y[s] * (challenges[s][j] - challenges[s + 1][j]);
        }
        tail.set_challenges(&tc);
        u[s][s] = residual(ev, &tail, weights);
        let tail_cols = tail.poly_values();
        for r in 0..s {
            for (c, out) in mixed.poly_values_mut().into_iter().enumerate() {
                for (j, v) in out.iter_mut().enumerate() {
                    *v = tail_cols[c][j] + (cols[r][c][j] - cols[s][c][j]);
                }
            }
            let mc: Vec<_> = tc
                .iter()
                .enumerate()
                .map(|(j, &v)| v + challenges[r][j] - challenges[s][j])
                .collect();
            mixed.set_challenges(&mc);
            u[r][s] = residual(ev, &mixed, weights);
        }
    }
    let inv_one_minus: Vec<_> = y.iter().map(|&v| (F::ONE - v).invert().unwrap()).collect();
    let mut values = Vec::with_capacity(k * (k + 1) / 2);
    for r in 0..k {
        let mut current = (u[r][r] - u[r + 1][r + 1]) * y[r].invert().unwrap();
        for s in r..k {
            let next = u[r][s + 1] - u[r + 1][s + 1];
            values.push((current - next) * inv_one_minus[s]);
            current = next;
        }
    }
    (values, u[0][0])
}
fn point<F: WithSmallOrderMulGroup<3>>(k: usize) -> Vec<F> {
    let mut rng = rand_core::OsRng;
    (0..k)
        .map(|_| loop {
            let v = F::random(&mut rng);
            if v != F::ZERO && v != F::ONE {
                break v;
            }
        })
        .collect()
}

pub(super) fn benchmark<F: WithSmallOrderMulGroup<3>>(
    ev: &FoldingEvaluator<'_, F>,
    fresh: &[&FoldingProverTrace<F>],
    degree: usize,
    rows: usize,
) {
    assert_eq!((fresh.len(), degree), (64, 6));
    let running = FoldingProverTrace::zero_like(fresh[0]);
    let mut traces = vec![&running];
    traces.extend_from_slice(fresh);
    let mut weights = vec![F::ONE];
    let mut delta = F::random(rand_core::OsRng);
    let alpha = F::random(rand_core::OsRng);
    for _ in 0..rows.ilog2() {
        let beta = alpha * delta;
        let len = weights.len();
        for j in 0..len {
            weights.push(weights[j] * beta);
        }
        delta = delta.square();
    }
    assert_eq!(weights.len(), rows);
    let endpoints: Vec<_> = traces.iter().map(|tr| residual(ev, tr, &weights)).collect();
    assert!(endpoints[1..].iter().all(|v| *v == F::ZERO));
    // Check each individual divided difference against packed canonical
    // coefficients at a supported width, independently of the aggregate check.
    let four: [&FoldingProverTrace<F>; 5] =
        traces[..5].try_into().unwrap_or_else(|_| unreachable!());
    let y4: [F; 4] = point(4).try_into().unwrap();
    let (values4, h4) = at_point(ev, &four, &weights, &endpoints[..5], &y4);
    let plan = super::super::super::evaluator::structured::CoefficientPlan::compile(ev, fresh[0]);
    let (tables, _) = super::divide(plan.build(&four, &weights), degree);
    let (bits, dense) = super::pack(&tables, degree);
    let terms = simplex(degree - 2);
    let mut i = 0;
    for r in 0..4 {
        for s in r..4 {
            let expected: F = terms
                .iter()
                .map(|e| {
                    (0..4).fold(dense[slot(r, s, e, bits)], |v, j| {
                        v * y4[j].pow_vartime([e[j] as u64])
                    })
                })
                .sum();
            assert_eq!(values4[i], expected);
            i += 1;
        }
    }
    assert_eq!(h4, residual(ev, &folded(&four, &y4), &weights));

    let y = point(64);
    let timer = Instant::now();
    let (values, h) = at_point(ev, &traces, &weights, &endpoints, &y);
    let elapsed = timer.elapsed().as_secs_f64();
    let mut c = vec![y[0]];
    c.extend(y.windows(2).map(|p| p[1] - p[0]));
    c.push(F::ONE - y[63]);
    let mixed = linear_combination(FoldingProverTrace::zero_like(fresh[0]), &traces, &c);
    assert_eq!(h, residual(ev, &mixed, &weights));
    let mut correction = y[0] * endpoints[0];
    let mut index = 0;
    for r in 0..64 {
        for s in r..64 {
            correction += values[index] * y[r] * (F::ONE - y[s]);
            index += 1;
        }
    }
    assert_eq!(index, 2080);
    assert_eq!(correction, h);
    eprintln!("KRS64_VALUES,{index},{elapsed:.8}");
}
