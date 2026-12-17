// Benchmark hook in the public Accordion implementation. This uses its scalar field.
use super::super::evaluator::FoldingEvaluator;
use super::{linear_combination, FoldingProverTrace};
use ff::{Field, WithSmallOrderMulGroup};
use std::{collections::BTreeMap, time::Instant};

#[path = "wide.rs"]
mod wide;

type Exp = [usize; 4];
fn simplex(degree: usize) -> Vec<Exp> {
    let mut v = Vec::new();
    for a in 0..=degree {
        for b in 0..=degree - a {
            for c in 0..=degree - a - b {
                for d in 0..=degree - a - b - c {
                    v.push([a, b, c, d]);
                }
            }
        }
    }
    v
}
fn residual<F: WithSmallOrderMulGroup<3>>(
    ev: &FoldingEvaluator<'_, F>,
    t: &FoldingProverTrace<F>,
    beta: &[F],
) -> F {
    ev.numerator(t).iter().zip(beta).map(|(v, w)| *v * w).sum()
}
fn interpolate<F: WithSmallOrderMulGroup<3>>(
    nodes: &[Exp],
    values: &[F],
    degree: usize,
) -> BTreeMap<Exp, F> {
    // Tensor binomial basis. It is unit triangular on the total-degree simplex.
    let mut choose = vec![vec![0u64; degree + 1]; degree + 1];
    let mut polys = vec![vec![F::ONE]];
    for n in 0..=degree {
        choose[n][0] = 1;
        for j in 1..=n {
            choose[n][j] = choose[n - 1][j] + choose[n - 1][j - 1];
        }
        if n == degree {
            break;
        }
        let mut next = vec![F::ZERO; n + 2];
        let inv = F::from((n + 1) as u64).invert().unwrap();
        for (i, &c) in polys[n].iter().enumerate() {
            next[i] -= c * F::from(n as u64) * inv;
            next[i + 1] += c * inv;
        }
        polys.push(next);
    }
    let mut newton = vec![F::ZERO; nodes.len()];
    let mut monomials = BTreeMap::new();
    for (i, &p) in nodes.iter().enumerate() {
        let mut c = values[i];
        for (j, q) in nodes[..i].iter().enumerate() {
            let factor = (0..4).map(|t| choose[p[t]][q[t]]).product::<u64>();
            if factor != 0 {
                c -= F::from(factor) * newton[j];
            }
        }
        newton[i] = c;
        for a in 0..=p[0] {
            for b in 0..=p[1] {
                for s in 0..=p[2] {
                    for t in 0..=p[3] {
                        let v =
                            c * polys[p[0]][a] * polys[p[1]][b] * polys[p[2]][s] * polys[p[3]][t];
                        *monomials.entry([a, b, s, t]).or_insert(F::ZERO) += v;
                    }
                }
            }
        }
    }
    monomials
}
fn divide<F: Field>(
    mut h: BTreeMap<Exp, F>,
    degree: usize,
) -> (Vec<BTreeMap<Exp, F>>, BTreeMap<Exp, F>) {
    let mut tables = vec![BTreeMap::new(); 10];
    let mut nodes = simplex(degree);
    nodes.sort_by_key(|e| std::cmp::Reverse(e.iter().sum::<usize>()));
    for mut e in nodes {
        if e.iter().sum::<usize>() < 2 {
            break;
        }
        let c = h.remove(&e).unwrap_or(F::ZERO);
        let r = e.iter().position(|v| *v > 0).unwrap();
        e[r] -= 1;
        let s = e.iter().rposition(|v| *v > 0).unwrap();
        e[s] -= 1;
        let idx = (0..r).map(|j| 4 - j).sum::<usize>() + s - r;
        *tables[idx].entry(e).or_insert(F::ZERO) -= c;
        e[r] += 1;
        *h.entry(e).or_insert(F::ZERO) += c;
    }
    (tables, h)
}
fn folded<F: WithSmallOrderMulGroup<3>>(
    tr: &[&FoldingProverTrace<F>],
    y: &[F; 4],
) -> FoldingProverTrace<F> {
    let c = [y[0], y[1] - y[0], y[2] - y[1], y[3] - y[2], F::ONE - y[3]];
    linear_combination(FoldingProverTrace::zero_like(tr[0]), tr, &c)
}
fn slot(r: usize, s: usize, exp: &Exp, bits: usize) -> usize {
    exp.iter()
        .enumerate()
        .fold(r | (s << 2), |idx, (j, &e)| idx | (e << (4 + j * bits)))
}
fn pack<F: Field>(tables: &[BTreeMap<Exp, F>], degree: usize) -> (usize, Vec<F>) {
    let bits = (usize::BITS - (degree - 2).leading_zeros()) as usize;
    let mut dense = vec![F::ZERO; 1 << (4 + 4 * bits)];
    let mut pair = 0;
    for r in 0..4 {
        for s in r..4 {
            for (exp, c) in &tables[pair] {
                assert!(exp.iter().sum::<usize>() <= degree - 2);
                assert!(exp[..r].iter().chain(&exp[s + 1..]).all(|&v| v == 0));
                dense[slot(r, s, exp, bits)] = *c;
            }
            pair += 1;
        }
    }
    (bits, dense)
}

fn reference<F: WithSmallOrderMulGroup<3>>(
    evaluator: &FoldingEvaluator<'_, F>,
    tr: &[&FoldingProverTrace<F>; 5],
    weights: &[F],
    nodes: &[Exp],
    degree: usize,
) -> (BTreeMap<Exp, F>, std::time::Duration) {
    let start = Instant::now();
    // W(Y) = w4 + sum_j Y_j (w_j - w_{j+1}). Walk the lattice of integer nodes by additions.
    let mut point = folded(tr, &[F::ZERO; 4]);
    let diffs: Vec<_> = (0..4)
        .map(|i| {
            linear_combination(
                FoldingProverTrace::zero_like(tr[0]),
                &tr[i..i + 2],
                &[F::ONE, -F::ONE],
            )
        })
        .collect();
    let mut prev = [0; 4];
    let mut values = Vec::with_capacity(nodes.len());
    for &node in nodes {
        for j in 0..4 {
            if prev[j] == node[j] {
                continue;
            }
            let inputs = diffs[j].poly_values();
            let changes = diffs[j].challenges();
            let mut ch = point.challenges();
            let count = node[j].abs_diff(prev[j]);
            for (out, add) in point.poly_values_mut().into_iter().zip(inputs) {
                if node[j] > prev[j] {
                    for (v, &d) in out.iter_mut().zip(add) {
                        for _ in 0..count {
                            *v += d;
                        }
                    }
                } else {
                    for (v, &d) in out.iter_mut().zip(add) {
                        for _ in 0..count {
                            *v -= d;
                        }
                    }
                }
            }
            for (v, d) in ch.iter_mut().zip(changes) {
                if node[j] > prev[j] {
                    for _ in 0..count {
                        *v += d;
                    }
                } else {
                    for _ in 0..count {
                        *v -= d;
                    }
                }
            }
            point.set_challenges(&ch);
        }
        values.push(residual(evaluator, &point, weights));
        prev = node;
    }
    let evaluation = start.elapsed();
    (interpolate(nodes, &values, degree), evaluation)
}

pub(crate) fn benchmark<F: WithSmallOrderMulGroup<3>>(
    evaluator: &FoldingEvaluator<'_, F>,
    traces: &[&FoldingProverTrace<F>],
    degree: usize,
    rows: usize,
) {
    assert_eq!(traces.len(), 64);
    if std::env::var_os("KRS_WIDE_EVAL").is_some() {
        return wide::benchmark(evaluator, traces, degree, rows);
    }
    let nodes = simplex(degree);
    let mut running = FoldingProverTrace::zero_like(traces[0]);
    let mut rng = rand_core::OsRng;
    let mut beta = vec![F::ZERO; rows.ilog2() as usize];
    assert_eq!(1 << beta.len(), rows);
    let reference_mode = std::env::var_os("KRS_REFERENCE").is_some()
        || degree > super::super::evaluator::structured::MAX_DEGREE;
    let cross_check = std::env::var_os("KRS_CHECK_REFERENCE").is_some();
    let plan = if reference_mode {
        None
    } else {
        let timer = Instant::now();
        let plan =
            super::super::evaluator::structured::CoefficientPlan::compile(evaluator, traces[0]);
        eprintln!("KRS_PREP,{:.8}", timer.elapsed().as_secs_f64());
        Some(plan)
    };
    for (fold, batch) in traces.chunks_exact(4).enumerate() {
        let tr = [&running, batch[0], batch[1], batch[2], batch[3]];
        let mut delta = F::random(&mut rng);
        let alpha = F::random(&mut rng);
        let mut weights = vec![F::ONE];
        for b in &mut beta {
            *b += alpha * delta;
            let old = weights.len();
            for i in 0..old {
                weights.push(weights[i] * *b);
            }
            delta = delta.square();
        }
        // Independent endpoint checks and challenge generation stay outside the timer.
        for fresh in batch {
            assert!(evaluator.numerator(fresh).iter().all(|v| *v == F::ZERO));
        }
        let old_residual = residual(evaluator, &running, &weights);
        let y = std::array::from_fn(|_| F::random(&mut rng));
        let start = Instant::now();
        let (h, eval_time) = if let Some(plan) = &plan {
            let h = plan.build(&tr, &weights);
            (h, start.elapsed())
        } else {
            reference(evaluator, &tr, &weights, &nodes, degree)
        };
        let (tables, mut rem) = divide(h, degree);
        let (bits, dense) = pack(&tables, degree);
        let total = start.elapsed();
        if plan.is_some() && cross_check {
            let (ref_tables, ref_rem) = divide(
                reference(evaluator, &tr, &weights, &nodes, degree).0,
                degree,
            );
            let (ref_bits, ref_dense) = pack(&ref_tables, degree);
            assert_eq!(ref_bits, bits);
            assert_eq!(ref_dense, dense, "packed quotient mismatch in fold {fold}");
            for key in ref_rem.keys().chain(rem.keys()) {
                assert_eq!(
                    ref_rem.get(key).copied().unwrap_or(F::ZERO),
                    rem.get(key).copied().unwrap_or(F::ZERO)
                );
            }
            eprintln!("KRS_EQUAL,{fold},{}", dense.len());
        }
        assert_eq!(rem.remove(&[1, 0, 0, 0]).unwrap_or(F::ZERO), old_residual);
        assert!(rem.values().all(|v| *v == F::ZERO));
        let next = folded(&tr, &y);
        let mut expected = y[0] * old_residual;
        let terms = simplex(degree - 2);
        for r in 0..4 {
            for s in r..4 {
                let q: F = terms
                    .iter()
                    .map(|e| {
                        (0..4).fold(dense[slot(r, s, e, bits)], |v, j| {
                            v * y[j].pow_vartime([e[j] as u64])
                        })
                    })
                    .sum();
                expected += y[r] * (F::ONE - y[s]) * q;
            }
        }
        assert_eq!(
            expected,
            residual(evaluator, &next, &weights),
            "fold {fold}"
        );
        running = next;
        eprintln!(
            "{},{fold},{degree},{},{:.8},{:.8}",
            if reference_mode { "KRS" } else { "KRS_OPT" },
            if reference_mode { nodes.len() } else { 0 },
            eval_time.as_secs_f64(),
            total.as_secs_f64()
        );
    }
}
