// Symbolic compilation of the PLONK row residual with fixed columns substituted.
// A term is a product of trace cells and global transcript variables.
use super::{FlatOpKind, FoldingEvaluator, FoldingProverTrace, PermColumn, SparseGraph};
use ff::{PrimeField, WithSmallOrderMulGroup};
use std::collections::BTreeMap;
pub(crate) const MAX_DEGREE: usize = 6;
const RADIX: usize = MAX_DEGREE + 1;
type Keys = [u32; MAX_DEGREE];
const END: u32 = u32::MAX;
const GLOBAL: u32 = 1 << 30;
// END pads sorted factor lists. IDs below GLOBAL refer to row cells.
fn key(xs: &[u32]) -> Keys {
    let mut out = [END; MAX_DEGREE];
    out[..xs.len()].copy_from_slice(xs);
    out
}
#[derive(Clone)]
struct Expr<F>(Vec<(Keys, F)>);
impl<F: PrimeField> Expr<F> {
    fn zero() -> Self {
        Self(Vec::new())
    }
    fn scalar(v: F) -> Self {
        if v == F::ZERO {
            Self::zero()
        } else {
            Self(vec![(key(&[]), v)])
        }
    }
    fn var(id: u32) -> Self {
        Self(vec![(key(&[id]), F::ONE)])
    }
    fn scale(&self, v: F) -> Self {
        if v == F::ONE {
            return self.clone();
        }
        if v == F::ZERO {
            return Self::zero();
        }
        Self(self.0.iter().map(|(k, c)| (*k, *c * v)).collect())
    }
    fn neg(&self) -> Self {
        Self(self.0.iter().map(|(k, c)| (*k, -*c)).collect())
    }
    fn sum(&self, rhs: &Self) -> Self {
        let mut xs = self.0.clone();
        xs.extend_from_slice(&rhs.0);
        Self::collect(xs)
    }
    fn sub(&self, rhs: &Self) -> Self {
        self.sum(&rhs.neg())
    }
    fn prod(&self, rhs: &Self) -> Self {
        if self.0.is_empty() || rhs.0.is_empty() {
            return Self::zero();
        }
        let mut xs = Vec::with_capacity(self.0.len() * rhs.0.len());
        for (a, ac) in &self.0 {
            for (b, bc) in &rhs.0 {
                let mut k = [END; MAX_DEGREE];
                let mut n = 0;
                for &x in a.iter().chain(b.iter()).filter(|x| **x != END) {
                    k[n] = x;
                    n += 1;
                }
                k[..n].sort_unstable();
                xs.push((k, *ac * bc));
            }
        }
        Self::collect(xs)
    }
    fn collect(mut xs: Vec<(Keys, F)>) -> Self {
        xs.sort_unstable_by_key(|(k, _)| *k);
        xs.dedup_by(|(k, v), (prev, sum)| {
            if k == prev {
                *sum += *v;
                true
            } else {
                false
            }
        });
        xs.retain(|(_, c)| *c != F::ZERO);
        Self(xs)
    }
}
fn expand_graph<F: PrimeField>(
    g: &SparseGraph<F>,
    row: usize,
    ev: &FoldingEvaluator<F>,
    ch: &[Expr<F>],
    slots: &mut [Expr<F>],
) -> Vec<Expr<F>> {
    let (_, p) = g.program(row);
    slots[g.beta_idx] = ch[0].clone();
    slots[g.trash_idx] = ch[2 + ev.n_theta].clone();
    for j in 0..g.n_theta {
        slots[g.theta_idx + j] = ch[2 + j].clone();
    }
    for j in 0..g.n_y {
        slots[g.y_idx + j] = ch[3 + ev.n_theta + j].clone();
    }
    for read in &p.reads {
        let r = row.wrapping_add(read.rot as usize) & (ev.n - 1);
        slots[read.dst as usize] = if read.fixed {
            Expr::scalar(ev.fixed[read.col as usize][r])
        } else {
            Expr::var(read.col * ev.n as u32 + r as u32)
        };
    }
    for op in &p.ops {
        let a = &slots[op.a as usize];
        let b = &slots[op.b as usize];
        slots[op.dst as usize] = match op.kind {
            FlatOpKind::Add => a.sum(b),
            FlatOpKind::Sub => a.sub(b),
            FlatOpKind::Mul => a.prod(b),
            FlatOpKind::Square => a.prod(a),
            FlatOpKind::Double => a.sum(a),
            FlatOpKind::Negate => a.neg(),
        };
    }
    p.outputs
        .iter()
        .map(|&i| slots[i as usize].clone())
        .collect()
}
struct Group<F> {
    global: Vec<usize>,
    terms: Vec<(u32, Keys, F)>,
}
pub(crate) struct CoefficientPlan<F> {
    groups: Vec<Group<F>>,
    n: usize,
    used: Vec<u32>,
}
impl<F: WithSmallOrderMulGroup<3>> CoefficientPlan<F> {
    pub(crate) fn compile(ev: &FoldingEvaluator<F>, shape: &FoldingProverTrace<F>) -> Self {
        assert!(2 * ev.layout.m * ev.n <= GLOBAL as usize);
        let ch: Vec<_> = (0..shape.challenges().len())
            .map(|i| Expr::var(GLOBAL + i as u32))
            .collect();
        let y = &ch[3 + ev.n_theta..];
        // Use one virtual input for z(next)-z(row). Unchanged permutation and
        // lookup products then drop out before field coefficient expansion.
        let delta_cell = |c: usize, r: usize| Expr::var(((ev.layout.m + c) * ev.n + r) as u32);
        let cell = |c: usize, r: usize| Expr::var((c * ev.n + (r & (ev.n - 1))) as u32);
        let buf = |g: &SparseGraph<F>| {
            g.template
                .iter()
                .copied()
                .map(Expr::scalar)
                .collect::<Vec<_>>()
        };
        let mut gate_buf = buf(&ev.gates);
        let mut look_buf: Vec<Vec<_>> = ev
            .lookups
            .iter()
            .map(|b| b.iter().map(buf).collect())
            .collect();
        let mut trash_buf: Vec<_> = ev.trash.iter().map(buf).collect();
        let mut groups = BTreeMap::<Keys, Group<F>>::new();
        for row in 0..ev.n {
            let mut row_terms = Vec::new();
            let mut emit = |e: Expr<F>| row_terms.extend(e.0);
            emit(
                expand_graph(&ev.gates, row, ev, &ch, &mut gate_buf)
                    .pop()
                    .unwrap(),
            );
            let lay = &ev.layout;
            for (ci, set) in ev.perm_sets.iter().enumerate() {
                let z = cell(lay.perm + ci, row);
                if row == 0 {
                    if ci == 0 {
                        emit(y[ev.y_perm].prod(&Expr::scalar(F::ONE).sub(&z)))
                    } else {
                        emit(y[ev.y_perm + 1 + ci].prod(&z.sub(&cell(
                            lay.perm + ci - 1,
                            row.wrapping_add(ev.last_rotation as usize),
                        ))))
                    }
                }
                if row == ev.last_row && ci + 1 == lay.n_perm {
                    emit(y[ev.y_perm + 1].prod(&z.prod(&z).sub(&z)));
                }
                if row < ev.last_row {
                    let mut lhs = Expr::scalar(F::ONE);
                    let mut rhs = Expr::scalar(F::ONE);
                    for &(j, col) in set {
                        let v = match col {
                            PermColumn::Folded(c) => cell(c, row),
                            PermColumn::Fixed(c) => Expr::scalar(ev.fixed[c][row]),
                        }
                        .sum(&ch[1]);
                        lhs = lhs.prod(&v.sum(&ch[0].scale(ev.sigma[j][row])));
                        rhs = rhs.prod(&v.sum(&ch[0].scale(ev.delta_pows[j] * ev.omega_pows[row])));
                    }
                    let diff = delta_cell(lay.perm + ci, row)
                        .prod(&lhs)
                        .sum(&z.prod(&lhs.sub(&rhs)));
                    emit(y[ev.y_perm + 1 + lay.n_perm + ci].prod(&diff));
                }
            }
            for (li, batch) in ev.lookups.iter().enumerate() {
                let (mult, helpers, nh, agg) = lay.lookups[li];
                let iy = ev.y_lookups[li];
                let z = cell(agg, row);
                if row == 0 || row == ev.last_row {
                    emit(y[iy].prod(&z));
                    if row == 0 && ev.last_row == 0 {
                        emit(y[iy].prod(&z));
                    }
                }
                for (fi, g) in batch.iter().enumerate() {
                    let outs = expand_graph(g, row, ev, &ch, &mut look_buf[li][fi]);
                    let n = ev.lookup_inputs[li][fi];
                    let mut product = Expr::scalar(F::ONE);
                    let mut deriv = Expr::zero();
                    for v in &outs[..n] {
                        deriv = deriv.prod(v).sum(&product);
                        product = product.prod(v);
                    }
                    emit(y[iy + 1 + fi].prod(&cell(helpers + fi, row).prod(&product).sub(&deriv)));
                    if fi == 0 && row < ev.last_row {
                        let h = (0..nh).fold(Expr::zero(), |s, j| s.sum(&cell(helpers + j, row)));
                        let diff = delta_cell(agg, row).sub(&outs[n + 1].prod(&h));
                        emit(
                            y[iy + 1 + batch.len()]
                                .prod(&diff.prod(&outs[n]).sum(&cell(mult, row))),
                        );
                    }
                }
            }
            for (i, g) in ev.trash.iter().enumerate() {
                let c = expand_graph(g, row, ev, &ch, &mut trash_buf[i])
                    .pop()
                    .unwrap();
                emit(y[ev.y_trash + i].prod(&c.sub(
                    &cell(lay.trash + i, row).scale(F::ONE - ev.fixed[ev.trash_selector[i]][row]),
                )));
            }
            for (k, v) in Expr::collect(row_terms).0 {
                let split = k.partition_point(|&a| a < GLOBAL);
                let end = k.partition_point(|&a| a != END);
                let global = key(&k[split..end]);
                let group = groups.entry(global).or_insert_with(|| Group {
                    global: k[split..end]
                        .iter()
                        .map(|&a| (a - GLOBAL) as usize)
                        .collect(),
                    terms: Vec::new(),
                });
                group.terms.push((row as u32, key(&k[..split]), v));
            }
        }
        // Compact the witness access set once, using only public circuit data.
        let mut groups = groups.into_values().collect::<Vec<_>>();
        let mut used = groups
            .iter()
            .flat_map(|g| {
                g.terms
                    .iter()
                    .flat_map(|(_, k, _)| k.iter().take_while(|&&i| i != END).copied())
            })
            .collect::<Vec<_>>();
        used.sort_unstable();
        used.dedup();
        let mut remap = vec![0; 2 * ev.layout.m * ev.n];
        for (j, &i) in used.iter().enumerate() {
            remap[i as usize] = j as u32;
        }
        for g in &mut groups {
            for (_, k, _) in &mut g.terms {
                for v in k.iter_mut().take_while(|i| **i != END) {
                    *v = remap[*v as usize];
                }
            }
        }
        Self {
            groups,
            n: ev.n,
            used,
        }
    }
}

// Base-seven indexing is additive through total degree six.
#[derive(Clone)]
struct AffineForm<F>(Vec<(u32, F)>);
impl<F: PrimeField> AffineForm<F> {
    fn affine(x: [F; 5]) -> Self {
        let c = [x[4], x[0] - x[1], x[1] - x[2], x[2] - x[3], x[3] - x[4]];
        Self(
            [0, 1, 7, 49, 343]
                .into_iter()
                .zip(c)
                .filter(|&(_, v)| v != F::ZERO)
                .collect(),
        )
    }
}
fn visit<F: PrimeField>(
    forms: &[AffineForm<F>],
    keys: &[u32],
    exp: u32,
    c: F,
    sink: &mut impl FnMut(u32, F),
) {
    if keys.is_empty() {
        sink(exp, c);
        return;
    }
    for &(e, v) in &forms[keys[0] as usize].0 {
        visit(
            forms,
            &keys[1..],
            e + exp,
            if v == F::ONE { c } else { v * c },
            sink,
        );
    }
}
impl<F: WithSmallOrderMulGroup<3>> CoefficientPlan<F> {
    pub(crate) fn build(
        &self,
        tr: &[&FoldingProverTrace<F>; 5],
        w: &[F],
    ) -> BTreeMap<[usize; 4], F> {
        let cols = tr.map(|t| t.poly_values());
        let values = self
            .used
            .iter()
            .map(|&id| {
                let c = id as usize / self.n;
                let r = id as usize % self.n;
                let m = cols[0].len();
                AffineForm::affine(std::array::from_fn(|i| {
                    if c < m {
                        cols[i][c][r]
                    } else {
                        cols[i][c - m][(r + 1) & (self.n - 1)] - cols[i][c - m][r]
                    }
                }))
            })
            .collect::<Vec<_>>();
        let ch = tr.map(|t| t.challenges());
        let globals = (0..ch[0].len())
            .map(|j| AffineForm::affine(std::array::from_fn(|i| ch[i][j])))
            .collect::<Vec<_>>();
        let mut out = BTreeMap::new();
        // Sum the row-weighted local products first. Apply each monomial of
        // transcript challenges once to that sum, independent of row count.
        for group in &self.groups {
            let mut inner = vec![F::ZERO; RADIX.pow(4)];
            for &(row, ref k, c) in &group.terms {
                let n = k.partition_point(|&x| x != END);
                if k[..n].iter().any(|&x| values[x as usize].0.is_empty()) {
                    continue;
                }
                let v = w[row as usize];
                visit(
                    &values,
                    &k[..n],
                    0,
                    if c == F::ONE { v } else { c * v },
                    &mut |e, v| inner[e as usize] += v,
                );
            }
            let global = group.global.iter().map(|&x| x as u32).collect::<Vec<_>>();
            let mut coefficients = BTreeMap::new();
            visit(&globals, &global, 0, F::ONE, &mut |e, v| {
                *coefficients.entry(e).or_insert(F::ZERO) += v
            });
            for (e, &v) in inner.iter().enumerate().filter(|(_, v)| **v != F::ZERO) {
                for (&f, &u) in &coefficients {
                    let idx = e + (f as usize);
                    let b = [
                        idx % RADIX,
                        idx / RADIX % RADIX,
                        idx / RADIX.pow(2) % RADIX,
                        idx / RADIX.pow(3),
                    ];
                    *out.entry(b).or_insert(F::ZERO) += v * u;
                }
            }
        }
        out
    }
}
