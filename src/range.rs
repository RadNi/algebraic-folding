use super::*;
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Side {
    pub cm: V,
    pub point: Vec<E>,
    pub value: Ext,
}

fn at(v: &[E], i: usize) -> E {
    v.get(i).copied().unwrap_or(ZERO)
}
fn bind(v: &mut Vec<E>, t: E) {
    for i in 0..v.len().div_ceil(2) {
        v[i] = v[2 * i].lerp(at(v, 2 * i + 1), t)
    }
    v.truncate(v.len().div_ceil(2))
}
fn sample(v: &[E], i: usize, x: E) -> E {
    at(v, 2 * i).lerp(at(v, 2 * i + 1), x)
}
// Columns in order D, w0, w*, fresh witnesses, and (only for a commitment) Q.
// Random linear combination of all four rows in the proposal.
struct Mix {
    ternary: Vec<E>,
    pad: Vec<E>,
    rec: [E; 2],
    mu: E,
}
impl Mix {
    fn test(&self, v: &[E], full: E, lo: E, g: [E; 3], h: E) -> E {
        let mut cubic = ZERO;
        let mut pad = ZERO;
        for (i, &x) in v.iter().enumerate() {
            if x == ZERO {
                continue;
            }
            if i == 0 || i >= 3 {
                cubic += self.ternary[i] * (x * x - ONE) * x
            }
            if i > 0 && i <= self.pad.len() {
                pad += self.pad[i - 1] * x
            }
        }
        let rec = self.rec[0] * (g[0] * v[0] - v[1]) + self.rec[1] * (g[1] * v[0] - v[2]);
        full * (cubic + g[2] * pad) + lo * rec + self.mu * h * v[v.len() - 1]
    }
}
struct Grid {
    cols: Vec<Vec<E>>,
    lo: Vec<E>,
    hi: Vec<E>,
    g: [Vec<E>; 3],
    h: Vec<E>,
}
impl Grid {
    fn round(&self, mix: &Mix) -> [E; 4] {
        let mut out = [ZERO; 4];
        let mut values = vec![ZERO; self.cols.len()];
        let low = self.lo.len() > 1;
        for i in 0..self.lo.len() * self.hi.len() / 2 {
            if self
                .cols
                .iter()
                .all(|c| at(c, 2 * i) == ZERO && at(c, 2 * i + 1) == ZERO)
            {
                continue;
            }
            for (j, t) in [0, 2, 3, 4].into_iter().enumerate() {
                let x = E(t, 0);
                for (v, c) in values.iter_mut().zip(&self.cols) {
                    *v = sample(c, i, x)
                }
                let (lo, hi, g) = if low {
                    let idx = 2 * i / self.lo.len();
                    (
                        sample(&self.lo, i % (self.lo.len() / 2), x),
                        self.hi[idx],
                        self.g.each_ref().map(|v| v[idx]),
                    )
                } else {
                    (
                        self.lo[0],
                        sample(&self.hi, i, x),
                        self.g.each_ref().map(|v| sample(v, i, x)),
                    )
                };
                out[j] += mix.test(&values, lo * hi, lo, g, sample(&self.h, i, x));
            }
        }
        out
    }
    fn bind(&mut self, t: E) {
        for v in &mut self.cols {
            bind(v, t)
        }
        bind(&mut self.h, t);
        if self.lo.len() > 1 {
            bind(&mut self.lo, t)
        } else {
            bind(&mut self.hi, t);
            for v in &mut self.g {
                bind(v, t)
            }
        }
    }
}
// Interpolate the line from evaluations at 0..p into monomial coefficients.
fn line(table: &[R], a: &[E], b: &[E]) -> Vec<Ext> {
    let p = a.len();
    let mut dd = vec![];
    for i in 0..=p {
        let pt: Vec<_> = a
            .iter()
            .zip(b)
            .map(|(&x, &y)| x.lerp(y, E(i as u32, 0)))
            .collect();
        dd.push(eval_at(table, &eq(&pt)))
    }
    for j in 1..=p {
        let inv = Q.inv(j as u32);
        for i in (j..=p).rev() {
            let previous = dd[i - 1];
            for (x, y) in dd[i].iter_mut().zip(previous) {
                *x = (*x - y).scale(inv)
            }
        }
    }
    let mut coeff = vec![EMPTY; p + 1];
    coeff[0] = dd[p];
    for i in (0..p).rev() {
        for j in (0..=p - i).rev() {
            let mut a = if j == 0 { dd[i] } else { coeff[j - 1] };
            for c in 0..N {
                a[c] = a[c] - coeff[j][c].scale(i as u32)
            }
            coeff[j] = a
        }
    }
    coeff
}
fn horner(a: &[Ext], x: E) -> Ext {
    a.iter().rev().fold(EMPTY, |z, v| plus(&times(&z, x), v))
}

pub fn range(
    io: &mut Wire,
    protocol: &Protocol,
    table: &mut V,
    side: &mut Side,
    y: &[R],
    corr: &R,
    (mut v, mut cm): (Vec<V>, Vec<V>),
) -> Result<()> {
    let size = protocol.size;
    let m = protocol.m;
    let layout = &protocol.layout;
    let p = log(size);
    let s = p + log(N);
    let low = log(m * N);
    let k = y.len();
    let old = limbs(G);
    let mid = limbs(gamma(k));
    let g_len = if io.proving {
        size / m
    } else {
        old.len() + mid.len()
    };
    let mut g = [vec![ZERO; g_len], vec![ZERO; g_len], vec![ONE; g_len]];
    g[2][0] = ZERO;
    for (i, &w) in old.iter().enumerate() {
        g[0][i] = E(w as u32, 0)
    }
    for (i, &w) in mid.iter().enumerate() {
        g[1][old.len() + i] = E(w as u32, 0)
    }
    let mut digits = vec![];
    let mut dig_cm = vec![];
    if io.proving {
        digits = decompose(&v[0], &old);
        digits.extend(decompose(&v[1], &mid));
        dig_cm = protocol.commit(&digits).to_vec();
    }
    v.insert(0, digits);
    cm.insert(0, io.rings(&dig_cm, RANK)?);
    let committed = protocol.mode.committed();
    let theta = if committed { io.random(N) } else { vec![] };
    let tau = io.random(s);
    let mix = Mix {
        ternary: io.random(cm.len()),
        pad: io.random(k + 2),
        rec: io.random(2).try_into().unwrap(),
        mu: if committed { io.random(1)[0] } else { ZERO },
    };
    let mut claim = if committed {
        mix.mu * dot(&theta, &lift(corr))
    } else {
        ZERO
    };
    let mut grid = if io.proving {
        let cols = v
            .iter()
            .map(|col| col.iter().flat_map(lift).collect())
            .collect();
        let h = if committed {
            layout.projected(y, &theta)
        } else {
            vec![]
        };
        Some(Grid {
            cols,
            lo: eq(&tau[..low]),
            hi: eq(&tau[low..]),
            g: g.clone(),
            h,
        })
    } else {
        None
    };
    let mut point = vec![];
    for _ in 0..s {
        let msg = grid.as_ref().map(|b| b.round(&mix)).unwrap_or([ZERO; 4]);
        let f = io.fields(&msg)?;
        let x = io.random(1)[0];
        point.push(x);
        claim = interpolate(&[f[0], claim - f[0], f[1], f[2], f[3]], x);
        if let Some(b) = grid.as_mut() {
            b.bind(x)
        }
    }
    let (coeff, r1) = point.split_at(log(N));
    let ec = eq(coeff);
    let a = if io.proving { eq(&side.point) } else { vec![] };
    let b = if io.proving { eq(r1) } else { vec![] };
    let mut old_eval = vec![];
    let mut new_eval = vec![];
    for col in &v {
        old_eval.push(io.ext(&if io.proving { eval_at(col, &a) } else { EMPTY })?);
        new_eval.push(io.ext(&if io.proving { eval_at(col, &b) } else { EMPTY })?);
    }
    let mut right = io.ext(&if io.proving {
        eval_at(table, &b)
    } else {
        EMPTY
    })?;
    // Only the verifier computes the compact public evaluation.
    if !io.proving {
        let vals: Vec<_> = new_eval.iter().map(|x| dot(x, &ec)).collect();
        let mut weights = [ZERO; 3];
        // g0,g* are zero after their occupied limbs. P is one off limb 0.
        for (i, (&a, &b)) in g[0].iter().zip(&g[1]).enumerate() {
            let w = point[low..].iter().enumerate().fold(ONE, |t, (j, &x)| {
                t * if i >> j & 1 == 1 { x } else { ONE - x }
            });
            weights[0] += a * w;
            weights[1] += b * w;
            if i == 0 {
                weights[2] = ONE - w
            }
        }
        let h = if committed {
            layout.compact(y, &theta, coeff, r1)
        } else {
            ZERO
        };
        if mix.test(
            &vals,
            equality(&tau, &point),
            equality(&tau[..low], &point[..low]),
            weights,
            h,
        ) != claim
        {
            return Err(Error::Sumcheck);
        }
    }
    let mut left = side.value;
    for i in 0..cm.len() {
        let chi = io.short();
        if io.proving {
            axpy(table, &chi, &v[i])
        }
        axpy(&mut side.cm, &chi, &cm[i]);
        left = plus(&left, &conv(&lift(&chi), &old_eval[i]));
        right = plus(&right, &conv(&lift(&chi), &new_eval[i]));
    }
    let mut poly = if io.proving {
        line(table, &side.point, r1)
    } else {
        vec![EMPTY; p + 1]
    };
    for z in &mut poly {
        *z = io.ext(z)?
    }
    if poly[0] != left || horner(&poly, ONE) != right {
        return Err(Error::Line);
    }
    let eta = io.random(1)[0];
    side.value = horner(&poly, eta);
    for (x, &y) in side.point.iter_mut().zip(r1) {
        *x = x.lerp(y, eta)
    }
    Ok(())
}
