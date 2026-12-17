use super::*;

fn evaluate(row: &Row, w: &[R]) -> R {
    row.iter().fold(R::ZERO, |acc, (c, ids)| {
        let t = ids.iter().fold(R::constant(*c), |v, &i| mul(&v, &w[i]));
        add(&acc, &t)
    })
}
fn horner(coeffs: &[R], x: &R) -> R {
    coeffs
        .iter()
        .rev()
        .fold(R::ZERO, |v, c| add(c, &mul(x, &v)))
}

impl Protocol {
    pub(crate) fn residual(&self, beta: &[R], w: &[R]) -> R {
        self.rows
            .iter()
            .zip(row_weights(beta))
            .fold(R::ZERO, |e, (row, t)| add(&e, &mul(&t, &evaluate(row, w))))
    }
    // Combine pairs of rows at successive coordinates beta_i + Z delta^(2^i).
    // Each pass removes one row-index bit and raises the degree by at most one.
    fn perturb(&self, beta: &[R], directions: &[R], w: &[R]) -> V {
        let mut polys: Vec<V> = self.rows.iter().map(|row| vec![evaluate(row, w)]).collect();
        for (b, d) in beta.iter().zip(directions) {
            polys = polys
                .chunks_exact(2)
                .map(|pair| {
                    let mut v = pair[0].clone();
                    v.push(R::ZERO);
                    for (i, x) in pair[1].iter().enumerate() {
                        v[i] = add(&v[i], &mul(x, b));
                        v[i + 1] = add(&v[i + 1], &mul(x, d));
                    }
                    v
                })
                .collect()
        }
        polys.pop().unwrap()
    }

    pub(crate) fn fold(
        &self,
        io: &mut Wire,
        acc: &mut Accumulator,
        opening: &mut Opening,
        fresh: &[V],
        public: &[Commitment],
    ) -> Result<()> {
        let mut delta = io.short();
        let directions: V = (0..acc.beta.len())
            .map(|_| {
                let x = delta;
                delta = mul(&x, &x);
                x
            })
            .collect();
        let f = if io.proving {
            let coeffs = self.perturb(&acc.beta, &directions, &opening.main);
            if coeffs[0] != acc.e {
                return Err(Error::Opening);
            }
            coeffs[1..].to_vec()
        } else {
            vec![]
        };
        let mut f = io.rings(&f, acc.beta.len())?;
        f.insert(0, acc.e);
        let alpha = io.short();
        axpy(&mut acc.beta, &alpha, &directions);
        let fa = horner(&f, &alpha);

        let mut tables = vec![std::mem::take(&mut opening.main)];
        tables.extend_from_slice(fresh);
        tables.resize(self.k + 1, vec![]);
        let mut cm = vec![acc.cm.clone()];
        cm.extend(public.iter().map(|t| t.to_vec()));

        let mut coeff = if io.proving {
            let mut claims = vec![R::ZERO; self.k + 1];
            claims[0] = fa;
            self.layout.build(&self.rows, &acc.beta, &tables, &claims)?
        } else {
            vec![]
        };
        // Both formats fix the polynomial before y. In the explicit case
        // the verifier computes the correction without a Q column or claim.
        let deferred = if self.mode.committed() {
            let q = if io.proving {
                self.layout.digits(&coeff)
            } else {
                vec![]
            };
            let cq = io.rings(&self.commit(&q), RANK)?;
            Some((q, cq))
        } else {
            coeff = io.rings(&coeff, self.layout.slots.len())?;
            Self::check_support(&self.layout, &coeff)?;
            None
        };
        let y: V = (0..self.k).map(|_| io.short()).collect();
        let correction = if deferred.is_some() {
            let value = if io.proving {
                self.layout.correction(&coeff, &y)
            } else {
                R::ZERO
            };
            io.ring(&value)?
        } else {
            self.layout.correction(&coeff, &y)
        };
        let error = add(&mul(&y[0], &fa), &correction);
        let middle_cm = combine(&y, &cm);
        let middle = if io.proving {
            combine(&y, &tables)
        } else {
            vec![]
        };
        opening.main = self.bootstrap(io, acc, &middle, &middle_cm, error)?;
        tables.insert(1, middle);
        cm.insert(1, middle_cm);
        if let Some((q, cq)) = deferred {
            tables.push(q);
            cm.push(cq);
        }
        range::range(
            io,
            self,
            &mut opening.table,
            &mut acc.side,
            &y,
            &correction,
            (tables, cm),
        )?;
        acc.depth += 1;
        Ok(())
    }

    fn check_support(layout: &Layout, coefficients: &[R]) -> Result<()> {
        if layout
            .slots
            .iter()
            .zip(coefficients)
            .any(|(s, c)| !s.admissible() && !c.is_zero())
        {
            return Err(Error::Encoding);
        }
        Ok(())
    }
    // The bootstrap uses two signed limbs and keeps its three quotients explicit.
    fn bootstrap(
        &self,
        io: &mut Wire,
        acc: &mut Accumulator,
        middle: &[R],
        middle_cm: &[R],
        error: R,
    ) -> Result<V> {
        let mut split = vec![];
        let mut cb = vec![];
        let mut eb = R::ZERO;
        let mut bq = vec![];
        if io.proving {
            let mut a = vec![];
            let mut b = vec![];
            for v in middle {
                let c = v.0.map(centered);
                a.push(R::from_signed(c.map(|x| x % BASE)));
                b.push(R::from_signed(c.map(|x| x / BASE)));
            }
            cb = self.commit(&b).to_vec();
            eb = self.residual(&acc.beta, &b);
            let ea = self.residual(&acc.beta, &a);
            split = vec![a, b, vec![R::ZERO; self.m]];
            bq = self
                .boot
                .build(&self.rows, &acc.beta, &split, &[ea, eb, R::ZERO])?;
        }
        let cb = io.rings(&cb, RANK)?;
        let eb = io.ring(&eb)?;
        let bq = io.rings(&bq, self.boot.slots.len())?;
        Self::check_support(&self.boot, &bq)?;
        let at_base = self
            .boot
            .correction(&bq, &[R::constant(1), R::constant(BASE + 1)]);
        let ea = sub(&sub(&error, &eb.scale(BASE)), &at_base);
        let mut ca = middle_cm.to_vec();
        axpy(&mut ca, &R::constant(-BASE), &cb);
        let z = [io.short(), io.short()];
        acc.e = add(
            &add(&mul(&z[0], &ea), &mul(&sub(&z[1], &z[0]), &eb)),
            &self.boot.correction(&bq, &z),
        );
        acc.cm = combine(&z, &[ca, cb]);
        Ok(if io.proving {
            combine(&z, &split)
        } else {
            vec![]
        })
    }
}
