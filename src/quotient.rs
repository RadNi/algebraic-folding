use super::*;
use std::collections::BTreeMap;
pub struct Slot {
    r: usize,
    s: usize,
    a: Vec<u32>,
    pub offset: usize,
}
impl Slot {
    pub fn admissible(&self) -> bool {
        self.a
            .iter()
            .enumerate()
            .all(|(i, &n)| n == 0 || (self.r..=self.s).contains(&i))
    }
    // Insert the two endpoints. Occurrence t of variable i (zero-based
    // position in the sorted multiset) sets bit i+t, even for repeated i.
    fn word(&self) -> usize {
        let mut word = 0;
        let mut t = 0;
        for (i, &n) in self.a.iter().enumerate() {
            let count = n as usize + usize::from(i == self.r) + usize::from(i == self.s);
            for _ in 0..count {
                word |= 1 << (i + t);
                t += 1;
            }
        }
        word
    }
}
pub struct Layout {
    multiset: bool,
    pub slots: Vec<Slot>,
    pub size: usize,
    k: usize,
    limit: usize,
    bits: usize,
}
impl Layout {
    pub fn new(k: usize, d: usize, mode: Mode) -> Self {
        let regular = 2 * log(k) + k * log(d - 1);
        // At degree two all pairs are already admissible.
        let word_bits = (mode == Mode::SparseCommitted && d > 2).then_some(k + d - 1);
        fn visit(a: &mut Vec<u32>, n: usize, left: usize, out: &mut Vec<Vec<u32>>) {
            if n == 0 {
                out.push(a.clone());
                return;
            }
            for i in 0..=left {
                a.push(i as u32);
                visit(a, n - 1, left - i, out);
                a.pop();
            }
        }
        let bits = log(d - 1);
        let mut slots = vec![];
        for r in 0..k {
            for s in r..k {
                let (start, width) = if mode.sparse() {
                    (r, s - r + 1)
                } else {
                    (0, k)
                };
                let mut exps = vec![];
                visit(&mut vec![0; start], width, d - 2, &mut exps);
                for mut a in exps {
                    a.resize(k, 0);
                    let mut slot = Slot { r, s, a, offset: 0 };
                    let mut id = (r << log(k)) | s;
                    for &v in slot.a.iter().rev() {
                        id = (id << bits) | v as usize
                    }
                    if word_bits.is_some() {
                        id = slot.word();
                    }
                    slot.offset = id << log(J);
                    slots.push(slot);
                }
            }
        }
        Self {
            slots,
            multiset: word_bits.is_some(),
            size: if mode.committed() {
                1 << (word_bits.unwrap_or(regular) + log(J))
            } else {
                0
            },
            k,
            limit: d - 2,
            bits,
        }
    }
    /// Expand each constraint on the affine path through w[0], ..., w[k].
    /// Reduce terms as they are generated, without materializing a second
    /// multivariate polynomial. Each reduction removes one variable.
    pub fn build(&self, cs: &[Row], beta: &[R], w: &[V], claims: &[R]) -> Result<V> {
        let k = self.k;
        let mut constant = R::ZERO;
        let mut linear = vec![R::ZERO; k];
        let mut q = BTreeMap::new();
        let weights = row_weights(beta);
        for (row, weight) in cs.iter().zip(&weights) {
            for (coefficient, indices) in row {
                let mut terms = BTreeMap::from([(vec![0u32; k], weight.scale(*coefficient))]);
                for &column in indices {
                    // w_k + sum_j Y_j (w_j - w_{j+1})
                    let differences: V = w
                        .windows(2)
                        .map(|pair| sub(&pair[0][column], &pair[1][column]))
                        .collect();
                    let mut next = BTreeMap::new();
                    for (powers, value) in terms {
                        if value.is_zero() {
                            continue;
                        }
                        for (i, factor) in differences.iter().chain([&w[k][column]]).enumerate() {
                            if factor.is_zero() {
                                continue;
                            }
                            let mut exponent = powers.clone();
                            if i < k {
                                exponent[i] += 1
                            }
                            let entry = next.entry(exponent).or_default();
                            *entry = add(entry, &mul(&value, factor));
                        }
                    }
                    terms = next;
                }
                for (mut powers, value) in terms {
                    if value.is_zero() {
                        continue;
                    }
                    let Some(r) = powers.iter().position(|&n| n > 0) else {
                        constant = add(&constant, &value);
                        continue;
                    };
                    powers[r] -= 1;
                    // Y_r Y_s M = Y_r M - Y_r (1 - Y_s) M.
                    while let Some(s) = powers.iter().rposition(|&n| n > 0) {
                        powers[s] -= 1;
                        let entry = q.entry((r, s, powers.clone())).or_default();
                        *entry = sub(entry, &value);
                    }
                    linear[r] = add(&linear[r], &value);
                }
            }
        }
        if constant != claims[k] || (0..k).any(|i| linear[i] != sub(&claims[i], &claims[i + 1])) {
            return Err(Error::Witness);
        }
        let coefficients = self
            .slots
            .iter()
            .map(|s| q.remove(&(s.r, s.s, s.a.clone())).unwrap_or_default())
            .collect();
        if q.values().any(|x| !x.is_zero()) {
            return Err(Error::Witness);
        }
        Ok(coefficients)
    }
    pub fn digits(&self, a: &[R]) -> V {
        let mut z = vec![R::ZERO; self.size];
        let powers: Vec<_> = (0..J).map(|j| 3i64.pow(j as u32)).collect();
        for (s, x) in self.slots.iter().zip(a) {
            if !x.is_zero() {
                let digits = decompose(std::slice::from_ref(x), &powers);
                z[s.offset..s.offset + J].clone_from_slice(&digits);
            }
        }
        z
    }
    fn weights(&self, y: &[R], support: Option<&[R]>) -> V {
        let mut pow = vec![];
        for yi in y {
            let mut row = vec![R::constant(1)];
            for j in 0..self.limit {
                row.push(mul(&row[j], yi))
            }
            pow.push(row)
        }
        self.slots
            .iter()
            .enumerate()
            .map(|(index, s)| {
                if support.is_some_and(|a| a[index].is_zero()) {
                    return R::ZERO;
                }
                let mut t = mul(&y[s.r], &sub(&R::constant(1), &y[s.s]));
                for (i, &a) in s.a.iter().enumerate() {
                    if a != 0 {
                        t = mul(&t, &pow[i][a as usize])
                    }
                }
                t
            })
            .collect()
    }
    pub fn correction(&self, a: &[R], y: &[R]) -> R {
        assert_eq!(a.len(), self.slots.len());
        self.weights(y, Some(a))
            .iter()
            .zip(a)
            .filter(|(_, c)| !c.is_zero())
            .fold(R::ZERO, |v, (x, c)| add(&v, &mul(x, c)))
    }
    pub fn projected(&self, y: &[R], theta: &[E]) -> Vec<E> {
        let mut v = vec![ZERO; self.size * N];
        for (s, w) in self.slots.iter().zip(self.weights(y, None)) {
            for c in 0..N {
                let mut val = ZERO;
                for i in 0..N {
                    let t = theta[(i + c) % N].scale(w.0[i]);
                    val += if i + c < N { t } else { ZERO - t }
                }
                for j in 0..J {
                    v[(s.offset + j) * N + c] = val;
                    val = val.scale(3)
                }
            }
        }
        v
    }
    // Weighted automaton for the sorted multiset code. A prefix with j
    // ones can append variable i = bit - j. Only the final occurrence
    // contributes 1-y_i instead of y_i, so track both possible products.
    fn word_weight(&self, y: &[R], bits: &[E]) -> Ext {
        let d = self.limit + 2;
        let mut product = vec![EMPTY; d + 1];
        let mut last = vec![EMPTY; d + 1];
        product[0][0] = ONE;
        for (bit, &x) in bits.iter().enumerate() {
            for j in (0..=d.min(bit + 1)).rev() {
                product[j] = times(&product[j], ONE - x);
                last[j] = times(&last[j], ONE - x);
                if j == 0 {
                    continue;
                }
                let i = bit + 1 - j;
                if i >= self.k {
                    continue;
                }
                let prefix = times(&product[j - 1], x);
                let included = conv(&prefix, &lift(&y[i]));
                product[j] = plus(&product[j], &included);
                last[j] = plus(&last[j], &plus(&prefix, &times(&included, ZERO - ONE)));
            }
        }
        last[2..].iter().fold(EMPTY, |acc, w| plus(&acc, w))
    }
    // Low bits select a ternary digit, then a coefficient, then zero padding.
    pub fn compact(&self, y: &[R], theta: &[E], c: &[E], r: &[E]) -> E {
        let (digit, r) = r.split_at(log(J));
        let (address, pad) = r.split_at(log(self.size) - log(J));
        let weight = if self.multiset {
            self.word_weight(y, address)
        } else {
            self.regular_weight(y, address)
        };
        let mut scalar = ZERO;
        let mut pow = 1;
        for w in eq(digit).into_iter().take(J) {
            scalar += w.scale(pow);
            pow = Q.mul(pow, 3)
        }
        for &x in pad {
            scalar = scalar * (ONE - x)
        }
        let coeff: Ext = eq(c).try_into().unwrap();
        dot(theta, &conv(&coeff, &weight)) * scalar
    }
    fn regular_weight(&self, y: &[R], address: &[E]) -> Ext {
        let k = self.k;
        let l = self.bits;
        let (a, rest) = address.split_at(k * l);
        let (s, r) = rest.split_at(log(k));
        let (er, es) = (eq(r), eq(s));
        let mut pre = EMPTY;
        let mut pair = EMPTY;
        for i in 0..k {
            pre = plus(&pre, &times(&lift(&y[i]), er[i]));
            let b = lift(&sub(&R::constant(1), &y[i]));
            pair = plus(&pair, &times(&conv(&pre, &b), es[i]))
        }
        let mut one = EMPTY;
        one[0] = ONE;
        let mut carry = vec![EMPTY; k + 1];
        carry[0] = one;
        let mut powers: Vec<_> = y.iter().map(lift).collect();
        let offset = (1 << l) - 1 - self.limit;
        for bit in 0..l {
            let mut p = vec![EMPTY; k + 1];
            p[0] = one;
            for i in 0..k {
                let t = a[i * l + bit];
                for j in (0..=i).rev() {
                    p[j + 1] = plus(&p[j + 1], &times(&conv(&p[j], &powers[i]), t));
                    p[j] = times(&p[j], ONE - t)
                }
                powers[i] = conv(&powers[i], &powers[i]);
            }
            let mut next = vec![EMPTY; k + 1];
            for (i, incoming) in carry.iter().enumerate() {
                for (j, column) in p.iter().enumerate() {
                    let t = (i + j + ((offset >> bit) & 1)) / 2;
                    next[t] = plus(&next[t], &conv(column, incoming))
                }
            }
            carry = next
        }
        conv(&pair, &carry[0])
    }
}
