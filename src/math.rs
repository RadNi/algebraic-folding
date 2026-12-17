use super::*;
use std::ops::{Add, AddAssign, Mul, Sub};

pub const N: usize = 16;
pub const ZERO: E = E(0, 0);
pub const ONE: E = E(1, 0);
// F_q[T]/(T^2-5). 5 is a quadratic nonresidue for Q_32.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct E(pub u32, pub u32);
impl Add for E {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        E(Q.add(self.0, b.0), Q.add(self.1, b.1))
    }
}
impl AddAssign for E {
    fn add_assign(&mut self, b: Self) {
        *self = *self + b
    }
}
impl Sub for E {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        E(Q.sub(self.0, b.0), Q.sub(self.1, b.1))
    }
}
impl Mul for E {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        E(
            Q.add(Q.mul(self.0, b.0), Q.mul(5, Q.mul(self.1, b.1))),
            Q.add(Q.mul(self.1, b.0), Q.mul(self.0, b.1)),
        )
    }
}
impl E {
    pub fn scale(self, b: u32) -> E {
        E(Q.mul(self.0, b), Q.mul(self.1, b))
    }
    pub fn lerp(self, b: E, t: E) -> E {
        self + (b - self) * t
    }
}
pub fn dot(x: &[E], y: &[E]) -> E {
    assert_eq!(x.len(), y.len());
    x.iter().zip(y).fold(ZERO, |a, (&b, &c)| a + b * c)
}
pub fn log(n: usize) -> usize {
    n.next_power_of_two().ilog2() as usize
}
pub fn eq(r: &[E]) -> Vec<E> {
    let mut v = vec![ONE];
    for &t in r {
        let n = v.len();
        v.resize(n * 2, ZERO);
        for i in 0..n {
            v[i + n] = v[i] * t;
            v[i] = v[i] - v[i + n]
        }
    }
    v
}
pub fn equality(x: &[E], y: &[E]) -> E {
    assert_eq!(x.len(), y.len());
    x.iter()
        .zip(y)
        .fold(ONE, |a, (&x, &y)| a * ((ONE - x) * (ONE - y) + x * y))
}
pub fn interpolate(values: &[E], x: E) -> E {
    let mut z = ZERO;
    for (i, &y) in values.iter().enumerate() {
        let mut denom = 1;
        let mut v = y;
        for j in 0..values.len() {
            if j != i {
                v = v * (x - E(j as u32, 0));
                denom = Q.mul(denom, Q.sub(i as u32, j as u32));
            }
        }
        z += v.scale(Q.inv(denom));
    }
    z
}
pub type Ext = [E; N];
pub const EMPTY: Ext = [ZERO; N];
pub fn plus(a: &Ext, b: &Ext) -> Ext {
    std::array::from_fn(|i| a[i] + b[i])
}
pub fn times(a: &Ext, t: E) -> Ext {
    std::array::from_fn(|i| a[i] * t)
}
pub fn lift(a: &R) -> Ext {
    std::array::from_fn(|i| E(a.0[i], 0))
}
pub fn conv(a: &Ext, b: &Ext) -> Ext {
    let mut v = EMPTY;
    for i in 0..N {
        for j in 0..N {
            if i + j < N {
                v[i + j] += a[i] * b[j]
            } else {
                v[i + j - N] = v[i + j - N] - a[i] * b[j]
            }
        }
    }
    v
}
pub fn eval_at(table: &[R], weights: &[E]) -> Ext {
    assert!(table.len() <= weights.len());
    let mut z = EMPTY;
    for (a, &w) in table.iter().zip(weights) {
        if !a.is_zero() {
            for (x, &c) in z.iter_mut().zip(a.coefficients()) {
                *x += w.scale(c)
            }
        }
    }
    z
}
pub fn centered(c: u32) -> i64 {
    if c > MODULUS / 2 {
        c as i64 - MODULUS as i64
    } else {
        c as i64
    }
}
pub fn axpy(v: &mut [R], t: &R, b: &[R]) {
    assert!(v.len() >= b.len());
    for (x, y) in v.iter_mut().zip(b) {
        if !y.is_zero() {
            *x = add(x, &mul(t, y));
        }
    }
}
pub fn lagrange(y: &[R]) -> V {
    let mut a = vec![y[0]];
    for j in 1..y.len() {
        a.push(sub(&y[j], &y[j - 1]));
    }
    a.push(sub(&R::constant(1), y.last().unwrap()));
    a
}
pub fn combine(y: &[R], tables: &[V]) -> V {
    let mut out = vec![R::ZERO; tables[0].len()];
    for (w, v) in lagrange(y).iter().zip(tables) {
        axpy(&mut out, w, v)
    }
    out
}
pub fn gamma(k: usize) -> i64 {
    T * (G + 2 * k as i64)
}
pub const T: i64 = N as i64;
pub const BASE: i64 = 1024;
pub const G: i64 = 3 * T * (BASE - 1);
pub const J: usize = 20;
pub fn limbs(bound: i64) -> Vec<i64> {
    let mut g = vec![];
    let mut w = 1;
    let mut left = bound;
    while left > w {
        g.push(w);
        left -= w;
        w *= 3
    }
    g.push(left);
    g
}
// Greedily choose the last digit, then use ordinary balanced ternary.
pub fn decompose(w: &[R], weights: &[i64]) -> V {
    let mut rows = vec![vec![[0i64; N]; w.len()]; weights.len()];
    for (i, r) in w.iter().enumerate() {
        for (c, &v) in r.coefficients().iter().enumerate() {
            let mut x = centered(v);
            for (l, &g) in weights.iter().enumerate().rev() {
                let d = if x.abs() > (3i64.pow(l as u32) - 1) / 2 {
                    x.signum()
                } else {
                    0
                };
                rows[l][i][c] = d;
                x -= g * d;
            }
            assert_eq!(x, 0);
        }
    }
    rows.iter().flatten().map(|r| R::from_signed(*r)).collect()
}
