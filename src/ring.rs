//! Negacyclic arithmetic for the fixed reference parameters.
use super::*;
pub const MODULUS: u32 = 3_221_225_473;
pub(crate) struct Prime;
pub(crate) const Q: Prime = Prime;
impl Prime {
    pub fn add(&self, a: u32, b: u32) -> u32 {
        ((a as u64 + b as u64) % MODULUS as u64) as u32
    }
    pub fn sub(&self, a: u32, b: u32) -> u32 {
        if a >= b {
            a - b
        } else {
            MODULUS - (b - a)
        }
    }
    pub fn mul(&self, a: u32, b: u32) -> u32 {
        (a as u64 * b as u64 % MODULUS as u64) as u32
    }
    pub fn pow(&self, mut a: u32, mut b: u32) -> u32 {
        let mut v = 1;
        while b != 0 {
            if b & 1 != 0 {
                v = self.mul(v, a)
            }
            a = self.mul(a, a);
            b >>= 1
        }
        v
    }
    pub fn inv(&self, x: u32) -> u32 {
        assert_ne!(x, 0);
        self.pow(x, MODULUS - 2)
    }
}
/// An element of F_q[X]/(X^16 + 1), in increasing degree order.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Ring(pub(crate) [u32; N]);
impl Ring {
    pub const ZERO: Self = Self([0; N]);
    pub fn constant(n: i64) -> Self {
        let mut a = Self::ZERO;
        a.0[0] = residue(n);
        a
    }
    pub fn from_signed(coeff: [i64; N]) -> Self {
        Self(coeff.map(residue))
    }
    pub fn coefficients(&self) -> &[u32; N] {
        &self.0
    }
    pub(crate) fn scale(self, n: i64) -> Self {
        let c = residue(n);
        Self(self.0.map(|v| Q.mul(v, c)))
    }
    pub(crate) fn is_zero(&self) -> bool {
        *self == Self::ZERO
    }
    pub(crate) fn bounded(&self, bound: i64) -> bool {
        self.0.iter().all(|&x| centered(x).abs() <= bound)
    }
}
fn residue(n: i64) -> u32 {
    n.rem_euclid(MODULUS as i64) as u32
}
pub(crate) fn add(a: &R, b: &R) -> R {
    Ring(std::array::from_fn(|i| Q.add(a.0[i], b.0[i])))
}
pub(crate) fn sub(a: &R, b: &R) -> R {
    Ring(std::array::from_fn(|i| Q.sub(a.0[i], b.0[i])))
}
pub(crate) fn mul(a: &R, b: &R) -> R {
    let mut out = R::ZERO;
    for (i, &x) in a.0.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.0.iter().enumerate() {
            let c = Q.mul(x, y);
            if i + j < N {
                out.0[i + j] = Q.add(out.0[i + j], c)
            } else {
                out.0[i + j - N] = Q.sub(out.0[i + j - N], c)
            }
        }
    }
    out
}
