//! Canonical messages and Fiat–Shamir challenges. A fixed public shape
//! determines every length. A verifier consumes exactly one proof per step.
use super::*;
use sha3::{
    digest::{ExtendableOutput, Update, XofReader},
    Shake256,
};

fn uniform(reader: &mut impl XofReader) -> u32 {
    loop {
        let mut bytes = [0; 4];
        reader.read(&mut bytes);
        let word = u32::from_le_bytes(bytes);
        if word < MODULUS {
            return word;
        }
    }
}

pub fn matrix(seed: &[u8; 32], size: usize) -> [V; RANK] {
    let mut x = Shake256::default();
    x.update(b"algebraic-folding/commitment/v1");
    x.update(seed);
    let mut reader = x.finalize_xof();
    // Interleave columns so every witness uses the same prefix of the extended key.
    let mut rows = std::array::from_fn(|_| Vec::with_capacity(size));
    for _ in 0..size {
        for row in &mut rows {
            row.push(Ring(std::array::from_fn(|_| uniform(&mut reader))))
        }
    }
    rows
}

pub struct Wire {
    pub proving: bool,
    tr: Shake256,
    buf: Vec<u8>,
    pos: usize,
}
impl Wire {
    pub fn new(
        protocol: &Protocol,
        state: &Accumulator,
        public: &[Commitment],
        proof: Option<&[u8]>,
    ) -> Self {
        let mut tr = Shake256::default();
        tr.update(b"algebraic-folding/step/v1");
        tr.update(&protocol.id);
        tr.update(&state.depth.to_le_bytes());
        let mut io = Self {
            tr,
            proving: proof.is_none(),
            buf: proof.unwrap_or_default().to_vec(),
            pos: 0,
        };
        io.bind(&state.cm);
        io.bind(&state.beta);
        io.bind(&[state.e]);
        io.bind(&state.side.cm);
        for a in state.side.point.iter().chain(&state.side.value) {
            io.tr.update(&a.0.to_le_bytes());
            io.tr.update(&a.1.to_le_bytes());
        }
        for c in public {
            io.bind(c)
        }
        io
    }
    pub fn finish(self) -> Result<Vec<u8>> {
        if self.pos != self.buf.len() {
            return Err(Error::Encoding);
        }
        Ok(self.buf)
    }
    fn bind(&mut self, v: &[R]) {
        for r in v {
            for c in r.0 {
                self.tr.update(&c.to_le_bytes())
            }
        }
    }
    fn word(&mut self, x: u32) -> Result<u32> {
        if self.proving {
            self.buf.extend_from_slice(&x.to_le_bytes())
        }
        let b = self
            .buf
            .get(self.pos..self.pos + 4)
            .ok_or(Error::Encoding)?;
        let value = u32::from_le_bytes(b.try_into().unwrap());
        if value >= MODULUS {
            return Err(Error::Encoding);
        }
        self.tr.update(b);
        self.pos += 4;
        Ok(value)
    }
    pub fn rings(&mut self, values: &[R], count: usize) -> Result<V> {
        if self.proving {
            assert_eq!(values.len(), count)
        }
        let mut output = vec![R::ZERO; count];
        for (i, r) in output.iter_mut().enumerate() {
            for j in 0..N {
                r.0[j] = self.word(if self.proving { values[i].0[j] } else { 0 })?;
            }
        }
        Ok(output)
    }
    pub fn ring(&mut self, a: &R) -> Result<R> {
        Ok(self.rings(&[*a], 1)?[0])
    }
    pub fn fields<const L: usize>(&mut self, msg: &[E; L]) -> Result<[E; L]> {
        let mut out = [ZERO; L];
        for (x, v) in out.iter_mut().zip(msg) {
            *x = E(self.word(v.0)?, self.word(v.1)?)
        }
        Ok(out)
    }
    pub fn ext(&mut self, a: &Ext) -> Result<Ext> {
        self.fields(a)
    }
    fn draw(&mut self, domain: u8, count: usize) -> impl XofReader {
        self.tr.update(&[domain]);
        self.tr.update(&(count as u64).to_le_bytes());
        self.tr.clone().finalize_xof()
    }
    pub fn random(&mut self, n: usize) -> Vec<E> {
        let mut reader = self.draw(1, n);
        (0..n)
            .map(|_| E(uniform(&mut reader), uniform(&mut reader)))
            .collect()
    }
    // Uniform over ±a X^j for 1 <= a <= 16 and 0 <= j < 16.
    pub fn short(&mut self) -> R {
        let mut b = [0; 2];
        self.draw(2, 1).read(&mut b);
        let mut a = [0; N];
        a[usize::from(b[0] & 15)] =
            (1 + i64::from(b[1] & 15)) * if b[0] & 16 == 0 { 1 } else { -1 };
        R::from_signed(a)
    }
}
