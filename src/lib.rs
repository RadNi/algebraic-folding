//! Research implementation of algebraic folding with explicit or committed quotients.
//! The small parameters and explicit final openings are for experiments only.
#![forbid(unsafe_code)]
mod fold;
mod math;
mod quotient;
mod range;
mod ring;
mod wire;

use math::*;
use quotient::Layout;
use ring::{add, mul, sub, Q};
use sha3::{
    digest::{ExtendableOutput, Update, XofReader},
    Shake256,
};
use wire::Wire;

pub use math::N;
pub use ring::{Ring, MODULUS};
type R = Ring;
type V = Vec<Ring>;
pub const RANK: usize = 2;
pub type Commitment = [Ring; RANK];
/// A sum of terms. Each term is an integer coefficient and a product of
/// witness slots. Repeated indices denote powers. Rows must vanish at zero.
pub type Row = Vec<(i64, Vec<usize>)>;
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub enum Error {
    Parameters,
    Witness,
    Statement,
    Encoding,
    Sumcheck,
    Line,
    Opening,
    Depth,
}
pub type Result<T> = std::result::Result<T, Error>;

/// Private prover data. The final check requires both witness tables.
#[derive(Clone)]
pub struct Opening {
    main: V,
    table: V,
}

/// Public running claims. No witness data is needed to verify a step.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Accumulator {
    id: [u8; 32],
    depth: u64,
    cm: V,
    beta: V,
    e: R,
    side: range::Side,
}
impl Accumulator {
    pub fn depth(&self) -> u64 {
        self.depth
    }
}

pub struct Step {
    pub commitments: Vec<Commitment>,
    pub proof: Vec<u8>,
    pub accumulator: Accumulator,
    pub opening: Opening,
}

/// Public wire format. Choose once, before setup and before seeing any witness.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum Mode {
    Dense = 0,
    Sparse = 1,
    RegularCommitted = 2,
    SparseCommitted = 3,
    /// Use the committed form only if the digit table fits the existing
    /// domain and the quotient messages shrink. Experimental parameters only.
    Hybrid = 4,
}
impl Mode {
    fn committed(self) -> bool {
        matches!(self, Self::RegularCommitted | Self::SparseCommitted)
    }
    fn sparse(self) -> bool {
        matches!(self, Self::Sparse | Self::SparseCommitted)
    }
}
/// Both bootstrap formats send coefficients before the bootstrap challenge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum Bootstrap {
    Dense,
    Sparse,
}

/// Fixed relation and public commitment parameters.
pub struct Protocol {
    mode: Mode,
    k: usize,
    m: usize,
    size: usize,
    rows: Vec<Row>,
    id: [u8; 32],
    matrix: [V; RANK],
    layout: Layout,
    boot: Layout,
}
impl Protocol {
    /// The arity is 2..=4. Witness width and row count must be powers of two.
    /// Use the same public seed and ordered rows on both sides.
    pub fn new(k: usize, m: usize, rows: Vec<Row>, seed: [u8; 32]) -> Result<Self> {
        Self::with_mode(k, m, rows, seed, Mode::SparseCommitted)
    }
    /// Compare main-fold encodings at a common sparse bootstrap.
    pub fn with_mode(
        k: usize,
        m: usize,
        rows: Vec<Row>,
        seed: [u8; 32],
        mode: Mode,
    ) -> Result<Self> {
        Self::with_encodings(k, m, rows, seed, mode, Bootstrap::Sparse)
    }
    pub fn with_encodings(
        k: usize,
        m: usize,
        rows: Vec<Row>,
        seed: [u8; 32],
        mode: Mode,
        bootstrap: Bootstrap,
    ) -> Result<Self> {
        let d = rows
            .iter()
            .flatten()
            .map(|(_, v)| v.len())
            .max()
            .unwrap_or(0);
        if !(2..=4).contains(&k)
            || !(2..=6).contains(&d)
            || !m.is_power_of_two()
            || !rows.len().is_power_of_two()
            || rows
                .iter()
                .flatten()
                .any(|(_, a)| a.is_empty() || a.iter().any(|&i| i >= m))
        {
            return Err(Error::Parameters);
        }

        let limbs = limbs(G).len() + limbs(gamma(k)).len();
        let size = m
            .checked_mul(limbs)
            .and_then(usize::checked_next_power_of_two)
            .ok_or(Error::Parameters)?;
        let (mode, layout) = if mode == Mode::Hybrid {
            let explicit = Layout::new(k, d, Mode::Sparse);
            let compact = Layout::new(k, d, Mode::SparseCommitted);
            if compact.size <= size && explicit.slots.len() > Self::COMMITTED_ELEMENTS {
                (Mode::SparseCommitted, compact)
            } else {
                (Mode::Sparse, explicit)
            }
        } else {
            (mode, Layout::new(k, d, mode))
        };
        let size = size.max(layout.size);
        if size > 1 << 21 {
            return Err(Error::Parameters);
        }
        // Bind the complete ordered relation and key to the transcript.
        let mut hash = Shake256::default();
        hash.update(b"algebraic-folding/parameters/v2");
        hash.update(&[mode as u8, bootstrap as u8]);
        hash.update(&seed);
        for n in [k, m, rows.len(), N, RANK, size] {
            hash.update(&(n as u64).to_le_bytes())
        }
        for row in &rows {
            hash.update(&(row.len() as u64).to_le_bytes());
            for (c, indices) in row {
                hash.update(&c.to_le_bytes());
                hash.update(&(indices.len() as u64).to_le_bytes());
                for &i in indices {
                    hash.update(&(i as u64).to_le_bytes())
                }
            }
        }
        let mut id = [0; 32];
        hash.finalize_xof().read(&mut id);
        Ok(Self {
            mode,
            k,
            m,
            size,
            rows,
            id,
            matrix: wire::matrix(&seed, size),
            layout,
            boot: Layout::new(
                2,
                d,
                if bootstrap == Bootstrap::Sparse {
                    Mode::Sparse
                } else {
                    Mode::Dense
                },
            ),
        })
    }
    /// Start with the all-zero witness and an empty side claim.
    pub fn start(&self) -> (Accumulator, Opening) {
        let acc = Accumulator {
            id: self.id,
            depth: 0,
            cm: vec![R::ZERO; RANK],
            beta: vec![R::ZERO; log(self.rows.len())],
            e: R::ZERO,
            side: range::Side {
                cm: vec![R::ZERO; RANK],
                point: vec![ZERO; log(self.size)],
                value: EMPTY,
            },
        };
        (
            acc,
            Opening {
                main: vec![R::ZERO; self.m],
                table: vec![R::ZERO; self.size],
            },
        )
    }
    fn commit(&self, w: &[R]) -> Commitment {
        assert!(w.len() <= self.size);
        std::array::from_fn(|r| {
            self.matrix[r]
                .iter()
                .zip(w)
                .filter(|(_, b)| !b.is_zero())
                .fold(R::ZERO, |acc, (a, b)| add(&acc, &mul(a, b)))
        })
    }
    /// Public input commitment to a fresh ternary witness.
    pub fn commit_witness(&self, w: &[Ring]) -> Result<Commitment> {
        if w.len() != self.m || w.iter().any(|x| !x.bounded(1)) {
            return Err(Error::Witness);
        }
        Ok(self.commit(w))
    }
    fn side_bound(&self, depth: u64) -> i64 {
        depth as i64
            * T
            * (G + gamma(self.k) + self.k as i64 + 1 + i64::from(self.mode.committed()))
    }
    fn validate(&self, acc: &Accumulator) -> Result<()> {
        if acc.id != self.id {
            return Err(Error::Statement);
        }
        if self.side_bound(acc.depth + 1) >= MODULUS as i64 / 2 {
            return Err(Error::Depth);
        }
        Ok(())
    }
    /// Produce one fold and its deferred range-proof claims.
    pub fn prove(&self, acc: &Accumulator, opening: &Opening, fresh: &[Vec<Ring>]) -> Result<Step> {
        self.validate(acc)?;
        if fresh.len() != self.k || opening.main.len() != self.m || opening.table.len() != self.size
        {
            return Err(Error::Witness);
        }
        let commitments = fresh
            .iter()
            .map(|v| self.commit_witness(v))
            .collect::<Result<Vec<_>>>()?;
        let mut io = Wire::new(self, acc, &commitments, None);
        let mut accumulator = acc.clone();
        let mut opening = opening.clone();
        self.fold(&mut io, &mut accumulator, &mut opening, fresh, &commitments)?;
        Ok(Step {
            proof: io.finish()?,
            commitments,
            accumulator,
            opening,
        })
    }
    // Commitment, correction, and two evaluations over the quadratic extension.
    const COMMITTED_ELEMENTS: usize = RANK + 1 + 2 * 2;
    /// Resolved format. Hybrid and its chosen format share a transcript.
    pub fn mode(&self) -> Mode {
        self.mode
    }
    /// Padded range-proof domain in ring elements.
    pub fn domain_size(&self) -> usize {
        self.size
    }
    /// Main quotient traffic including any two extension-ring evaluations.
    pub fn quotient_elements(&self) -> usize {
        if self.mode.committed() {
            Self::COMMITTED_ELEMENTS
        } else {
            self.layout.slots.len()
        }
    }
    pub fn bootstrap_elements(&self) -> usize {
        self.boot.slots.len()
    }
    /// Canonical byte length, excluding fresh input commitments and the terminal opening.
    pub fn proof_size(&self) -> usize {
        let p = log(self.size);
        let fold = log(self.rows.len()) + self.quotient_elements();
        let bootstrap = RANK + 1 + self.boot.slots.len();
        // The two Q evaluations are already counted in quotient_elements().
        let evaluations = 2 * (self.k + 3) + 1;
        let line = p + 1;
        let sumcheck = (p + log(N)) * 4;
        (fold + bootstrap + RANK) * 4 * N + ((evaluations + line) * N + sumcheck) * 8
    }

    /// Check a step from public data alone. Pass the expected input commitments.
    pub fn verify(
        &self,
        acc: &Accumulator,
        public: &[Commitment],
        proof: &[u8],
    ) -> Result<Accumulator> {
        self.validate(acc)?;
        if public.len() != self.k {
            return Err(Error::Statement);
        }
        if proof.len() != self.proof_size() {
            return Err(Error::Encoding);
        }
        let mut next = acc.clone();
        let mut io = Wire::new(self, acc, public, Some(proof));
        let mut empty = Opening {
            main: vec![],
            table: vec![],
        };
        self.fold(&mut io, &mut next, &mut empty, &[], public)?;
        io.finish()?;
        Ok(next)
    }
    /// Verify the final opening directly. This reveals the accumulated witnesses.
    pub fn decide(&self, acc: &Accumulator, opening: &Opening) -> Result<()> {
        let bound = self.side_bound(acc.depth);
        if acc.id != self.id
            || opening.main.len() != self.m
            || opening.table.len() != self.size
            || opening.main.iter().any(|v| !v.bounded(G))
            || opening.table.iter().any(|v| !v.bounded(bound))
            || self.commit(&opening.main) != acc.cm.as_slice()
            || self.commit(&opening.table) != acc.side.cm.as_slice()
            || self.residual(&acc.beta, &opening.main) != acc.e
            || eval_at(&opening.table, &eq(&acc.side.point)) != acc.side.value
        {
            return Err(Error::Opening);
        }
        Ok(())
    }
}

// Entry i is the product of beta[j] over the set bits of i.
fn row_weights(beta: &[R]) -> V {
    let mut weights = vec![R::constant(1)];
    for b in beta {
        let n = weights.len();
        for i in 0..n {
            weights.push(mul(&weights[i], b))
        }
    }
    weights
}
#[cfg(test)]
mod tests;
