# Algebraic folding

[Short paper (4 pages)](paper/quotient-opening-short.pdf) · [Full paper](paper/quotient-opening.pdf) · [LaTeX source](paper/quotient-opening.tex) · [Measurements](paper/bench/README.md) · [Rust example](examples/fold.rs)

The prover expands the constraints on the affine witness path and constructs the quotient coefficients directly. It can send those coefficients or commit to their balanced ternary digits. The verifier checks a committed correction in the batched range proof and carries the opening in the side accumulator.

## Which coefficients are needed?

For each monomial of degree at least two, take the smallest and largest variable indices `r,s`, counting repetitions. Use

$$cY_rY_s M = cY_r M - cM Y_r(1-Y_s).$$

Add the negative coefficient of the remaining monomial to the quotient for that pair. Continue on the lower-degree term. Every variable in the remaining monomial lies between the two endpoints. The rule fixes the support before the prover sees the witnesses. Each admissible coefficient has a place even when its value is zero.

With four fresh witnesses and degree four, this leaves 65 of 150 positions. For each monomial of degree 2 through $d$, removing the two extreme occurrences gives exactly one admissible position. Adding them back is the inverse.

| Main quotient format | Ring elements per fold | Three witnesses, degree five | Four witnesses, degree four |
|---|---|---:|---:|
| Dense list | $\binom{k+1}{2}\binom{k+d-2}{k}$ | 120 | 150 |
| Sparse list | $\binom{k+d}{d}-k-1$ | 52 | 65 |
| Either commitment | $\kappa+1+2u$ | 59 | 59 |

These are **main quotient messages only**, with rank 54, extension degree two and a common range-proof domain. In the degree-five example from [ProtogaLattice, December 11 revision, Table 3](https://eprint.iacr.org/2026/1317), the sparse list saves 56.7% against dense transmission. The commitment saves 50.8%. The four-witness column illustrates the cost formula. The rank and modulus of the three-witness example do not carry over under its Corollary 2. See Section 5 of the paper.

The two-variable bootstrap can also send a sparse list. At degree five it sends 18 coefficients instead of 30. This saving is separate from the main fold.

## Run

```sh
cargo test --locked --release
cargo run --locked --release --example fold
python3 paper/bench/compare.py > /tmp/folding-formats.csv
```

The [comparison driver](paper/bench/compare.py) runs 40 configurations and checks the sizes independently. The largest regular domain has $2^{21}$ ring slots. Allow several GiB of memory. See the [recorded results](paper/bench/formats.csv).

## Choose a format before proving

```rust
use algebraic_folding::{Mode, Protocol};
let rows = vec![vec![(1, vec![0, 1]), (-1, vec![2])]];
let protocol = Protocol::with_mode(2, 4, rows, [7; 32], Mode::Hybrid).unwrap();
```

| Mode | Prover message before the fold challenge | Verifier |
|---|---|---|
| `Dense` | Every degree-bounded position, including structural zeros | Checks excluded positions and computes the correction |
| `Sparse` | Every admissible position in lexicographic order | Computes the same correction |
| `RegularCommitted` | Commitment on the original pair and exponent grid | Uses the binary carry evaluator |
| `SparseCommitted` | Commitment on sorted multisets | Uses the compact evaluator, or the regular pairs at degree two |
| `Hybrid` | Resolves to a sparse list or a compact commitment | Uses a commitment only when it fits the original witness domain and saves quotient elements |

`Protocol::new` selects `SparseCommitted`. All modes use a sparse bootstrap by default. Use `Protocol::with_encodings` with `Bootstrap::Dense` for a dense control. The public parameter digest binds the resolved format, bootstrap, domain, seed and ordered rows. Earlier transcripts are incompatible. The selector compares communication at the experimental parameters. It does not select security parameters.

For the compact commitment, insert both endpoints into the sorted multiset of variables. If occurrence $t$ has index $i_t$, set bit $i_t+t$ of a $k+d-1$ bit word, starting at zero. Low bits select a ternary digit. A dynamic program tracks how many ones have appeared and substitutes $1-y_i$ for the final factor. This costs $O(d(k+d))$ extension-ring operations and $O(d)$ working ring elements. Unused words have zero public weight. The digit table can shrink without changing the padded range domain when the witness limbs dominate it.

## Use the protocol

1. Set the arity, witness width, ordered constraint rows and public seed. Each term gives an integer coefficient and a list of witness indices to multiply. Each row must vanish on the zero witness.
2. Call `start` for the public accumulator and its private opening.
3. Call `prove` with the state, opening and fresh ternary witnesses. Keep the new opening private until the final decision.
4. Call `verify` with the old state, expected input commitments and proof bytes. Use the returned state for the next iteration.
5. Call `decide` to check the final main and side openings.

The [fold and bootstrap](src/fold.rs) use the [quotient constructor and weight evaluators](src/quotient.rs). The [range proof](src/range.rs) updates the side accumulator. The [transcript](src/wire.rs) uses SHAKE256 and canonical little-endian residues.

## Research parameters

The Rust code accepts 2–4 fresh witnesses, degrees 2–6 and power-of-two witness widths and row counts. It uses $\mathbb F_q[X]/(X^{16}+1)$ with $q=3{,}221{,}225{,}473$, rank two and extension degree two. The committed format therefore costs **seven** base-ring elements for the main quotient. Short challenges are signed monomials of magnitude 1–16. The implementation stops before the accumulated norm bound reaches half the modulus.

These parameters serve experiments. The final check reveals the accumulated witnesses. The paper analyzes one public-coin cycle. It gives no production, zero-knowledge, arbitrary-depth extraction or Fiat–Shamir security guarantee for this implementation.
