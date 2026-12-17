# Algebraic folding

This Rust crate implements [folding with committed quotient openings](paper/quotient-opening.pdf). The prover commits to the quotient coefficients in balanced ternary before the verifier samples the folding point. It then sends one correction. A batched sumcheck checks the correction and the digit bounds together.

## Run the example

```sh
cargo test --locked
cargo run --locked --release --example fold
```

The [example](examples/fold.rs) folds two fresh witnesses per iteration for the relation $w_0w_1=w_2$. It verifies two iterations and checks the final main and side openings.

## Use the protocol

1. Create a [Protocol](src/lib.rs) with the arity, witness width, ordered constraint rows and public seed. A term is an integer coefficient and a list of witness indices to multiply. For example, `vec![(1, vec![0, 1]), (-1, vec![2])]` encodes the example row.
2. Call `start` to obtain the initial public accumulator and private opening.
3. Call `prove` with the current state, opening and fresh ternary witnesses. Keep the new opening private until the final check.
4. Call `verify` with the previous public accumulator, the expected fresh input commitments and the proof bytes. Use the returned accumulator for the next iteration.
5. Call `decide` to check the two final openings against that accumulator.

The [fold and bootstrap](src/fold.rs) use the [quotient constructor and compact evaluator](src/quotient.rs). The [range proof](src/range.rs) updates the side accumulator. The [transcript](src/wire.rs) uses SHAKE256 and canonical little-endian residues.

## Research parameters

The implementation supports 2–4 fresh witnesses, relation degrees 2–6, and power-of-two witness widths and row counts. Each row must vanish on the zero witness. The padded domain is limited to $2^{21}$ ring elements. Large domains can require several GiB of memory.

The ring is $\mathbb F_q[X]/(X^{16}+1)$ with $q=3{,}221{,}225{,}473$. The commitment rank is two. The sumcheck uses a quadratic extension of the same base field. Short challenges are signed monomials with magnitude 1–16. The implementation stops before the accumulated norm bound reaches half the modulus.

These parameters are for experiments. The final check reveals the accumulated witnesses. This implementation has no production security or zero-knowledge claim.
