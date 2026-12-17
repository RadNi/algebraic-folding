# Committed quotients on SHA-256

[Quotient opening paper](../quotient-opening.pdf) · [Medians](medians.csv) · [All lattice timings](results.csv) · [Accordion timings](accordion.csv)

This is a working arithmetic reference with an explicit final opening. **Do not use it for security or privacy.** The ring, matrix rank and challenge set are small. The Fiat–Shamir transcript is experimental. The proof reveals both final witnesses. The measurements say nothing about speed at equal security.

## What was measured

We ran the [Accordion benchmark](https://github.com/davidbalbas/midnight-zk/blob/d21b4ff2db932e9290778c7fabd40ff72a3adb5f/aggregation/examples/accordion_bench.rs) for the [paper](https://eprint.iacr.org/2026/2160). Each statement has a 24-byte secret and a 32-byte public SHA-256 digest. The upstream input hook recorded the random pairs before proving. The optional quotient experiments were disabled. Two C++ variants replay the same pairs from batches.txt. The native circuit uses quadratic bit constraints. The upstream circuit uses Plonkish gates, lookups and KZG.

The prover timer includes SHA witness construction, commitments, folding, bootstrap, the full range proof, all transcript hashes, proof serialization and the final witness encoding. The verifier reconstructs its state from the ordered digest list, public parameters, mode and proof bytes. It checks both final witnesses, including their norms, commitments, weighted residual and side evaluation. Setup, sample generation, file I/O and transport are excluded. The two calls run in one process with a shared read-only key and circuit shape. Accordion formats inputs before its timed span. Its verifier checks the final pairing. Both report proof bytes without public digests or keys. All times are elapsed milliseconds. Small phase timings include timer overhead and must be interpreted with care.

Rep 0 is a warm-up at each size. The medians use reps 1–3. The 64-input medians follow.

| Mode | Bytes | Prover ms | Verifier ms |
|---|---:|---:|---:|
| Explicit control | 5,189,120 | 2,216.020 | 18.341 |
| Committed quotient | 5,188,352 | 2,226.998 | 18.323 |
| Accordion | 55,008 | 5,662.155 | 107.329 |

The explicit control uses the same native circuit and decider. It sends all ten quadratic quotient entries and omits the quotient table from the range proof. Both lattice variants use explicit bootstrap quotients. The sumcheck needs 21 rounds and four transmitted scalars per round. The merged path saves 48 bytes per cycle. Its total byte count for depth D is

    1712 D + 180224 + 262144 ceil(log2(2 × 11420 D + 1))

For the explicit control replace 1712 with 1760 and 11420 with 11416. The main and side openings alone take 5,160,960 bytes at depth 16.

## Reproduce

Use Apple Clang with C++20 on Apple Silicon, macOS CommonCrypto and Python 3.9 or later. From this folder run the following to validate the recorded data. The second command rebuilds the lattice executable and replaces results.csv and medians.csv.

    python3 validate.py
    sh run.sh

The test mode flips a byte at each nonempty protocol phase, changes a public digest, adds a trailing byte and truncates the proof. Four-input tests rejected 13 changes in each mode. An additional two-cycle run with AddressSanitizer and UndefinedBehaviorSanitizer rejected 21 changes per mode. To repeat it, use a temporary directory.

    tmp=$(mktemp -d)
    clang++ -std=c++20 -O1 -Wall -Wextra -fsanitize=address,undefined main.cpp -o "$tmp/check"
    { echo '8 0'; sed -n '2,5p;7,10p' batches.txt; } > "$tmp/eight"
    "$tmp/check" "$tmp/eight" merged test
    "$tmp/check" "$tmp/eight" direct test

To rerun Accordion, use a fresh checkout of [revision d21b4ff](https://github.com/davidbalbas/midnight-zk/tree/d21b4ff2db932e9290778c7fabd40ff72a3adb5f) and set UPSTREAM to that directory. The hook modifies the checkout. New upstream samples replace batches.txt and accordion.csv. Rerun the lattice measurements on the new samples.

    tmp=$(mktemp -d)
    python3 ../bench/sha-tables/install_control.py "$UPSTREAM"
    (cd "$UPSTREAM" && cargo +1.90.0 build --release -p midnight-aggregation --example accordion_bench)
    unset KRS_BENCH KRS_REFERENCE KRS_WIDE_EVAL KRS_CHECK_REFERENCE
    KRS_PREIMAGES="$tmp/inputs" RAYON_NUM_THREADS=1 "$UPSTREAM/target/release/examples/accordion_bench" sha 4 accordion:4 accordion:8 accordion:16 accordion:32 accordion:64 > "$tmp/accordion.log" 2>&1
    python3 capture.py "$tmp/accordion.log" "$tmp/inputs"
    sh run.sh

## Source guide

- [main.cpp](main.cpp) runs one protocol with separate prover and verifier branches. It also records phase costs.
- [field.hpp](field.hpp) implements the negacyclic ring, short challenges, linear commitment, transcript and bounded encoding.
- [circuit.hpp](circuit.hpp) adapts the existing native SHA circuit and records its public wire indices.
- [fold.hpp](fold.hpp) constructs residuals and quotients, encodes digits and runs the two-digit bootstrap.
- [range.hpp](range.hpp) checks the projected correction, padding and digit constraints. It adds the openings and reduces the line. Degree two has no exponent bits, so the public evaluator uses a pair prefix and a digit factor.
- [capture.py](capture.py), [report.py](report.py) and [validate.py](validate.py) process the recorded input pairs, timings and byte counts.
