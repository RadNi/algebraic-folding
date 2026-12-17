# Quotient opening benchmarks

## Rust fold formats

[Raw trials](formats.csv) · [Driver and byte checks](compare.py) · [Rust workload](../../examples/compare.rs)

Run `python3 paper/bench/compare.py > /tmp/formats.csv` from the repository root. The driver runs the release binary in a fresh process for each configuration. It checks the main coefficient count, bootstrap count, domain and byte length separately from the Rust serializer. On macOS it reads peak resident memory from `/usr/bin/time -l`. On Linux it uses GNU time if available. A missing memory measurement stays blank.

The table uses the median of five repetitions after one warm-up per process. Each repetition starts from the zero state with the same deterministic ternary witnesses. The two rows are $(w_i-w_1)(w_2-w_3)w_0^{d-2}$ for $i=0,4$. The witnesses alternate which factor vanishes. Increasing the width adds witness entries while keeping the relation fixed. All modes use sparse explicit bootstrap quotients. The Rust rank is two, so committed main quotient messages cost seven base-ring elements. The illustrative rank-54 comparison in the paper has different costs.

Prover time includes fresh commitment computation. Verifier time covers one public step with independently prepared inputs. Setup and final checks are outside these timers. Each trial checks the final openings. Proof bytes exclude public inputs and terminal openings. Peak RSS includes setup, warm-up and decisions. The domain counts padded ring slots. Hardware and software were Apple M4 Max, macOS 27.3, Rust 1.91.1, one worker.

| k | d | Width | Format | Domain | Proof bytes | Prove ms | Verify µs | Peak MiB |
|---:|---:|---:|---|---:|---:|---:|---:|---:|
| 3 | 5 | 8 | dense | 256 | 12,416 | 0.769 | 63.2 | 2.55 |
| 3 | 5 | 8 | sparse | 256 | 8,064 | 0.762 | 57.8 | 2.50 |
| 3 | 5 | 8 | regular | 32,768 | 6,304 | 10.890 | 95.5 | 21.56 |
| 3 | 5 | 8 | compact | 4,096 | 5,824 | 3.582 | 66.5 | 4.89 |
| 4 | 4 | 8 | dense | 256 | 14,208 | 0.903 | 74.3 | 2.55 |
| 4 | 4 | 8 | sparse | 256 | 8,768 | 0.854 | 64.6 | 2.48 |
| 4 | 4 | 8 | regular | 131,072 | 6,496 | 37.768 | 127.6 | 78.52 |
| 4 | 4 | 8 | compact | 4,096 | 5,696 | 4.379 | 69.3 | 4.86 |
| 4 | 6 | 8 | dense | 256 | 50,240 | 2.493 | 163.3 | 2.84 |
| 4 | 6 | 8 | sparse | 256 | 18,560 | 2.373 | 94.9 | 2.55 |
| 4 | 6 | 8 | regular | 2,097,152 | 7,968 | 600.600 | 170.8 | 2262.11 |
| 4 | 6 | 8 | compact | 16,384 | 6,848 | 17.758 | 84.2 | 12.12 |
| 3 | 5 | 1,024 | dense | 32,768 | 13,536 | 28.778 | 79.6 | 20.59 |
| 3 | 5 | 1,024 | sparse | 32,768 | 9,184 | 32.690 | 72.5 | 20.55 |
| 3 | 5 | 1,024 | regular | 32,768 | 6,304 | 40.758 | 102.8 | 30.14 |
| 3 | 5 | 1,024 | compact | 32,768 | 6,304 | 34.346 | 74.6 | 21.06 |
| 4 | 4 | 4,096 | dense | 131,072 | 15,648 | 140.175 | 97.8 | 97.98 |
| 4 | 4 | 4,096 | sparse | 131,072 | 10,208 | 134.715 | 87.5 | 97.98 |
| 4 | 4 | 4,096 | regular | 131,072 | 6,496 | 176.375 | 131.1 | 141.08 |
| 4 | 4 | 4,096 | compact | 131,072 | 6,496 | 147.846 | 86.4 | 97.97 |

The two explicit paths share the same padded domain. Their byte difference is 64 times the number of eliminated positions. At width 1,024 for three witnesses and degree five, the witness limbs set the domain for both commitments, which therefore have equal proof lengths. At width eight, the compact grid saves three address bits and 480 proof bytes. The 200 measured steps matched the independent size formula. These are repeated microbenchmarks on a two-row relation. They do not measure an equal-security deployment or the SHA-256 workload below.

## Earlier arithmetic and SHA-256 measurements

December 15, 2026. Apple M4 Max, 64 GiB RAM, macOS 26.5.2. The Accordion measurements use the authors’ SHA-256 prover and verifier. The lattice measurements isolate the quotient arithmetic from the note. Only the first workload proves SHA-256. The two tables therefore answer different questions.

The [SHA-256 quotient construction measurements](sha-tables/README.md) start from real witnesses and compare both table builders with Accordion on the same preimages.

## Accordion on SHA-256

Each batch proves knowledge of independent 24-byte preimages. The SHA-256 circuit has 8,192 rows and degree 5. Results are medians of three measured proofs per batch after a separate warm-up sweep. Setup took 1.05 s and is excluded. Rust 1.90.0, release mode, one Rayon worker. The upstream prover also uses parallel work outside this pool. The verifier checked each proof, including the final KZG pairing.

| Fresh inputs | Prover (s) | Verifier (ms) | Build quotient (ms) | Commit quotient (ms) | Trace and folding proof bytes | Peak RSS (MiB) |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.567 | 8.53 | 127.23 | 0.248 | 6,048 | 206.6 |
| 8 | 0.904 | 14.95 | 320.85 | 0.275 | 9,312 | 255.2 |
| 16 | 1.545 | 27.79 | 664.11 | 0.308 | 15,840 | 356.0 |
| 32 | 2.886 | 54.07 | 1400.00 | 0.453 | 28,896 | 392.5 |
| 64 | 5.577 | 104.29 | 2920.00 | 0.641 | 55,008 | 535.4 |

The upstream step 6 timer measures construction of the quotient from the witness traces. Step 7 includes KZG commitment, the transcript write, and challenge sampling. The prover includes the opening of this quotient in its final multi-opening proof. The timings do not isolate that opening. The proof byte column uses the executable’s definition, which includes per-instance trace proofs and excludes separately supplied public inputs. The paper’s Table 2 uses a different accounting convention. macOS reports the process RSS high-water mark, including setup and earlier batch sizes.

## Lattice quotient update

Each fold accepts four fresh witnesses. Both paths receive the same synthetic quotient coefficients and fold point. All 125 paired runs agreed on the sequence of corrections. Independent self-tests checked full ring values against direct evaluation, checked the public carry evaluator against dense multilinear evaluation, and detected an altered correction and an altered final table. The self-tests also passed with AddressSanitizer and UndefinedBehaviorSanitizer.

Each row covers sixteen folds. Timings are median totals in milliseconds over five seeds. Verifier totals include the final opening. Traffic is prover-to-verifier only, including the last opening.

| Degree | Valid / padded entries | Direct / deferred prover (ms) | Direct / deferred verifier (ms) | Direct / deferred traffic (KiB) | Direct / deferred peak RSS (MiB) |
|---:|---:|---:|---:|---:|---:|
| 2 | 10 / 16 | 0.002 / 0.126 | 0.015 / 0.033 | 40 / 50.5 | 1.5 / 1.7 |
| 3 | 50 / 256 | 0.004 / 1.524 | 0.049 / 0.085 | 200 / 92.5 | 1.5 / 2.0 |
| 4 | 150 / 4096 | 0.014 / 19.692 | 0.104 / 0.125 | 600 / 149.5 | 1.7 / 6.0 |
| 5 | 350 / 4096 | 0.034 / 19.601 | 0.202 / 0.137 | 1400 / 199.5 | 1.8 / 6.2 |
| 6 | 700 / 65536 | 0.053 / 286.921 | 0.362 / 0.217 | 2800 / 319 | 2.0 / 66.7 |

### Degree four as folds accumulate

| Folds | Fresh inputs | Direct / deferred traffic (KiB) | Direct / deferred verifier including final opening (ms) | Deferred prover (ms) |
|---:|---:|---:|---:|---:|
| 1 | 4 | 37.5 / 44.5 | 0.008 / 0.026 | 1.521 |
| 2 | 8 | 75 / 51.5 | 0.018 / 0.036 | 2.785 |
| 4 | 16 | 150 / 65.5 | 0.030 / 0.050 | 5.175 |
| 8 | 32 | 300 / 93.5 | 0.058 / 0.080 | 10.659 |
| 16 | 64 | 600 / 149.5 | 0.104 / 0.125 | 19.692 |

At degree four, the direct path sends 150 ring elements per fold. The prototype sends 28 per fold plus 150 once at termination. Traffic is lower starting at two folds. The same two-fold threshold holds for degrees three, five and six under this encoding. At degree two, direct sends ten per fold and the prototype sends twelve plus the final opening. Its traffic stays higher at every fold count.

### What the lattice prototype measures

- The benchmark ring is the 64-slot CRT representation of the cyclotomic ring modulo both 998244353 and X^64+1. This prime supports a primitive 128th root. Each ring element uses 64 little-endian uint32 words (256 bytes). Inputs start in CRT form. The modulus, dimension, and reproducible random challenges are arithmetic test choices.
- Timing begins with a shared, already computed coefficient table. The direct prover copies valid coefficients into a message. Its verifier evaluates each quotient and forms the correction. The deferred prover forms a public linear checksum, computes the correction, runs the dense batched sumcheck, emits the messages, and folds the table. The verifier checks the transcript using the carry evaluator. The terminal opening reveals the valid entries of the accumulated table with implicit zero padding and checks both its checksum and its multilinear evaluation.
- The checksum has one ring output and unrestricted inputs. It provides no cryptographic binding. The run excludes a secure commitment, extraction and norm enforcement, quotient construction from witnesses, witness folding, the main relation decider, Fiat–Shamir, setup, test input generation, network transport, and SHA-256 evaluation. The timing for the final opening is verifier arithmetic. The table is already available to the prover. No extra prover serialization pass is timed for it.
- If there are m sumcheck rounds, the prover sends 2m+4 ring elements per fold. These are one checksum, one correction, two coefficients per quadratic, and two terminal evaluations. The verifier reconstructs the omitted linear coefficient from the running claim. The final opening adds one ring element per valid entry. An interactive verifier also sends m+2 challenge elements beyond the four fold coordinates shared with the direct baseline. At degree four that adds 3.5 KiB per fold. The retained extra public state is m+2 ring elements, independent of fold count.
- The runner varies relation degree from 2 to 6 and fold count over 1, 2, 4, 8, and 16. Each mode runs in its own single-threaded process. The order of paired cases and of the two modes is randomized with a fixed seed. RSS includes the process, inputs, and temporary tables. The timings describe this dense prover implementation. They do not lower-bound other layouts.

## Reproduce

Run the following command from the algebraic-folding directory using Apple Clang 21 or another C++20 compiler. It runs the consistency checks and writes all 250 timing records.

```sh
python3 bench/run.py > quotient-runs.csv
```

For Accordion, use the authors’ revision d21b4ff2db932e9290778c7fabd40ff72a3adb5f and run the following from their source directory. The executable uses a local benchmark SRS. We checked all files in the downloaded source archive against the pinned revision. The measured run used the locally resolved Cargo.lock with SHA-256 7691c126af2831ed2111f78a96c093e93d332ae6ba27e66174fb20b73d0d4d4d.

```sh
cargo +1.90.0 build --release -p midnight-aggregation --example accordion_bench
RAYON_NUM_THREADS=1 target/release/examples/accordion_bench sha 3 accordion:4 accordion:8 accordion:16 accordion:32 accordion:64
```

[Accordion benchmark source](https://github.com/davidbalbas/midnight-zk/blob/d21b4ff2db932e9290778c7fabd40ff72a3adb5f/aggregation/examples/accordion_bench.rs) · [Accordion paper, §5](https://eprint.iacr.org/2026/2160.pdf#page=19) · [Quotient proposal](../quotient-opening.tex) · [Accordion runs](accordion-runs.csv) · [Quotient runs](quotient-runs.csv)
