# SHA-256 quotient construction for 64 preimages

## Reduction order

The recorded timings below precede the switch to removing the smallest and largest variable occurrences. They measure the earlier dense grid. The current hook uses the endpoint rule for both direct construction and interpolation. For four variables at degree six, 205 of 700 dense positions are admissible. The historical hook still packs into 65,536 slots for comparison.

The updated divided-difference check evaluates the residual with coordinates before `r` zero, coordinates `r..s` at the challenge and later coordinates one. Subtracting the adjacent start and dividing by `y_r` isolates terms with minimum index `r`. Differencing successive ends and dividing by `1-y_s` gives the quotient evaluation for the endpoint rule. This diagnostic samples field values outside zero and one. The folding protocol uses no such inverses.

After the change, a one-batch reference run matched all 1,048,576 padded positions over sixteen folds. A separate wide run checked every quotient at width four and the aggregate correction at width 64. Both upstream proofs verified. These are correctness checks. The original timing CSVs are unchanged.

## One fold with 64 fresh traces

Each batch starts with one running witness and 64 fresh SHA-256 preimages. On the native quadratic circuit, a single fold built and packed all 2,080 constant ring quotients in **260.4 ms**. Sixteen folds of four took **57.7 ms** for the same inputs. The wide fold took **4.51×** as long. Each width passed a direct folded-relation check.

| Circuit and operation | Folds per batch | Median of three batches |
|---|---:|---:|
| Native quadratic SHA, build all quotient tables | 16 × 4 | 0.05769 s |
| Native quadratic SHA, build the full quotient table | 1 × 64 | 0.26044 s |
| Accordion SHA traces, build Accordion’s univariate quotient | 1 × 64 | 2.81 s |
| Same Accordion SHA traces, evaluate our 2,080 quotients at one point | 1 × 64 | 19.84 s |

The two native runs use the same ring, SHA circuit, and preimages. Each native quotient is a ring element. The wide builder packs the 2,080 elements into 4,096 slots. On Accordion’s degree-six relation, each of our quotients can have degree four. The current padded coefficient table would require 204 address bits. We therefore have no time for a full coefficient build on the matched circuit at this width. The 19.84 s timer covers evaluating the quotients at one challenge point by divided differences. It excludes commitment and opening. Each batch passed the correction check and upstream proof verification. All four measurements use one worker on an Apple M4 Max and exclude witness generation.

To reproduce with the build and shell variables from the Reproduce section, run the following from the upstream checkout.

```sh
KRS_WIDE_EVAL=1 KRS_BENCH=1 KRS_PREIMAGES="$out/wide-inputs.txt" RAYON_NUM_THREADS=1 \
  target/release/examples/accordion_bench sha 3 accordion:64 > "$out/wide.log" 2>&1
python3 "$benchdir/collect_widths.py" "$out/wide.log" "$out/wide-inputs.txt" "$out/sha_ring" > "$out/width-timings.csv"
```

[Raw width comparison](width-timings.csv) · [Challenge-point evaluator](wide.rs)

## Optimized matched-trace prover

On five new batches of 64 SHA-256 preimages, the coefficient builder took **1.269 s** including circuit preparation. Accordion built its quotient in **2.91 s** on the same traces. The optimized phase was **2.29× faster than Accordion** and **24.9× faster than our earlier 31.64 s interpolation benchmark**. These timings cover quotient construction. The upstream example generates and verifies the Accordion proof and executes our additional table-building benchmark.

| Median phase per 64 inputs | Time |
|---|---:|
| Compile the public circuit into a coefficient plan | 0.156 s |
| Build and pack all sixteen quotient tables | 1.114 s |
| Preparation plus all tables, measured per batch | 1.269 s |
| Accordion quotient on the same inputs | 2.91 s |

The compiler substitutes the fixed columns and groups the remaining row terms by products of shared transcript challenges. In a fold, each used witness cell is an affine polynomial in the four folding coordinates. The prover multiplies those short polynomials and sums their coefficients with the row weights. It applies each shared challenge product after the row sum. Differences between adjacent permutation and lookup accumulator cells cancel before expansion when their folded values agree. The prover then uses the reference polynomial division and packing routines. It evaluates **zero** mixed traces to construct the tables.

Both paths ran on the same M4 Max in a Rust 1.90.0 release build with one Rayon worker. They used the same 8,192-row circuit, field, and SHA traces in each paired batch. Compilation of the public plan was charged anew for every batch. The table timers include construction of the affine forms, coefficient accumulation, division and zero padding. As in the earlier experiment, trace generation, row-weight generation, carrying the witness between folds, checks, commitments, and the decider are outside these timers. The reported total is the median of the five per-batch totals.

A separate equality run compared every entry of the packed table against interpolation on every fold: **1,048,576 field elements** across 16 folds. The benchmark also checked the remainder and the correction against direct relation evaluation. Each of the five measured runs passed its fold checks and upstream proof verification.

[Optimized builder](structured.rs) · [Per-batch and per-fold timing data](optimized-timings.csv)

To reproduce, install the benchmark hook as described below and build the upstream example. Run it with KRS_BENCH=1 and RAYON_NUM_THREADS=1, passing the arguments `sha 5 accordion:64`. For the separate equality run, add KRS_CHECK_REFERENCE=1 and use `sha 1 accordion:64`. Set KRS_REFERENCE=1 to reproduce the original interpolation path.

## Original interpolation benchmark

The native quadratic SHA-256 circuit took **57.5 ms** to build all sixteen sets of quotient tables. Applying the same multivariate quotient construction to Accordion’s SHA trace relation took **31.64 s** in its scalar field. Accordion’s univariate quotient took **2.91 s** on the same batches. These are measured kernel times.

| Construction | Batch 1 (s) | Batch 2 (s) | Batch 3 (s) | Median (s) |
|---|---:|---:|---:|---:|
| Accordion, one univariate quotient | 2.9100 | 2.9100 | 2.8800 | 2.9100 |
| Four-variable quotient tables, Accordion traces | 32.0615 | 31.6360 | 31.1207 | 31.6360 |
| Four-variable quotient tables, native quadratic SHA circuit | 0.0598 | 0.0575 | 0.0574 | 0.0575 |

The earlier Accordion median was 2.92 s. Relative to that number, the native table time is 1.97% of the baseline and the matched-trace reference takes 10.8 times the baseline. Relative to the new paired Accordion median, the corresponding factors are 50.7 and 10.9. Each batch contains a different set of 64 random 24-byte preimages. Within a batch all paths use the same preimages and public digests. Both table builders process sixteen groups of four, carrying the actual folded witness or trace into the next group. Accordion processes all 64 at once.

## Matched SHA traces

The instrumented upstream prover first builds its ordinary univariate quotient. Its original step 6 timer ends before our hook starts. The hook receives the same advice, public input, permutation, lookup, and challenge data from the same in-memory traces. Both paths use the authors’ row evaluator and scalar field. Accordion uses its original row weights. The table builder uses the updated ProtogaLattice row weights on each fold.

The upstream circuit reports PLONK degree five. The relation has degree six in the variables that get folded, because these include transcript challenges. We evaluate the weighted residual polynomial on the 210 integer points of the four-variable degree-six simplex, interpolate the coefficients in the monomial basis, and reduce them by the generators Y_r(1−Y_s). The timer includes the affine trace directions, the walk between points, row evaluation, interpolation, polynomial division, and writing the padded table. Each fold has ten quotient polynomials of degree at most four, 700 dense coefficient positions, and 65,536 padded entries.

Across sixteen folds, the median time after evaluation for interpolation, reduction, and packing was 7.1 ms. Almost all measured time went to constructing and evaluating the mixed traces at the 3,360 points. This reference implementation visits whole traces. The upstream univariate builder uses block-local evaluation and degree-specific cosets. This measurement does not establish a lower bound on multivariate table construction.

## Native ring

The native circuit implements all 64 SHA-256 rounds, padding for a 192-bit message, the message schedule, feed-forward, and digest equality. It uses 31,890 wires, 31,632 quadratic constraints, and 880 linear constraints. XOR and select are quadratic. Boolean constraints check the bits and two 16-bit limb equations enforce modular word addition. The public digest bytes and preimage bytes match the upstream inputs. The arithmetization differs from the upstream Plonkish lookup circuit.

The ring is (Z/998244353Z)[X]/(X^64+1) in 64-slot CRT form. Fresh witness bits embed as constant ring elements. Running witnesses and challenges have full ring values. For a product of affine forms, the coefficient of Y_r Y_s comes directly from cross-products of the four witness differences. At degree two, its negative is the constant quotient K_rs. We sum these coefficients with the row weights. The builder exploits the small signed differences between fresh bits. It constructs ten constants per fold and packs them in the sixteen-slot layout.

## Timing boundary and checks

Apple M4 Max, macOS 26.5.2, Rust 1.90.0 release with one Rayon worker, and Apple Clang 21 at -O3 for the single-threaded native kernel. Times exclude trace synthesis, generation of row weights and challenges, witness updates between folds, verification, commitments, sumcheck, and the final decider. The upstream comparison uses only its quotient-construction timer. Its instrumented end-to-end time includes the comparison hook and is unsuitable as an Accordion proof time.

For each of the 48 measured folds per builder, we independently evaluated the folded relation at a fresh point and checked that the packed coefficients reconstructed its correction. We checked all fresh constraints and digests. All three upstream proofs passed verification. A separate native batch passed under AddressSanitizer and UndefinedBehaviorSanitizer.

## Reproduce

Use a clean checkout of the upstream revision linked below. From this directory, set ACCORDION_SRC to the checkout path and use a fresh output directory. The hook records generated benchmark inputs locally.

```sh
benchdir="$PWD"
out=$(mktemp -d)
python3 install_control.py "$ACCORDION_SRC"
c++ -O3 -DNDEBUG -std=c++20 sha_ring.cpp -o "$out/sha_ring"
cd "$ACCORDION_SRC"
cargo +1.90.0 build --release -p midnight-aggregation --example accordion_bench
KRS_REFERENCE=1 KRS_BENCH=1 KRS_PREIMAGES="$out/inputs.txt" RAYON_NUM_THREADS=1 \
  target/release/examples/accordion_bench sha 3 accordion:64 > "$out/field.log" 2>&1
python3 "$benchdir/collect_runs.py" "$out/field.log" "$out/inputs.txt" "$out/sha_ring" > "$out/timings.csv"
```

[Per-fold measurements and batch hashes](timings.csv) · [Native circuit and quotient builder](sha_ring.cpp) · [Matched-trace quotient builder](krs.rs) · [Upstream benchmark revision](https://github.com/davidbalbas/midnight-zk/tree/d21b4ff2db932e9290778c7fabd40ff72a3adb5f) · [Earlier measurements](../README.md)
