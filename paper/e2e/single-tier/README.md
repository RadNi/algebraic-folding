# A single-tier Ajtai opening for the 64-input SHA-256 batch

[Per-stage medians](comparison.csv) · [Packed runs](packed.csv) · [Fixed-width runs](fixed.csv) · [Recorded Accordion runs](../accordion.csv)

**Research prototype only.** The measured configuration uses the same small ring and insecure parameters as the [native control](../README.md). The result cannot establish a security-matched size or speed advantage. The variant is an experimental batched multilinear opening argument specialized to this relation. It has no zero-knowledge claim or Fiat–Shamir proof.

## Measurements

Each batch proves knowledge of 64 independent 24-byte preimages of 64 public SHA-256 digests. We used exactly the four 64-input batches from the recorded [Accordion program](https://github.com/davidbalbas/midnight-zk/blob/d21b4ff2db932e9290778c7fabd40ff72a3adb5f/aggregation/examples/accordion_bench.rs). The script recomputes the SHA-256 digests and checks each ordered list of preimages against its recorded batch hash. The native circuit has degree two. Accordion uses its degree-five Plonkish circuit and KZG. This matches the public statement and witnesses. The arithmetization, cryptographic parameters and security guarantees differ.

All measurements below include verification of the final opening and proof serialization. Setup, public digests and input file I/O are excluded. The original Accordion measurements include all trace proofs and final pairing verification. They are from an earlier run on the same machine. The lattice process uses one thread. The upstream Accordion run sets one Rayon worker and may do other parallel work. Timings are wall time. Rep 0 warms up each executable. The tables use independent column medians for reps 1 through 3. The packed profile was selected after inspecting the fixed-width run.

| Protocol | Bytes | Prover (s) | Verifier (ms) |
|---|---:|---:|---:|
| Accordion | 55,008 | 5.662 | 107.329 |
| Native PGL with explicit final witnesses | 5,188,352 | 2.227 | 18.323 |
| Single-tier opening, five layers, fixed-width replies | 67,324 | 11.686 | 3,853.044 |
| Single-tier opening, seven layers, Rice-coded replies | 51,572 | 12.002 | 4,002.369 |

The packed runs sent 51,540, 51,572 and 51,588 bytes. At the median, 27,392 bytes came from 16 unchanged cycles and 24,180 from the terminal opening. The 3,436-byte difference from Accordion applies to these experimental settings. Verification spent about 94% of its time rebuilding the projected linear forms. The encoding and recursion schedule changed together. The difference between the two lattice profiles should not be attributed to compression alone.

## How the opening works

1. Keep the original Ajtai commitment C = A w for the main vector and the extended commitment for the side table U. The verifier replays the folding transcript, including quotient commitments, correction claims, their sumchecks and all side updates. The last evaluation of U includes the accumulated quotient claims. There is no additional commitment to the sequence of quotient commitments.
2. The [frontend](frontend.hpp) encodes the centered coefficients of w and U with binary weights that sum to twice their respective bounds. The first block holds 11 main bit planes with checked zero padding. The next 19 blocks hold the side bit planes. The first opening message sends 20 independent block images under a common single-tier key. No Ajtai output is recommitted.
3. A degree-three sumcheck reduces bitness to one coefficient evaluation. A second sumcheck uses the weighted SHA residual wᵀMw + lᵀw + c. It reduces the quadratic term to values of w and Mw at a common random point. Transposition converts the latter into a linear form on w. The verifier also checks the value of the linear term, the two commitments, the side evaluation and padding through batching. These two terminal sumchecks replace the explicit conjugate copies and matrix-product digits of the earlier cost model.
4. [The opening](opening.hpp) uses the linear case of the [LaBRADOR](https://eprint.iacr.org/2022/1341) folding argument. Each layer sends block images, a dense 1,024-row ternary projection and a ring reply for the scalar checks. It sends symmetric linear cross terms directly. The diagonal sum must equal the mixed target. After the challenge, it carries the combined commitment equation and the combined linear evaluation to the next layer. The remaining equations are linear, so they need no quadratic Gram matrix. Recursive layers split the folded response into two signed digits, then divide each digit into equal-length blocks. The last response has 128 ring elements. Verification checks its bound, its linear form and its block image.
5. The [projection](projection.hpp) uses AES counter-mode expansion of independent transcript-derived seeds. Its entries are differences of two independent bits. The implementation applies the 640 β² test and checks the modulus condition from [LEASH §4.3](https://opencryptology.org/2026/2898/text). A deterministic folded-response bound of 4√r β follows from the toy challenge set. The next-layer norm includes the top digit. Seven layers use 20 then 8 blocks per layer, radix 16 and lossless [Rice encoding](rice.hpp). Five layers use 20 then 16 blocks, radix 16 then 32 and 32-bit projection values. There are no local challenge retries. No honest projection rejection occurred during these runs.

## Security and larger parameters

The measured ring is F_q[X]/(X⁴+1) with q = 2³¹ − 1. Both commitment ranks are four. There are only 320 short challenges. The original SHA row soundness bound is vacuous for this set. Scalar checks use one base-field aggregation. This does not instantiate the LEASH degree-64 challenge theorem. Its corrected extraction theorem does not automatically cover this specialized argument, its terminal sumchecks or its transcript hash.

[The sizing script](large_profile.py) uses the earlier illustrative degree-64, 74-bit, rank-54 profile with a quadratic extension, two scalar aggregations, fixed-width projection replies and the revised linear frontend. It predicts 4,529,984 cycle bytes, 3,594,611 opening bytes and 8,124,595 total bytes for one successful attempt. The cycle traffic alone exceeds Accordion's full proof. Just the 64 fresh commitments cost 2,045,952 bytes. These are analytical counts. The ranks and security reductions are unvalidated. No timing extrapolation is made.

## Reproduce

On Apple Silicon with Apple Clang, CommonCrypto and Python 3, run from this directory.

- Run `python3 report.py` to validate the recorded input hashes, check byte totals and regenerate the comparison.
- Run `sh run.sh test` to compile both modes, repeat the four batches and run negative tests. This updates the local CSV files. The negative tests change a digest, one block image, each terminal sumcheck, a projection reply, a symmetric term and the final response, then truncate the proof. All eight were rejected on the warm-up batch.
- Run `python3 large_profile.py` for the separate analytical sizing model.
- See [the upstream capture instructions](../README.md) for a fresh Accordion run. Record its samples first, then replay them on both lattice variants.
