use super::*;

#[test]
fn compact_matches_full_mle() {
    for (k, d) in [(2, 2), (2, 6), (3, 4), (3, 5), (4, 5)] {
        for mode in [Mode::RegularCommitted, Mode::SparseCommitted] {
            let layout = Layout::new(k, d, mode);
            let y: V = (0..k)
                .map(|i| R::from_signed(std::array::from_fn(|j| (i + 3 * j) as i64 - 5)))
                .collect();
            let theta: Vec<_> = (1..=N as u32).map(|i| E(i * i, i + 17)).collect();
            let mut v = layout.projected(&y, &theta);
            let point: Vec<_> = (1..=log(v.len()) as u32)
                .map(|i| E(17 * i, 7 * i + 1))
                .collect();
            for &t in &point {
                for i in 0..v.len() / 2 {
                    v[i] = v[2 * i].lerp(v[2 * i + 1], t)
                }
                v.truncate(v.len() / 2)
            }
            assert_eq!(
                v[0],
                layout.compact(&y, &theta, &point[..log(N)], &point[log(N)..])
            );
        }
    }
}
// (a-b)(c-d) * a^(d-2) and a second row with e in place of a.
fn scenario(k: usize, d: usize) -> (Protocol, Vec<V>) {
    let rows = [0, 4].map(|index| {
        let mut row = vec![];
        for (a, b, c) in [(index, 2, 1), (index, 3, -1), (1, 2, -1), (1, 3, 1)] {
            let mut product = vec![a, b];
            product.resize(d, 0);
            row.push((c, product))
        }
        row
    });
    let protocol = Protocol::new(k, 8, rows.to_vec(), [1; 32]).unwrap();
    let fresh = (0..k)
        .map(|j| {
            let mut w: V = (0..8)
                .map(|i| R::from_signed(std::array::from_fn(|t| ((i + 2 * j + t) % 3) as i64 - 1)))
                .collect();
            if j % 2 == 0 {
                w[0] = w[1];
                w[4] = w[1]
            } else {
                w[3] = w[2]
            }
            w
        })
        .collect();
    (protocol, fresh)
}

#[test]
fn consecutive_folds_and_decision() {
    for (k, d) in [(2, 2), (2, 4), (3, 5), (4, 2)] {
        let (p, mut fresh) = scenario(k, d);
        let (mut state, mut secret) = p.start();
        for depth in 1..=2 {
            let step = p.prove(&state, &secret, &fresh).unwrap();
            let expected: Vec<_> = fresh.iter().map(|w| p.commit_witness(w).unwrap()).collect();
            assert_eq!(step.proof.len(), p.proof_size());
            let next = p.verify(&state, &expected, &step.proof).unwrap();
            assert_eq!(step.accumulator, next);
            assert_eq!(next.depth(), depth);
            p.decide(&next, &step.opening).unwrap();
            fresh.rotate_left(1);
            state = next;
            secret = step.opening;
        }
    }
}

#[test]
fn rejects_invalid_messages_and_inputs() {
    let (p, mut fresh) = scenario(2, 4);
    let (state, secret) = p.start();
    let mut step = p.prove(&state, &secret, &fresh).unwrap();
    let verify = |msg: &[u8]| p.verify(&state, &step.commitments, msg);
    let b = N * 4;
    let len = step.proof.len();
    // F, quotient commitment, correction, bootstrap, sumcheck, endpoint and line.
    for i in [
        0,
        b,
        3 * b,
        4 * b,
        (4 + RANK + 1 + p.boot.slots.len() + RANK) * b,
        len - (log(p.size) + 2) * 2 * b,
        len - 4,
    ] {
        let mut bad = step.proof.clone();
        bad[i] ^= 1;
        assert!(verify(&bad).is_err(), "byte {i}")
    }
    let mut bad = step.proof.clone();
    bad.extend([0]);
    assert_eq!(verify(&bad), Err(Error::Encoding));
    assert_eq!(verify(&step.proof[..len - 1]), Err(Error::Encoding));
    bad.pop();
    bad[..4].copy_from_slice(&MODULUS.to_le_bytes());
    assert_eq!(verify(&bad), Err(Error::Encoding));
    let mut swapped = step.commitments.clone();
    swapped.reverse();
    assert!(p.verify(&state, &swapped, &step.proof).is_err());
    assert!(p
        .verify(&step.accumulator, &step.commitments, &step.proof)
        .is_err());
    step.opening.table[0] = add(&step.opening.table[0], &R::constant(1));
    assert_eq!(
        p.decide(&step.accumulator, &step.opening),
        Err(Error::Opening)
    );
    fresh[0][0] = R::constant(1);
    fresh[0][1] = R::ZERO;
    fresh[0][2] = R::constant(1);
    fresh[0][3] = R::ZERO;
    assert!(matches!(
        p.prove(&state, &secret, &fresh),
        Err(Error::Witness)
    ));
    fresh[0][0] = R::constant(2);
    assert_eq!(p.commit_witness(&fresh[0]), Err(Error::Witness));
}
#[test]
fn negacyclic_product_and_extension_parameters() {
    let mut x = [0; N];
    x[1] = 1;
    let x = R::from_signed(x);
    let mut power = R::constant(1);
    for _ in 0..N {
        power = mul(&power, &x)
    }
    assert_eq!(power, R::constant(-1));
    assert_eq!(Q.pow(5, (MODULUS - 1) / 2), MODULUS - 1);
    // At a root of X^N+1 the signed monomials have order dividing 2N.
    // Two different magnitudes cannot cancel if their 2N-th powers differ.
    for a in 1..=T as u32 {
        for b in 1..a {
            assert_ne!(Q.pow(a, 2 * N as u32), Q.pow(b, 2 * N as u32))
        }
    }
}
#[test]
fn quotient_identity_at_independent_points() {
    let (p, fresh) = scenario(3, 4);
    let mut w = vec![vec![R::constant(1); 8]];
    w[0][1] = R::constant(-2);
    w[0][3] = R::constant(3);
    w.extend(fresh);
    let beta = [R::constant(19)];
    let claims: V = w.iter().map(|v| p.residual(&beta, v)).collect();
    let a = p.layout.build(&p.rows, &beta, &w, &claims).unwrap();
    assert!(a.iter().any(|x| !x.is_zero()));
    for j in 0..4 {
        let y: V = (0..3)
            .map(|i| R::from_signed(std::array::from_fn(|c| i + j * c as i64 - 3)))
            .collect();
        let residual = p.residual(&beta, &combine(&y, &w));
        assert_eq!(
            residual,
            add(&mul(&y[0], &claims[0]), &p.layout.correction(&a, &y))
        )
    }
}
#[test]
fn invalid_parameter_shapes() {
    assert!(matches!(
        Protocol::new(2, 4, vec![vec![(1, vec![0, 4])]], [0; 32]),
        Err(Error::Parameters)
    ));
    assert!(matches!(
        Protocol::new(2, 3, vec![vec![(1, vec![0, 0])]], [0; 32]),
        Err(Error::Parameters)
    ));
}

fn choose(n: usize, r: usize) -> usize {
    (1..=r).fold(1, |v, i| v * (n + 1 - i) / i)
}

#[test]
fn support_counts_and_independent_corrections() {
    // The points use a separate SHAKE stream, independent of the fold transcript.
    let mut rng = Shake256::default();
    rng.update(b"independent quotient identity tests");
    let mut rng = rng.finalize_xof();
    for k in 2..=4 {
        for d in 2..=6 {
            let (p, mut w) = scenario(k, d);
            w.insert(0, vec![R::constant(-2); 8]);
            w[0][0] = R::constant(3);
            w[0][2] = R::constant(1);
            let beta = [R::constant(13)];
            let claims: V = w.iter().map(|v| p.residual(&beta, v)).collect();
            let dense = Layout::new(k, d, Mode::Dense);
            let sparse = Layout::new(k, d, Mode::Sparse);
            let compact = Layout::new(k, d, Mode::SparseCommitted);
            let count = choose(k + d, d) - k - 1;
            assert_eq!(dense.slots.len(), k * (k + 1) / 2 * choose(k + d - 2, k));
            assert_eq!(sparse.slots.len(), count);
            let mut offsets = std::collections::BTreeSet::new();
            for s in &compact.slots {
                assert!(s.admissible() && s.offset + J <= compact.size);
                assert!(offsets.insert(s.offset));
            }
            assert_eq!(offsets.len(), count);
            let a = dense.build(&p.rows, &beta, &w, &claims).unwrap();
            let b = sparse.build(&p.rows, &beta, &w, &claims).unwrap();
            let mut filtered = vec![];
            for (slot, x) in dense.slots.iter().zip(&a) {
                if slot.admissible() {
                    filtered.push(*x)
                } else {
                    assert_eq!(*x, R::ZERO)
                }
            }
            assert_eq!(filtered, b);
            assert_eq!(compact.build(&p.rows, &beta, &w, &claims).unwrap(), b);
            for _ in 0..4 {
                let y: V = (0..k)
                    .map(|_| {
                        let mut bytes = [0u8; N];
                        rng.read(&mut bytes);
                        R::from_signed(bytes.map(|b| b as i64 - 128))
                    })
                    .collect();
                let t = dense.correction(&a, &y);
                assert_eq!(t, sparse.correction(&b, &y));
                assert_eq!(t, compact.correction(&b, &y));
                let affine = lagrange(&y)
                    .iter()
                    .zip(&claims)
                    .fold(R::ZERO, |v, (l, e)| add(&v, &mul(l, e)));
                assert_eq!(p.residual(&beta, &combine(&y, &w)), add(&affine, &t));
            }
        }
    }
}

#[test]
fn all_formats_lengths_forks_and_tampering() {
    let (base, fresh) = scenario(3, 4);
    let b = 4 * N;
    for mode in [
        Mode::Dense,
        Mode::Sparse,
        Mode::RegularCommitted,
        Mode::SparseCommitted,
    ] {
        for bootstrap in [Bootstrap::Dense, Bootstrap::Sparse] {
            let p = Protocol::with_encodings(3, 8, base.rows.clone(), [1; 32], mode, bootstrap)
                .unwrap();
            let (mut state, mut secret) = p.start();
            let main = match mode {
                Mode::Dense => 60,
                Mode::Sparse => 31,
                _ => 7,
            };
            let boot = if bootstrap == Bootstrap::Dense {
                18
            } else {
                12
            };
            let bits = log(p.domain_size());
            // One perturbation term, C_b,e_b, digit commitment, 13 shared
            // evaluations, full line, four field elements per sumcheck round.
            let expected = (1 + main + boot + 2 * RANK + 1) * b
                + (13 + bits + 1) * 2 * b
                + (bits + log(N)) * 32;
            assert_eq!(p.quotient_elements(), main);
            assert_eq!(p.bootstrap_elements(), boot);
            for _ in 0..2 {
                let step = p.prove(&state, &secret, &fresh).unwrap();
                assert_eq!(step.proof.len(), expected);
                let verify = |msg: &[u8]| p.verify(&state, &step.commitments, msg);
                let verified = verify(&step.proof).unwrap();
                assert_eq!(step.accumulator, verified);
                p.decide(&verified, &step.opening).unwrap();
                let q_end = if mode.committed() {
                    1 + RANK + 1
                } else {
                    1 + main
                };
                let line = expected - (bits + 1) * 2 * b;
                for pos in [
                    b,
                    (q_end - 1) * b,
                    (q_end + RANK + 1) * b,
                    line - 6 * b,
                    line - 4 * b,
                    line - 2 * b,
                    line,
                ] {
                    let mut proof = step.proof.clone();
                    proof[pos] ^= 1;
                    assert!(
                        verify(&proof).is_err(),
                        "{mode:?}, {bootstrap:?}, byte {pos}"
                    );
                }
                if mode == Mode::Dense {
                    let index = p.layout.slots.iter().position(|s| !s.admissible()).unwrap();
                    let mut proof = step.proof.clone();
                    proof[(1 + index) * b] = 1;
                    assert_eq!(verify(&proof), Err(Error::Encoding));
                }
                let mut invalid = step.opening.clone();
                invalid.table[0] = add(&invalid.table[0], &R::constant(1));
                assert_eq!(p.decide(&verified, &invalid), Err(Error::Opening));
                invalid = step.opening.clone();
                invalid.main[0] = add(&invalid.main[0], &R::constant(1));
                assert_eq!(p.decide(&verified, &invalid), Err(Error::Opening));
                state = verified;
                secret = step.opening;
            }
        }
    }
}

#[test]
fn hybrid_respects_domain_and_binds_format() {
    let (base, _) = scenario(3, 5);
    for (m, expected) in [(8, Mode::Sparse), (256, Mode::SparseCommitted)] {
        let p = Protocol::with_mode(3, m, base.rows.clone(), [1; 32], Mode::Hybrid).unwrap();
        assert_eq!(p.mode(), expected);
        let fixed = Protocol::with_mode(3, m, base.rows.clone(), [1; 32], expected).unwrap();
        assert_eq!(p.id, fixed.id);
        let dense = Protocol::with_mode(3, m, base.rows.clone(), [1; 32], Mode::Dense).unwrap();
        assert_eq!(p.size, dense.size);
        assert_eq!(dense.validate(&p.start().0), Err(Error::Statement));
    }
    let (small, _) = scenario(2, 2);
    let p = Protocol::with_mode(2, 64, small.rows, [1; 32], Mode::Hybrid).unwrap();
    assert_eq!(p.mode(), Mode::Sparse);
}

#[test]
fn multiset_weights_on_boolean_words_and_zero_padding() {
    // Decode every possible address independently, including invalid words.
    // Use scalar constants so the X^0 projection reads the unscaled weight.
    for k in 2..=4 {
        let y: V = (0..k).map(|i| R::constant(i as i64 + 2)).collect();
        let mut theta = EMPTY;
        theta[0] = ONE;
        for d in 3..=6 {
            let layout = Layout::new(k, d, Mode::SparseCommitted);
            let width = k + d - 1;
            let mut valid = 0;
            for word in 0usize..1 << width {
                let ids: Vec<_> = (0..width)
                    .filter(|b| (word >> b) & 1 == 1)
                    .enumerate()
                    .map(|(t, b)| b - t)
                    .collect();
                let expected = if (2..=d).contains(&ids.len()) && ids.iter().all(|&i| i < k) {
                    valid += 1;
                    let (&last, rest) = ids.split_last().unwrap();
                    let value = rest
                        .iter()
                        .fold(sub(&R::constant(1), &y[last]), |v, &i| mul(&v, &y[i]));
                    E(value.0[0], 0)
                } else {
                    ZERO
                };
                let point: Vec<_> = (0..log(layout.size))
                    .map(|i| E((((word << log(J)) >> i) & 1) as u32, 0))
                    .collect();
                assert_eq!(layout.compact(&y, &theta, &[ZERO; 4], &point), expected);
            }
            assert_eq!(valid, layout.slots.len());
            // First two set bits encode Y_0^2. Check unused digits and
            // interpolation over one high padding bit at a non-Boolean point.
            let address = 3 << log(J);
            for digit in [0, 1, J - 1, J] {
                let mut pt: Vec<_> = (0..log(layout.size))
                    .map(|i| E((((address + digit) >> i) & 1) as u32, 0))
                    .collect();
                let expected = if digit == J {
                    ZERO
                } else {
                    (ZERO - E(2, 0)).scale(Q.pow(3, digit as u32))
                };
                for t in [ONE, E(7, 11)] {
                    pt.push(t);
                    assert_eq!(
                        layout.compact(&y, &theta, &[ZERO; 4], &pt),
                        expected * (ONE - t)
                    );
                    pt.pop();
                }
            }
        }
    }
}
