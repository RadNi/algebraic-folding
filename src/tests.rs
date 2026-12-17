use super::*;

#[test]
fn compact_matches_full_mle() {
    for (k, d) in [(2, 2), (2, 6), (3, 4), (3, 5), (4, 5)] {
        let layout = Layout::new(k, d);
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
