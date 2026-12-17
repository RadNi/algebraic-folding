use algebraic_folding::{Protocol, Result, Ring};

fn main() -> Result<()> {
    // Row w0 * w1 - w2 = 0. Both inputs are ternary.
    let rows = vec![vec![(1, vec![0, 1]), (-1, vec![2])]];
    let protocol = Protocol::new(2, 4, rows, [7; 32])?;
    let fresh: Vec<Vec<_>> = [[1, 1, 1, 0], [-1, 1, -1, 1]]
        .map(|w| w.map(Ring::constant).to_vec())
        .to_vec();
    let public = fresh
        .iter()
        .map(|w| protocol.commit_witness(w))
        .collect::<Result<Vec<_>>>()?;
    let (mut state, mut opening) = protocol.start();
    for _ in 0..2 {
        let step = protocol.prove(&state, &opening, &fresh)?;
        state = protocol.verify(&state, &public, &step.proof)?;
        opening = step.opening;
        println!(
            "Iteration {} verified ({} proof bytes)",
            state.depth(),
            step.proof.len()
        );
    }
    protocol.decide(&state, &opening)?;
    println!("Both final openings verified.");
    Ok(())
}
