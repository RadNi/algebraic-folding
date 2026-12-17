"""Instrument an isolated checkout of d21b4ff2db932e9290778c7fabd40ff72a3adb5f."""
from pathlib import Path
import shutil
import sys

root = Path(sys.argv[1])
def insert(path, marker, new):
    path = root / path
    src = path.read_text()
    if src.count(marker) != 1:
        raise ValueError(f"Expected one insertion point in {path}")
    path.write_text(src.replace(marker, new + marker))

folder = 'proofs/src/plonk/protogalaxy/'
for name in ("krs.rs", "structured.rs", "wide.rs"):
    shutil.copyfile(Path(__file__).with_name(name), root / folder / name)
insert(folder+'evaluator.rs', '/// Upper bound on the number of specialised programs', '#[path = "structured.rs"]\npub(crate) mod structured;\n\n')
insert(folder+'utils.rs', '/// Degree of \x60expr\x60', '#[path = "krs.rs"]\npub(super) mod krs;\n\n')
insert(folder+'prover.rs', '        // \u2500\u2500 Step 7:', '''
        if std::env::var_os("KRS_BENCH").is_some() {
            super::utils::krs::benchmark(&evaluator, &traces_refs, super::utils::folding_degree(&pk.vk.cs), beta_coeffs.len());
        }
''')
insert('aggregation/examples/circuits/sha_preimage.rs','    (digest, preimage)', '''
    if let Ok(file) = std::env::var("KRS_PREIMAGES") {
        use std::io::Write;
        let mut out = std::fs::OpenOptions::new().create(true).append(true).open(file).unwrap();
        let hex = |bytes: &[u8]| bytes.iter().map(|x| format!("{x:02x}")).collect::<String>();
        writeln!(out, "{} {}", hex(&preimage), hex(&digest)).unwrap();
    }
''')
