"""Build and run the quotient microbenchmark. Writes CSV to standard output."""
import csv
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile

here = Path(__file__).resolve().parent
header = ("mode,degree,folds,seed,valid,dense,prover_ms,verifier_ms,final_verifier_ms,"
          "fold_payload_bytes,final_opening_bytes,peak_rss_mib,correction_digest").split(",")
writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(header)
with tempfile.TemporaryDirectory() as tmp:
    binary = str(Path(tmp) / "quotient")
    subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-DNDEBUG", "-std=c++20",
                    str(here / "quotient.cpp"), "-o", binary], check=True)
    subprocess.run([binary, "--self-test"], stdout=sys.stderr, check=True)
    cases = [(d, f, seed) for d in range(2, 7) for f in (1, 2, 4, 8, 16)
             for seed in (101, 211, 307, 401, 503)]
    ordering = random.Random(377)
    ordering.shuffle(cases)
    for degree, folds, seed in cases:
        rows = []
        modes = ["direct", "deferred"]
        ordering.shuffle(modes)
        for mode in modes:
            output = subprocess.check_output([binary, mode, str(degree), str(folds), str(seed)],
                                             text=True)
            rows.append(output.strip().split(","))
        if rows[0][-1] != rows[1][-1]:
            raise ValueError(f"correction mismatch at {degree=}, {folds=}, {seed=}")
        writer.writerows(rows)
