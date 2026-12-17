"""Run one warm-up and five timed first folds per process. Write CSV to stdout."""
import csv
import io
import math
from pathlib import Path
import platform
import re
import subprocess
import sys

root = Path(__file__).resolve().parents[2]
subprocess.run(["cargo", "build", "--release", "--locked", "--example", "compare"],
               cwd=root, check=True)
exe = root / "target/release/examples/compare"
writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(["k", "d", "width", "mode", "trial", "ring_slots", "main_elements",
                 "boot_elements", "proof_bytes", "prove_ns", "verify_ns", "process_peak_bytes"])
# Width eight exposes padding costs. Larger witnesses fix the common domain.
cases = [(3, d, 8) for d in range(4, 7)] + [(4, d, 8) for d in range(2, 7)]
cases += [(3, 5, 1024), (4, 4, 4096)]
for k, d, m in cases:
    for mode in ["dense", "sparse", "regular", "compact"]:
        cmd = [str(exe), str(k), str(d), str(m), mode, "5"]
        system = platform.system()
        if system == "Darwin":
            cmd = ["/usr/bin/time", "-l", *cmd]
        elif system == "Linux" and Path("/usr/bin/time").exists():
            cmd = ["/usr/bin/time", "-f", "%M maximum resident set size", *cmd]
        run = subprocess.run(cmd, check=True, capture_output=True, text=True, cwd=root)
        peak = re.search(r"(\d+)\s+maximum resident set size", run.stderr)
        rss = int(peak[1]) * (1024 if system == "Linux" else 1) if peak else ""
        data = list(csv.reader(io.StringIO(run.stdout)))
        assert len(data) == 5
        for trial, row in enumerate(data, 1):
            slots, main, boot, size, prove, verify = map(int, row)
            dense = math.comb(k+1, 2) * math.comb(k+d-2, k)
            sparse = math.comb(k+d, d) - k - 1
            assert main == {"dense": dense, "sparse": sparse}.get(mode, 7)
            assert boot == math.comb(2+d, d) - 3
            regular = 2*(k-1).bit_length() + k*(d-2).bit_length()
            bits = regular if mode == "regular" or d == 2 else k+d-1
            domain = (32 << bits) if mode in ("regular", "compact") else 0
            assert slots == max(32*m, domain)
            p = slots.bit_length() - 1
            assert size == 64*(1+main+boot+5) + 128*(2*(k+3)+1+p+1) + 32*(p+4)
            writer.writerow([k,d,m,mode,trial,*row,rss])
        sys.stdout.flush()
