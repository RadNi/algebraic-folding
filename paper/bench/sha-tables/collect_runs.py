"""Verify the matched batch log and time the native ring builder on the same inputs."""
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

log, input_file, binary = map(Path, sys.argv[1:])
pairs = [s.split() for s in input_file.read_text().splitlines()]
assert all(hashlib.sha256(bytes.fromhex(p)).hexdigest() == d for p, d in pairs)
# The upstream setup samples one extra instance to count the exposed input cells.
pairs = pairs[1:]
data = []
reference = None
folds = []
for line in log.read_text().splitlines():
    if line.startswith("[protogalaxy] step6 "):
        m = re.search(r"([\d.]+)(ms|s)$", line)
        reference = float(m[1]) / (1000 if m[2] == "ms" else 1)
    if line.startswith("KRS,"):
        _, fold, degree, nodes, evaluation, elapsed = line.split(",")
        assert int(fold) == len(folds) and (degree, nodes) == ("6", "210")
        folds.append((int(fold), evaluation, elapsed))
    if line.startswith("BENCH "):
        record = json.loads(line[6:])
        if record["type"] != "rep":
            continue
        assert record["k"] == 64 and record["proof_bytes"] > 0 and reference
        assert len(folds) == 16 and len(data) == record["rep"]
        data.append((reference, folds))
        reference, folds = None, []
assert len(data) == 3 and len(pairs) == 64 * len(data)
writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(("batch","batch_sha256","path","fold","evaluate_traces_s","construct_s"))
for batch, (reference, folds) in enumerate(data):
    batch_pairs = pairs[batch*64:(batch+1)*64]
    batch_hash = hashlib.sha256(b"".join(bytes.fromhex(p) for p, _ in batch_pairs)).hexdigest()
    writer.writerow((batch,batch_hash,"accordion",0,"",reference))
    for fold, evaluate, elapsed in folds:
        writer.writerow((batch,batch_hash,"same_trace_field",fold,evaluate,elapsed))
    with tempfile.TemporaryDirectory() as tmp:
        filename = Path(tmp) / "batch.txt"
        filename.write_text("".join(f"{p} {d}\n" for p,d in batch_pairs))
        result = subprocess.check_output([str(binary.resolve()), str(filename), str(119+batch)], text=True)
    lines = result.splitlines()
    assert len(lines) == 16
    for fold, line in enumerate(lines):
        tag, index, degree, entries, elapsed = line.split(",")
        assert tag == "RING" and int(index) == fold and (degree, entries) == ("2","10")
        writer.writerow((batch,batch_hash,"native_ring",fold,"",elapsed))
