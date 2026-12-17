"""Run the two native widths on each batch recorded by the wide field control."""
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

log, input_file, binary = map(Path, sys.argv[1:])
records = []
for line in log.read_text().splitlines():
    if line.startswith('[protogalaxy] step6 '):
        time = re.search(r'([\d.]+)(ms|s)$', line)
        baseline = float(time[1]) / (1000 if time[2] == 'ms' else 1)
        values_time = None
    elif line.startswith('KRS64_VALUES,'):
        _, count, seconds = line.split(',')
        assert int(count) == 2080
        values_time = float(seconds)
    elif line.startswith('BENCH '):
        record = json.loads(line[6:])
        if record['type'] == 'rep':
            assert record['k'] == 64 and record['rep'] == len(records) and values_time is not None
            records.append((baseline, values_time))

pairs = [s.split() for s in input_file.read_text().splitlines()][1:]
assert records and len(pairs) == 64 * len(records)
assert all(hashlib.sha256(bytes.fromhex(p)).hexdigest() == d for p, d in pairs)

out = csv.writer(sys.stdout, lineterminator='\n')
out.writerow(('batch', 'batch_sha256', 'native_k4_build_s', 'native_k64_build_s',
              'accordion_k64_build_s', 'field_k64_challenge_values_s'))
with tempfile.TemporaryDirectory() as tmp:
    batch_file = Path(tmp) / 'batch.txt'
    for batch, (baseline, values) in enumerate(records):
        inputs = pairs[batch*64:(batch+1)*64]
        batch_file.write_text(''.join(f'{p} {d}\n' for p, d in inputs))
        digest = hashlib.sha256(b''.join(bytes.fromhex(p) for p, _ in inputs)).hexdigest()
        times = {}
        # Alternate the order of fresh process launches.
        for width in ((4,64) if batch%2 == 0 else (64,4)):
            lines = subprocess.check_output([str(binary.resolve()),str(batch_file),
                str(119+batch),str(width)], text=True).splitlines()
            assert len(lines) == 64//width
            total = 0.
            for fold, line in enumerate(lines):
                tag, index, degree, pairs_count, seconds = line.split(',')
                assert (tag,int(index),int(degree),int(pairs_count)) == (
                    'RING',fold,2,width*(width+1)//2)
                total += float(seconds)
            times[width] = total
        out.writerow((batch,digest,f'{times[4]:.8f}',f'{times[64]:.8f}',baseline,values))
