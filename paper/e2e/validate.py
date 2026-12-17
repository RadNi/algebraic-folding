"""Check the correspondence of inputs, proof sizes, stages and sample counts."""
import csv
import hashlib
from pathlib import Path

def read(name):
    with open(name) as f:
        return list(csv.DictReader(f))

records=read("accordion.csv")
lines=iter(Path("batches.txt").read_text().splitlines())
all_keys=[(n,r) for n in (4,8,16,32,64) for r in range(4)]
assert len(records)==len(all_keys)
for (n,r),row in zip(all_keys,records):
    assert (int(row["n"]),int(row["rep"]))==(n,r)
    assert next(lines)==f"{n} {r}"
    h=hashlib.sha256()
    for _ in range(n):
        p,d=next(lines).split()
        raw=bytes.fromhex(p)
        assert len(raw)==24 and hashlib.sha256(raw).hexdigest()==d
        h.update(raw)
    assert row["batch_sha256"]==h.hexdigest()
assert next(lines,None) is None

results=read("results.csv")
assert len(results)==len(all_keys)*2*15
for scheme in ("merged","direct"):
    for n,r in all_keys:
        rows=[x for x in results if x["scheme"]==scheme and int(x["n"])==n and int(x["rep"])==r]
        assert len(rows)==15 and rows[-1]["phase"]=="total"
        sizes={row["phase"]:int(row["bytes"]) for row in rows}
        assert len(sizes)==15 and sum(sizes.values())==2*sizes["total"]
        depth=n//4
        bound=(11420 if scheme=="merged" else 11416)*depth
        assert sizes["side_decider"]==(2*bound).bit_length()*4*(2**19)//8
        assert sizes["main_decider"]==11*4*(2**15)//8
        cycle=1712 if scheme=="merged" else 1760
        assert sizes["total"]==depth*cycle+sizes["main_decider"]+sizes["side_decider"]
        for col in ("prover_ms","verifier_ms"):
            assert sum(float(x[col]) for x in rows[:-1])<=float(rows[-1][col])+0.00002
print("Verified 496 SHA pairs, 20 upstream records, and 40 lattice transcripts' byte and timing accounts.")
