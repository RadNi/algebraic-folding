"""Validate matched inputs and compute per-run totals before taking medians."""
import csv
import hashlib
from pathlib import Path
from statistics import median

def read(file):
    with open(file) as stream:
        return list(csv.DictReader(stream))

def batch_data():
    lines = Path("../batches.txt").read_text().splitlines()[-260:]
    base = [r for r in read("../accordion.csv") if int(r["n"]) == 64]
    assert len(base)==4
    for rep,row in enumerate(base):
        assert int(row['rep'])==rep and lines[65*rep]==f"64 {rep}"
        h = hashlib.sha256()
        for pair in lines[65*rep+1:65*rep+65]:
            p,d = pair.split()
            raw = bytes.fromhex(p)
            assert len(raw)==24 and hashlib.sha256(raw).hexdigest()==d
            h.update(raw)
        assert h.hexdigest()==row["batch_sha256"]
    return base

def total(rows):
    return (sum(int(x["bytes"]) for x in rows),
            sum(float(x["prover_ms"]) for x in rows),
            sum(float(x["verifier_ms"]) for x in rows))

def report(w,name,phase,data):
    assert len(data)==3
    w.writerow([name,phase,int(median(x[0] for x in data)),
                *[round(median(x[i] for x in data),5) for i in (1,2)]])

if __name__=="__main__":
    base=batch_data()
    with open("comparison.csv","w") as output:
        wr=csv.writer(output,lineterminator="\n")
        wr.writerow(["scheme","phase","bytes","prover_ms","verifier_ms"])
        report(wr,"Accordion","total",[[int(r["bytes"]),float(r["prover_ms"]),float(r["verifier_ms"])] for r in base[1:]])
        for name in ("fixed","packed"):
            rows=read(name+".csv")
            totals={}
            for rep in range(4):
                a=[x for x in rows if int(x["rep"])==rep]
                assert all(int(x["n"])==64 for x in a)
                assert [x["phase"] for x in a[-2:]]==["opening","total"]
                assert total(a[:-2])[0]==int(a[-1]["bytes"])
                assert total(a[12:-2])[0]==int(a[-2]["bytes"])
                assert total(a[:12])[0]==27392
                if not rep:continue
                part={"total":a[-1:],"PGL":a[:12],"opening":a[-2:-1]}
                for x in a[12:-2]:
                    key=x["phase"]
                    if key.startswith("L"):key=key.split("_",1)[1]
                    part.setdefault(key,[]).append(x)
                for p,r in part.items():totals.setdefault(p,[]).append(total(r))
            for p,data in totals.items():report(wr,name,p,data)
