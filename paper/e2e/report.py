import csv
from statistics import median as med
def load(name):
    with open(name+".csv") as f:
        return [r for r in csv.DictReader(f) if int(r["rep"])>0]
a=load("accordion")
b=load("results")
with open("medians.csv","w") as f:
    w=csv.writer(f,lineterminator="\n")
    w.writerow(["scheme","n","phase","bytes","prover_ms","verifier_ms"])
    for n in ('4','8','16','32','64'):
        for name in ("accordion","merged","direct"):
            data=[r for r in (a if name=="accordion" else b) if r['n']==n and r.get("scheme",name)==name]
            for phase in dict.fromkeys(r.get("phase","total") for r in data):
                rows=[r for r in data if r.get('phase','total')==phase]
                assert len(rows)==3
                w.writerow([name,n,phase,int(rows[0]['bytes']),*[med(float(r[k]) for r in rows) for k in ('prover_ms','verifier_ms')]])
