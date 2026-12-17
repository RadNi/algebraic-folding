"""Convert upstream input capture and timings. Exclude one setup sample."""
import csv, hashlib, json, re, sys
from pathlib import Path
log, inputs = map(Path,sys.argv[1:])
data = inputs.read_text().splitlines()[1:]
i = 0
with open("batches.txt","w") as batch,open("accordion.csv","w") as out:
    w=csv.writer(out,lineterminator="\n")
    w.writerow(["n","rep","bytes","prover_ms","verifier_ms","setup_ms","trace_ms","prepare_ms","build_ms","commit_ms","fold_ms","error_ms","final_ms","batch_sha256"])
    phases=[]
    for line in log.read_text().splitlines():
        if line.startswith("[protogalaxy] step"):
            f=re.search(r'([0-9.]+)(s|ms|µs|ns)(?: |$)',line)
            phases.append(float(f[1])*{"s":1000,"ms":1,"µs":.001,"ns":.000001}[f[2]])
        if not line.startswith("BENCH "):continue
        r=json.loads(line[6:])
        if r["type"]=="setup":setup=r["setup_s"]
        if r["type"]!="rep":continue
        n=r["k"]
        assert len(phases)==7 and r["scheme"]=="accordion"
        print(n,r["rep"],file=batch)
        a=hashlib.sha256()
        for pair in data[i:i+n]:
            p,d=pair.split()
            raw=bytes.fromhex(p)
            assert len(raw)==24 and hashlib.sha256(raw).hexdigest()==d
            a.update(raw)
            print(pair,file=batch)
        w.writerow([n,r["rep"],r["proof_bytes"],round(r["prover_s"]*1000,5),round(r["verifier_s"]*1000,5),setup*1000,*phases,a.hexdigest()])
        i+=n
        phases=[]
assert i==len(data)==496
