"""SHO38: random choice of the galaxies read a second time (seed fixed before the choice; 38 of 153)"""
import csv,random
rows=[l.rstrip("\n").split("\t") for l in open("../readers/ASSIGNMENT.tsv")][1:]; names=sorted({g for r in rows for g in r[2].split()}); pick=set(random.Random(38).sample(names,38)); o={"T1":[],"T2":[]}
for rd,src,gs in rows:
    q=[g for g in gs.split() if g in pick]
    if q: o["T1" if rd in ("R1","R2","R3") else "T2"].append((src," ".join(q)))
for t,v in o.items():
    with open(f"ASSIGNMENT_{t}.tsv","w") as f: f.write("source\tgalaxies\n"+"".join(f"{a}\t{b}\n" for a,b in v))
    print(t,len(v),"papers",len({g for a,b in v for g in b.split()}),"galaxies:",v)
