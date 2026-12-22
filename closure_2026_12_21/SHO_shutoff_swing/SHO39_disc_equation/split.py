"""SHO39: splits SHO38's galaxies into halves A (search) and B (kept back). Pairs of neighbours in luminosity, one of each drawn into A (seed 39). Uses names, luminosities and beam classes only, no speed."""
import os,sys,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"..","SHO38_real_beams")); os.chdir(os.path.join(HERE,"..","SHO38_real_beams"))
import s38_core as C, s38_beams as BT, s38_est2 as E
P=BT.per_point(); L={x["name"]:x["L"] for x in E.raw()}; main=[];ex=[]
for x in C.RAW:
    k=C.used(x); c=P[x["n"]]["cls"]
    (main if (k&np.isin(c,list("SCU"))).any() else ex if k.any() else []).append(x["n"])
main.sort(key=lambda n:(-L[n],n)); r=np.random.default_rng(39); o={}
for i in range(0,len(main),2):
    q=main[i:i+2]; s=r.integers(2)
    for j,n in enumerate(q): o[n]="AB"[(j+s)%2]
with open(os.path.join(HERE,"SPLIT.tsv"),"w") as f:
    f.write("galaxy\tset\n"+"".join(f"{n}\t{o[n]}\n" for n in sorted(o))+"".join(f"{n}\tX\n" for n in sorted(ex)))
print("A",sum(v=="A" for v in o.values()),"B",sum(v=="B" for v in o.values()),"X only",len(ex))
