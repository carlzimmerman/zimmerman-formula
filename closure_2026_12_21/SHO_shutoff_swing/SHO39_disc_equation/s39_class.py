"""SHO39, written after the opening and after an independent check asked for it, deciding nothing: the stored gains of the frozen test (SHO40's parts, a0 free, clean discs), split by how sharp the published curves are. S = beam at most a quarter of a disc length, C = coarser with a correction (SHO38). Refits nothing: a0 and the ripple factor are those of the whole sample.   s39_class.py"""
import os,sys,json,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); os.chdir(H); sys.argv=["x"]; import s39_fit as F
P=os.path.join(H,"..","SHO40_tipped_cloud","parts"); rng=np.random.default_rng(11)
def cl(n):
    """class of a galaxy: that of most of its used points"""
    x=F.NM[n]; c=list(np.asarray(F.P[n]["cls"])[F.C.used(x)] if np.ndim(F.P[n]["cls"]) else [str(F.P[n]["cls"])]); return max(set(c),key=c.count)
def show(lab,N,E):
    for k in ("S","C","U"):
        i=[j for j,n in enumerate(N) if cl(n)==k]
        if len(i)<5: continue
        o=[]
        for a,b,t in (("action","round","round over action"),("round","settling","settling over round"),("action","settling","settling over action"),("settling","tipped","tipped over settling")): e=(E[a]-E[b])[i]; o.append(f"{t} {e.sum():+6.1f} = {e.sum()/(e.std()*len(e)**.5):+.1f} e, {int((e>0).sum())}/{len(e)}")
        print(f"set {lab}, class {k}: {len(i)} galaxies | "+" | ".join(o))
D={}
for s in "AB":
    d=json.load(open(os.path.join(P,f"t_{s}_0.json"))); D[s]=(d["names"],{l:np.array(d["each"][l]) for l in ("round","action","settling","tipped")}); show(s,*D[s])
show("A + B (each set at its own a0)",D["A"][0]+D["B"][0],{l:np.concatenate([D[s][1][l] for s in "AB"]) for l in D["A"][1]})
