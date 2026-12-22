"""SHO41: the words, worked out from the stored numbers alone. python3 -I p41_words.py GROUP -> prints them; with a second argument, checks that every line it prints between the marks stands in that file.
SYS = error of the mass and data models, set from simulated galaxies before the run (FROZEN_CRITERIA.md)."""
import os,sys,json
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); sys.dont_write_bytecode=True; SYS=dict(A=.23,B=.38)
KIND=dict(A={"one":"LIKE THE ACTION'S OWN DISC FIELD","zero":"LIKE THE ROUND RELATION"},B={"one":"REPEATS","zero":"DOES NOT REPEAT"})
def kind(x,e): lo,hi=abs(x)<=2*e,abs(x-1)<=2*e; return "both" if lo and hi else "one" if hi else "zero" if lo else "between" if 0<x<1 else "neither"
def text(k,w): return {"both":"NOT DECIDED","between":"IN BETWEEN","neither":"NEITHER"}.get(w) or KIND[k][w]
def words(D):
    import p41_run as R; o={}
    for k in "AB":
        m=D[k]["main"]; e=lambda s:float(np.hypot(s,SYS[k])); w=kind(m["size"],e(m["err"])); ch=[n for n in R.MARK if kind(D[k][n]["size"],e(D[k][n]["err"]))!=w]+[t for t,q in (("without the three that pull it up most",m["without_top"]),("without the three that pull it down most",m["without_low"])) if kind(q[0],e(q[1]))!=w]; tags=[]
        if k=="B" and w=="one":
            g=R.lead(D,"action","settling"); w1=w
            if g["z"]<=-2: tags.append("THE ACTION'S FIELD FITS BETTER")
            elif g["z"]<2: tags.append("NOT TOLD APART FROM THE ACTION'S FIELD")
        if ch: tags.append("FRAGILE")
        P=list(R.SPLIT); sp=[]
        for a,b in zip(P[::2],P[1::2]): x,y=D[k][a],D[k][b]; d=x["size"]-y["size"]; s=np.hypot(x["err"],y["err"]); sp.append((a,b,d,s)); 
        if any(abs(d)>3*s for _,_,d,s in sp): tags.append("NOT THE SAME EVERYWHERE")
        o[k]=dict(size=m["size"],err=m["err"],total=e(m["err"]),word=text(k,w),tags=tags,changed=ch,split=sp)
    return o
def lines(D):
    o=words(D); L=[]
    for k,t in (("A","Q1, size of the action's own disc field"),("B","Q2, size of the settling rule")): q=o[k]; L.append(f"{t}: {q['size']:+.2f} +- {q['err']:.2f} (galaxies) +- {SYS[k]:.2f} (models): {', '.join([q['word']]+q['tags'])}")
    return L,o
if __name__=="__main__":
    D=json.load(open(os.path.join(HERE,"parts",f"run_{sys.argv[1]}.json"))); L,o=lines(D); [print(l) for l in L]
    for k in "AB": print(f"{k}: the word changes in: {'; '.join(o[k]['changed']) or 'none'}"); [print(f"   {a} against {b}: {d:+.2f} +- {s:.2f}") for a,b,d,s in o[k]["split"]]
    if len(sys.argv)>2:
        t=open(os.path.join(HERE,sys.argv[2])).read(); bad=[l for l in L if l not in t]; print("not found in the file:" if bad else "all words stand in the file",bad or ""); sys.exit(bool(bad))
