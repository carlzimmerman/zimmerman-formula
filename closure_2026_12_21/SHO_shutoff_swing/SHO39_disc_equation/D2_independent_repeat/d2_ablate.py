"""Switch the lead's pieces on in this code, one at a time, then together. Beam matrices are the lead's (cache/beam_*.npz)."""
from d2_gas import *
import sys
G=load(); z=np.load(os.path.join(H,"d2_gas_cache.npz")); 
fd={}; 
for l in open(os.path.join(DATA,"SPARC_Lelli2016c.mrt")):
    f=l.split()
    if len(f)>=18: fd[f[0]]=f[4]
gt=lambda t:dict(dvg={g["nm"]:z[f"{t}|{g['nm']}|d"] for g in G},s2={g["nm"]:z[f"{t}|{g['nm']}|s2"] for g in G})
rt={}
for g in G:                                                    # round vertical pull, layer spread for source and tracer
    gr,S,_=invert(g); h=layer(g,gr,S,mode="round"); rt[g["nm"]]=gr.v2(S,gaussF,np.sqrt(2)*h)-gr.v2(S)
R2=dict(dvg=rt,s2=gt("round")["s2"])
PP={g["nm"]:np.full(len(g["R"]),"X") for g in G}; DD={g["nm"]:g for g in G}    # point classes from the beam table (set A rows only; s38_core is not imported: it would load every galaxy's speeds)
for l in open(os.path.join(L,"..","SHO38_real_beams","BEAM_TABLE.tsv")):
    w=l.rstrip("\n").split("\t")
    if w[0] not in DD: continue
    g=DD[w[0]]; r=g["R"]*206.265/g["D"]; k=(r>float(w[1]))&(r<=float(w[2]))
    if w[3]!="all": m=float(w[3].split("x")[1]); near=abs(r-m*np.round(r/m))<.13; k&=~near if w[3][0]=="n" else near
    PP[w[0]][k]=w[8]
beam={}; keep={}
for g in G:
    raw=(g["R"]>0)&(g["V"]>0); k=raw&g["fin"]&(abs(g["T"][2,2])<=.3)&(g["vg"]+.5*g["vd"]+.7*g["vb"]>0); q=np.load(os.path.join(L,"cache","beam_"+g["nm"]+".npz")); assert len(q["B"])==k.sum()
    beam[g["nm"]]=(k,q["B"],q["c"]); cl=PP[g["nm"]]; keep[g["nm"]]=k&np.isin(cl,list("SCU")); g["T3"]=k
lh={g["nm"]:(.5*np.log(73/67.4) if fd[g["nm"]]=="1" else 0.) for g in G}
def cutrun(tag,which,**kw):
    for g in G: g.setdefault("fin0",g["fin"].copy()); g["fin"]=g["fin0"]&(np.ones(len(g["R"]),bool) if which is None else g["T3"] if which=="T" else keep[g["nm"]])
    for s in ("out","clean","in_lo","in_hi"): show(tag,s,run(G,s,**kw))
nu_=gt("nu")
cutrun("mine",None,**nu_)
cutrun("drop |T|>.3dex","T",**nu_)
cutrun("their points","K",**nu_)
cutrun("their H0",None,extra=lh,**nu_)
cutrun("their layer",None,**R2)
cutrun("M/L gradient",None,grad=.03,**nu_)
cutrun("beams","T",beam=beam,**nu_)
cutrun("ripple .5",None,f=.5,wid=.5,xax=1,**nu_)
cutrun("all, q=1","K",extra=lh,grad=.03,beam=beam,**R2)
cutrun("all, no layer","K",extra=lh,grad=.03,beam=beam)
cutrun("all, q=.5","K",extra=lh,grad=.03,beam=beam,f=.5,wid=.5,xax=1,**R2)
