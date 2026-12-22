"""R7 step 5: the tipped cloud against the Milky Way's vertical pull at 43 radii (Bovy and Rix 2013), with the baryon variants and errors of lane RKZ4, and its speeds. Not blind, nothing fitted.   r7_mw43.py"""
import os,sys,importlib.util,json,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import r7_mw as W, r7_core as K
from scipy.stats import chi2 as CHI
M4,C,G,CONV,FT,R0=W.M4,W.C,W.G,W.CONV,W.FT,W.R0; ROOT=M4.ROOT
av=sys.argv; sys.argv=["rkz4",ROOT,"stage1"]; s=importlib.util.spec_from_file_location("rkz4",os.path.join(ROOT,"closure_2026_12_08/RKZ4_vertical_force_radial_profile/rkz4.py")); K4=importlib.util.module_from_spec(s); s.loader.exec_module(K4); sys.argv=av
d,Kd,e=K4.load(); R=R0-d
def tf(name):
    t=K4.r3.tab(name); return lambda R,z:(lambda p:(-t["iR"](p)/C.ACC,-t["iz"](p)/C.ACC))(np.column_stack([np.clip(np.atleast_1d(R),t["R"][0],t["R"][-1]),np.clip(np.zeros_like(np.atleast_1d(R))+z,t["z"][0],t["z"][-1])]))
rs=np.linspace(1,17,161); OP=[("round cloud",1.),("belt 0.5",.5)]+[(f"{k} {x:g} {f}",(k,x,f)) for k,x,f in (("orb",.01,"rate"),("orb",.02,"rate"),("orb",.02,"sq"),("lump",4,"sq"))]
sg=list(K4.errsets(Kd,e).items())[0]; print("errors:",sg[0],"| excluded above",round(float(CHI.isf(.0027,len(Kd))),1),"| R4's own: action 71.2 / 79.4, settling rule 56.6 / 57.9, round relation 97.3 / 85.7, best halo 70.3"); sg=sg[1]; out={}
print("published pull, first, middle, last radius:",[(round(float(a),1),round(float(b),1)) for a,b in zip(R[[0,21,42]],Kd[[0,21,42]])])
for f in FT:
    T={}
    for v in K4.VARIANTS:
        fN=tf("N__"+v); m=M4.Mod(fN,fN,C.A0[f],rs); mm=m.Mb[-1]; b=W.Belt(m,rs=np.geomspace(1.,300,900),nb=120); N=fN(R,1.1)[1]
        for nm,op in OP:
            o=op if isinstance(op,float) else np.clip(1-K.FORM[op[2]](K.uvar(op[0],op[1],b.r,b.V,b.fd,b.torb)),.02,1); g=np.linspace(R.min(),R.max(),12); k=np.interp(R,g,[b.pull(o,x,1.1)[1] for x in g]); T[nm,v]=(N+k)*CONV
    for nm,_ in OP:
        c={v:float((((T[nm,v]-Kd)/sg)**2).sum()) for v in K4.VARIANTS}; best=min(c,key=c.get); out[f"{f} {nm}"]=c; x=np.polyfit(R,np.log(T[nm,best]),1)[0]; print(f"{f:9s} {nm:14s} best {c[best]:6.1f} at {best}; all "+" ".join(f"{q:.0f}" for q in c.values())+f"; scale length {-1/x:.2f} kpc (data {-1/np.polyfit(R,np.log(Kd),1,w=Kd/sg)[0]:.2f})",flush=True)
json.dump(out,open(os.path.join(H,"r7_mw43.json"),"w"),indent=1)
