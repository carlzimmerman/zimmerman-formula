"""W1: which galaxies decide a candidate. python3 w1_who.py KEY SAMPLE"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,"..")); os.chdir(os.path.join(H,".."))
import numpy as np, s39_try as Y; F,C=Y.F,Y.C
k,z=sys.argv[1:3]; tab=Y.load("W1_"+k); r=Y.one(z,tab,nb=50); e=sorted(r["each"].items(),key=lambda q:q[1])
print(k,z,"gain",round(r["gain"],1)); print(" worst",[(n,round(v,1)) for n,v in e[:8]]); print(" best",[(n,round(v,1)) for n,v in e[-4:]])
for n,v in e[:4]:
    x=F.NM[n]; u=C.used(x); t=tab(x)[2,1]/2; i=np.flatnonzero(u); i=i[np.linspace(0,len(i)-1,min(12,len(i))).astype(int)]
    print(n,"inc",round(np.degrees(x["inc"])),"\n   R/Rd ",np.round(x["R"][i]/x["Rd"],1),"\n   cand",np.round(t[i],3),"\n   T/2 ",np.round(x["T"][2,1][i]/2,3))
