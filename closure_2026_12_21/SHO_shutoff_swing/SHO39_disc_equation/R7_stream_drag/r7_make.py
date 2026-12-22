"""R7 step 1: enclosed baryon mass on the solver's whole radial grid (SHO23's mass model, no speeds), and the in-plane pull of rings of unit mass at the data radii.
Stored in ../cache/r7_GALAXY.npz: rf (grid edges, kpc), Mb (5 mass-to-light values, edges), R. Set A only.   r7_make.py PART OF"""
import os,sys,time; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path.insert(0,L); sys.dont_write_bytecode=True; os.chdir(L)
import numpy as np, s39_try as Y, s39_fit as F, sho23_field as SF
a,b=int(sys.argv[1]),int(sys.argv[2]); t0=time.time(); k=0
for n in F.names("A")[a::b]:
    f=os.path.join(L,"cache","r7_"+n+".npz")
    if os.path.exists(f): continue
    m=Y.model(n)
    if m is None: print("no model",n); continue
    M=np.array([np.concatenate([[0],2*(m.Mg+U*m.Md+1.4*U*m.Mb).sum(1).cumsum()]) for U in SF.UN]); np.savez(f+f".{os.getpid()}.npz",rf=m.g.rf,Mb=M,R=m.R); os.replace(f+f".{os.getpid()}.npz",f); k+=1
print(f"{k} galaxies {time.time()-t0:.0f} s")
