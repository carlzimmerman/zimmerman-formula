"""W1: score the ceiling on set A. Solved on 3 x 3 of the 25 nodes and filled in by a quadratic in the node numbers of the difference to the action's T. python3 w1_capscore.py RHO_W [RHO_W ...] in units of 126 Msun/kpc^3"""
import os,sys,time
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
import w1_cap as K
os.chdir(os.path.join(H,".."))
import numpy as np, s39_try as Y, sho23_field as SF
S=K.S; ND=[0,2,4]; bad=[]
LG=np.array([[np.prod([(k-m)/(n-m) for m in ND if m!=n]) for n in ND] for k in range(5)])
def table(n,rw):
    f=os.path.join("cache",f"eq_W1_cap{rw:g}_{n}.npz")
    if os.path.exists(f): return
    m=Y.model(n); x=Y.F.NM[n]; d=np.zeros((3,3,len(m.R)))
    for i,u in enumerate(ND):
        U=SF.UN[u]; M=m.Mg+U*m.Md+1.4*U*m.Mb; gN=m.gc[0]+U*m.gc[1]+1.4*U*m.gc[2]; P=None; l=None
        for j,a in enumerate(ND):
            a0=SF.AN[a]/S.ACC; P,l,it,dd,ch,na=K.capped(m.g,M,a0,rw*K.RC0,P=P,lam=l,info=True); g=m.g.gplane(P,m.R)
            if dd>5e-3: bad.append((n,i,j,round(float(dd),4),ch))
            r=S.nu_s(np.maximum(gN,1e-9)/a0)*gN; ok=(g>0)&(gN>0); d[i,j]=np.where(ok,np.log(np.where(ok,g,1)/np.where(ok,r,1)),np.nan)-x["T"][u,a]
    np.savez(f,t=x["T"]+np.einsum("ia,jb,abk->ijk",LG,LG,d))
for w in map(float,sys.argv[1:]):
    t=time.time()
    for n in Y.F.names("A"): table(n,w)
    print(f"ceiling {w:g}: tables {time.time()-t:.0f} s; loosely converged nodes: {bad}",flush=True); bad.clear()
    r=Y.score(f"W1_cap{w:g}",Y.load(f"W1_cap{w:g}"),"ceiling on the extra density",constants=f"rho_w = {w:g} x 126 Msun/kpc^3, FITTED",log="W1",procs=1); print("   clean, three largest gains:",sorted(((round(v,1),n) for n,v in r["clean"]["each"].items()),reverse=True)[:3],flush=True)
