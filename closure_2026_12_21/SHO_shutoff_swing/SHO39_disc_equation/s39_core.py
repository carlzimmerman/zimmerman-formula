"""SHO39 control: is the inner part of the switch the action's field, or just less extra mass near the centre? Set A only.
core r0: round cloud RM-s whose pull is multiplied by R^2/(R^2+r0^2) (no action's field anywhere).   kpc r0 / P: switch to the action's field at r0 kpc, w = 1/(1+(R/r0)^P), finer scales.
round r0: switch from the ROUND RELATION inside to the round cloud outside.   s39_core.py"""
import os,sys,time,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.join(H,"E4_cold_dark_energy")]; os.chdir(H)
import s39_try as Y, s39_fit as F, e4_score as E, s39_attack as A, s39_settle as R
cl=R.CLOUD["s"]
def own(p):
    def f(x):
        q=E.z(x); r=q["R"][None,None]; v=p(x,q,r); g=E.rnd(q); ok=(v>0)&(g>0); return np.where(ok,np.log(np.where(ok,v,1)/np.where(ok,g,1)),x["T"])
    return f
V={}
for r0 in (.5,1.,2.): V[f"cored cloud, core {r0:g} kpc"]=own(lambda x,q,r,r0=r0:q["gN"]+cl(q,r)*r*r/(r*r+r0*r0))
for r0 in (.5,1.): V[f"cored cloud, core {r0:g} Rd"]=own(lambda x,q,r,r0=r0:q["gN"]+cl(q,r)*r*r/(r*r+(r0*x["Rd"])**2))
for r0,P in ((1.,2),(1.5,2),(3.,2),(2.,1),(2.,4)): V[f"action to cloud at {r0:g} kpc, power {P}"]=A.tab(lambda x,q,r,r0=r0,P=P:1/(1+(r/r0)**P))
for r0 in (1.,2.,4.): V[f"round relation to cloud at {r0:g} kpc"]=own(lambda x,q,r,r0=r0:q["gN"]+(E.rnd(q)-q["gN"])/(1+(r/r0)**2)+cl(q,r)*(1-1/(1+(r/r0)**2)))
def job(a): k,z=a; r=Y.one(z,V[k],nb=100); e=sorted(r["each"].values(),reverse=True); return a,r,sum(e[3:])
if __name__=="__main__":
    from multiprocessing import get_context
    J=[(k,z) for k in V for z in A.Z4]
    with get_context("fork").Pool(5) as p: D={a:(r,b) for a,r,b in p.imap_unordered(job,J,chunksize=1)}
    f=open("parts/trials_settle.tsv","a")
    for k in V:
        print(f"{k:38s}",end="")
        for z in A.Z4: r,b=D[(k,z)]; print(f" | {z} {r['gain']:+6.1f} ({b:+6.1f}) act {r['over_action']:+6.1f} T {r['left'][0]:+.2f}+-{r['left'][1]:.2f}",end=""); f.write("\t".join(str(v) for v in [time.strftime("%Y-%m-%d %H:%M"),k,"R control","see name",z,r["n"],r["pts"],round(r["gain"],1),round(r["over_action"],1),round(r["action"],1)]+[round(float(v),3) for v in (*r["size"],*r["left"],r["a0"],*r["q"])])+"\n")
        print(flush=True)
