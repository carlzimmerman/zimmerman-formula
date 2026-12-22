"""SHO39, second round of the hollow-centre control. Set A only. Factor on the extra pull: R^2/(R^2+c^2).
Which extra is cored (round cloud RM-s or RM-phi, the round relation's own extra, the action's own extra), which length sets the core (disc length, half-mass radius of the baryons inside the last point, kpc),
and a measurement effect that looks the same: every speed lowered by R/sqrt(R^2+c^2) with the round relation as the law.   s39_core2.py"""
import os,sys,time,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.join(H,"E4_cold_dark_energy")]; os.chdir(H)
import s39_try as Y, s39_fit as F, e4_score as E, s39_attack as A, s39_settle as R
from s39_core import own
s,phi=R.CLOUD["s"],R.CLOUD["phi"]; rel=lambda q,r:E.rnd(q)-q["gN"]; act=lambda q,r:q["act"]-q["gN"]
def rhalf(x,q):
    """radius that holds half of the baryon mass inside the last point, mass-to-light 0.5 (from the mean enclosed mass of the round cloud's ingredient: g_N r^2 as a stand-in)"""
    m=np.maximum.accumulate(q["gN"][2,2]*q["R"]**2); return max(np.interp(.5*m[-1],m,q["R"]),.05*q["R"][-1])
def cored(ex,c): return own(lambda x,q,r:q["gN"]+ex(q,r)*r*r/(r*r+c(x,q)**2))
def slow(c): return own(lambda x,q,r:E.rnd(q)*r*r/(r*r+c(x,q)**2))
rd=lambda f:(lambda x,q:f*x["Rd"]); kpc=lambda f:(lambda x,q:f); hm=lambda f:(lambda x,q:f*rhalf(x,q)); V={}
for f in (.25,.35,.7): V[f"cloud s, core {f:g} Rd"]=cored(s,rd(f))
for f in (.35,.5): V[f"cloud phi, core {f:g} Rd"]=cored(phi,rd(f))
for f in (.35,.5): V[f"round relation, core {f:g} Rd"]=cored(rel,rd(f))
V["round relation, core 1 kpc"]=cored(rel,kpc(1.)); V["action, core 0.35 Rd"]=cored(act,rd(.35)); V["action, core 0.5 Rd"]=cored(act,rd(.5))
for f in (.1,.2): V[f"cloud s, core {f:g} r_half"]=cored(s,hm(f))
for f in (.1,.2): V[f"speeds lowered inside {f:g} Rd (measurement)"]=slow(rd(f))
for f in (.2,.4): V[f"speeds lowered inside {f:g} kpc (measurement)"]=slow(kpc(f))
def job(a): k,z=a; r=Y.one(z,V[k],nb=100); e=sorted(r["each"].values(),reverse=True); return a,r,sum(e[3:]),e
if __name__=="__main__":
    from multiprocessing import get_context
    J=[(k,z) for z in A.Z4 for k in V]
    with get_context("fork").Pool(7) as p: D={a:(r,b,e) for a,r,b,e in p.imap_unordered(job,J,chunksize=1)}
    f=open("parts/trials_settle.tsv","a")
    for k in V:
        print(f"{k:46s}",end="")
        for z in A.Z4: r,b,e=D[(k,z)]; print(f" | {z} {r['gain']:+6.1f} ({b:+6.1f}; {sum(v>0 for v in e)}/{len(e)}) act {r['over_action']:+6.1f} T {r['left'][0]:+.2f}+-{r['left'][1]:.2f}",end=""); f.write("\t".join(str(v) for v in [time.strftime("%Y-%m-%d %H:%M"),k,"R control","see name",z,r["n"],r["pts"],round(r["gain"],1),round(r["over_action"],1),round(r["action"],1)]+[round(float(v),3) for v in (*r["size"],*r["left"],r["a0"],*r["q"])])+"\n")
        print(flush=True)
