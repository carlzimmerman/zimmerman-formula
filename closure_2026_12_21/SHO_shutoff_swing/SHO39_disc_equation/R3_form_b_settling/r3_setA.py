"""R3: does the SHAPE of the settling law matter? Set A only (s39_try refuses other galaxies). All forms are half settled at u = 1.
first order: share 1 - 2^(-1/u) (a fixed loss per orbit); second order in orbits: 1/(1+u) ; the rule: 1/(1+u^2) = loss k rho per time, rho the mean total density.
self-encounter: 1/(1+rho_*/(3 rho_c)), rho_c the cloud's own local density (dM_c/dr of RM-s): the equation du/dt = -k rho_c u^2 with nothing else in it."""
import os,sys,time,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path[:0]=[L,os.path.join(L,"E4_cold_dark_energy")]; os.chdir(L); sys.dont_write_bytecode=True
import s39_try as Y, s39_attack as A, s39_settle as R, e4_score as E
G=E.S.G
def own(tau):
    def w(x,q,r):
        rs=3*np.pi/(G*(tau*1e3/R.H0)**2); m=R.CLOUD["s"](q,r)*r*r/G; rr=q["R"]
        if len(rr)<3: return A.sq(R.torb(q,r)/tau)
        d=np.gradient(np.log(np.maximum(m,1e-3)),np.log(rr),axis=2); rc=np.maximum(d,0)*m/(4*np.pi*r**3); return 3*rc/(3*rc+rs)
    return w
V={}
for t in (.01,.02,.04):
    V[f"first order in orbits, tau {t}"]=lambda x,q,r,t=t:1-2**(-t/R.torb(q,r))
    V[f"second order in orbits, tau {t}"]=lambda x,q,r,t=t:1/(1+R.torb(q,r)/t)
    V[f"self-encounter, local cloud density, tau {t}"]=own(t)
V["constant share 0.63 (friction at the rate H)"]=lambda x,q,r:.63+0*q["gN"]
V["the frozen rule, tau 0.02 (known answer)"]=lambda x,q,r:A.sq(R.torb(q,r)/.02)
Z=("clean","clean inside","beyond")
def job(a): n,z=a; r=Y.one(z,A.tab(V[n]),nb=100); e=sorted(r["each"].values(),reverse=True); return a,r,sum(e[3:])
if __name__=="__main__":
    from multiprocessing import get_context
    J=[(n,z) for n in V for z in Z]
    with get_context("fork").Pool(3) as p: D={a:(r,b) for a,r,b in p.imap_unordered(job,J,chunksize=1)}
    with open("parts/trials_R3.tsv","a") as h:
        if h.tell()==0: h.write("\t".join(Y.COLS)+"\n")
        for n,z in J: r,_=D[n,z]; h.write("\t".join(str(v) for v in [time.strftime("%Y-%m-%d %H:%M"),n,"R3 settling forms","see name",z,r["n"],r["pts"],round(r["gain"],1),round(r["over_action"],1),round(r["action"],1)]+[round(float(v),3) for v in (*r["size"],*r["left"],r["a0"],*r["q"])])+"\n")
    for n in V: print(f"{n:48s}"+"".join(f" | {z} {D[n,z][0]['gain']:+6.1f} ({D[n,z][1]:+6.1f} w/o best 3)" for z in Z))
