"""SHO39, lead's own family R: the law's extra mass is real, starts as a round cloud and settles towards the action's static field after a number of orbits. Set A only.
pull = g_N + w (g_action - g_N) + (1 - w) g_cloud, w = share settled, a function of t_orb H0 / tau; t_orb = 2 pi R / V from the round relation (mass model only, no observed speed).
Not a static field equation: a relaxation with one new constant (orbits needed), the static action being its end state. s39_settle.py scan | one CLOUD FORM TAU [gam0]"""
import os,sys,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.join(H,"E4_cold_dark_energy")]; os.chdir(H)
import s39_try as Y, s39_fit as F, e4_score as E
S=E.S; H0=67.4                                                 # km/s/Mpc; pulls in (km/s)^2/kpc
def torb(q,R): return 2*np.pi*np.sqrt(R/E.rnd(q))*H0/1e3      # orbital time times H0 (R in kpc)
FORM=dict(exp=lambda u:np.exp(-u),rat=lambda u:1/(1+u),sq=lambda u:1/(1+u*u),step=lambda u:1/(1+u**4))
CLOUD=dict(phi=lambda q,R:S.G*q["mph"]/R**2,s=lambda q,R:(S.nu_s(E.sph(q,R)/E.AA)-1)*E.sph(q,R))
def settle(cloud,form,tau,flip=False):
    """flip: control, the other way round (settled where orbits are long)"""
    def p(q,R): w=FORM[form](torb(q,R)/tau); w=1-w if flip else w; return q["gN"]+w*(q["act"]-q["gN"])+(1-w)*CLOUD[cloud](q,R)
    return E.tab(p)
def job(a):
    c,f,t,flip,z=a; r=Y.one(z,settle(c,f,t,flip),nb=100); e=sorted(r["each"].values(),reverse=True); return a,r,sum(e[3:])
if __name__=="__main__":
    from multiprocessing import get_context
    if sys.argv[1]=="scan":
        J=[(c,f,t,False,z) for c in ("phi","s") for f in ("exp","sq") for t in (.01,.02,.04) for z in ("clean","clean inside","beyond","all")]+[("phi","exp",.02,True,z) for z in ("clean","clean inside","beyond","all")]
        with get_context("fork").Pool(6) as p: R={a:(r,b) for a,r,b in p.imap_unordered(job,J,chunksize=1)}
        import time; f=os.path.join(H,"parts","trials_settle.tsv"); new=not os.path.exists(f)
        with open(f,"a") as h:
            if new: h.write("\t".join(Y.COLS)+"\n")
            for a in J:
                r,_=R[a]; h.write("\t".join(str(v) for v in [time.strftime("%Y-%m-%d %H:%M"),f"settling, cloud {a[0]}, {a[1]}"+(" flipped" if a[3] else ""),"R relaxation",f"tau={a[2]} FITTED",a[4],r["n"],r["pts"],round(r["gain"],1),round(r["over_action"],1),round(r["action"],1)]+[round(float(v),3) for v in (*r["size"],*r["left"],r["a0"],*r["q"])])+"\n")
        for k in dict.fromkeys(a[:4] for a in J):
            print(f"cloud {k[0]:4s}{k[1]:5s} tau {k[2]:<5g}{'FLIPPED' if k[3] else ''}",end="")
            for z in ("clean","clean inside","beyond","all"): r,b=R[k+(z,)]; print(f" | {z} {r['gain']:+6.1f} ({b:+6.1f} w/o best 3) act {r['over_action']:+6.1f} T {r['left'][0]:+.2f}+-{r['left'][1]:.2f}",end="")
            print()
