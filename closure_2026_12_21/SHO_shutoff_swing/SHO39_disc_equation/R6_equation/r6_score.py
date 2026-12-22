"""R6 step 2: scores on set A only (s39_try.py), log parts/trials_R6.tsv.   nice -n 10 python3 -B r6_score.py KEY [KEY ...] | list
heat_s_L, heat_phi_L : equation H, start RM-s / RM-phi cloud, l = sqrt(4 D t) = L kpc.   progLAM_L : the same, start laid down when the baryons were round and LAM times larger.
vecF_L : field with a Gauss law (r6_vector.py), closure F.   algebraic_L : action inside, round relation outside.   KEY@g0, @can, @alt : no mass-to-light gradient, a0 held at a footing."""
import os,sys,time; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path[:0]=[L,os.path.join(L,"E4_cold_dark_energy")]; sys.dont_write_bytecode=True; os.chdir(L)
import numpy as np, s39_try as Y, s39_fit as F, s39_settle as Z, e4_score as E
S=E.S; AGE=.95; _c={}
def st(x):
    n=x["n"]
    if n not in _c:
        q=np.load(os.path.join(H,"store",n+".npz")); _c[n]={k:q[k] for k in q.files}
        v=os.path.join(H,"store","vec_"+n+".npz")
        if os.path.exists(v): q=np.load(v); _c[n].update({k:q[k] for k in q.files})
    return _c[n]
def tab(f):
    def t(x): q=E.z(x); p=f(q,st(x),q["R"][None,None]); r=E.rnd(q); ok=(p>0)&(r>0); return np.where(ok,np.log(np.where(ok,p,1)/np.where(ok,r,1)),x["T"])
    return t
def make(key):
    p=key.split("_")
    if p[0]=="heat" or p[0].startswith("prog"): return "relaxing field","l = sqrt(4Dt) FITTED",lambda q,s,R:q["act"]-s["ql"]+s[key]
    if p[0]=="vecF": return "field with a Gauss law, curl part relaxes","l = sqrt(4Dt) FITTED",lambda q,s,R:q["act"]+s[key]
    if p[0]=="algebraic": l=float(p[1]); return "curl part relaxes (upper case: round relation outside)","l FITTED, power 2",lambda q,s,R:(lambda w:w*q["act"]+(1-w)*E.rnd(q))(1/(1+(R/l)**2))
    raise KeyError(key)
if __name__=="__main__":
    for key in sys.argv[1:]:
        t=time.time(); k0,_,op=key.partition("@"); kw=dict(g0=dict(gam=0.),can=dict(la=F.L0),alt=dict(la=F.LALT)).get(op,{}); fam,c,f=make(k0); r=Y.score(key,tab(f),"R6 "+fam,constants=c,log="R6",procs=3,**kw)
        print("   without its best three: "+", ".join(f"{z} {r[z]['gain']-sum(sorted(r[z]['each'].values())[-3:]):+.1f}" for z in r)+f"   ({time.time()-t:.0f} s)",flush=True)
