"""BRC2, information: what a turned sign in D's second factor, and a flattened H, do to the SPARC scores.   python3 -B sign.py -> sign.out   ($BRC2_SCRATCH holds sparc.py's cache)
quick_look/var2.py, function pulls3, gives the 3 (1 - fg) part of D's slope the same sign as the 2/X (a^2 - A2)/(2s) part; the variation gives them opposite signs, and balls.py's pull agrees with the slope of the energy.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import sys; sys.argv = ["x"]
from sparc import *
H = HERE; OUT = open(os.path.join(HERE, "sign.out"), "w")
GG=Q8.load_sparc(); B=[pickle.load(open(os.path.join(SC,f"b{i:03d}.pkl"),"rb"))["base"] for i in range(175)]
nu_=lambda g,a0: law(np.maximum(g,1e-9)/a0)*a0
import balls
src=open(H+"/balls.py").read(); old=balls.Term.pull
def mod(sgn):
    s=src[src.index("    def pull(s, R, z=0., parts=False):"):src.index("def plummer_total")].replace("+ 1.5 * (1 - s.f)",f"{sgn} 1.5 * (1 - s.f)"); ns=dict(np=np,math=math); exec("class X:\n"+s,ns); return ns["X"].pull
kb=kernels()[0]; flat=np.maximum.accumulate(kb.K)
def run(l):
    for f in FOOT:
        for cold in (False,True):
            T=[]
            for b in B:
                t=[]
                for U in NODES: o=pulls(b,U,f,cold=cold); g=o["N"]+(o["c"] if cold else 0)+o["T1"]; ok=(o["N"]>0)&(g>0); t.append(np.where(ok,np.log10(np.where(ok,g,1)/nu_(o["N"],A0K[f])),0))
                T.append(np.array(t))
            r=SP.grade_set(GG,T,FOOT[f],range(175),False,np.random.default_rng(SP.SEED)); print(l,f,"halo+T1" if cold else "T1 alone","rms %.4f U %.2f tilt %+.3f"%(r["S_ex"]["rms"],r["S_ex"]["U_median"],r["t_ex"]),flush=True); print(l,f,"halo+T1" if cold else "T1 alone","rms %.4f U %.2f tilt %+.3f"%(r["S_ex"]["rms"],r["S_ex"]["U_median"],r["t_ex"]),file=OUT,flush=True)
import sparc
run("as written   ")
Term.pull=mod("-"); run("sign of (1-f) turned")
Term.pull=old; K0=(kb.K,kb.I,kb.br); kb.K=flat; kb.I=kb.cum(flat); kb.br=[(0,len(flat)-1)]; run("H flattened  ")
