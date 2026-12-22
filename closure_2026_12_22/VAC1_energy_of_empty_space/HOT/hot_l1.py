"""HOT L1: the heat-factor law b = g(1-exp(-g/A)) against SPARC, with SHO7's reader, cuts and likelihood. Information only; kappa=1/2 FITTED.
MUTATE=1: observed pulls are shuffled among points; the exit code must be 1 (the checks have to fail)."""
import os,sys,json
sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,*[".."]*3))
sys.path.insert(0,os.path.join(ROOT,"closure_2026_12_21","SHO_shutoff_swing","SHO7_shape_test"))
import numpy as np, sho7_core as s7; np.seterr(all="ignore")
from scipy.optimize import minimize_scalar
MUT=os.environ.get("MUTATE")=="1"; TAG="hot_l1_MUTATE" if MUT else "hot_l1"; OUT=[]; J={}
def P(*a):
    s=" ".join(str(x) for x in a); print(s,flush=True); OUT.append(s)
cH={"canonical":s7.C*s7.H0*np.sqrt(s7.OL),"alt":s7.C*s7.H0}
# laws as nu(s), s = b/A, solved on x = g/A
_x=np.exp(np.linspace(-20,18,40001))
def inv(mu): return lambda s,p=None: np.exp(np.interp(np.log(s),np.log(_x*mu(_x)),np.log(_x)))/s
LAWS={"B":lambda s,p=None:.5+np.sqrt(.25+1/s),
      "HOT":inv(lambda x:-np.expm1(-x)),                                    # 1+n
      "COTH":inv(lambda x:np.tanh(x/2)),                                    # 1+2n, x = w/T
      "HELD":inv(lambda x:-np.expm1(-x/np.sqrt(1+(x/(2*np.pi))**2)))}       # 1+n at the temperature of a held body; x = 2 pi g/(cH)
for k,f in LAWS.items(): s7.LAW[k]=f
gal,info=s7.load(); pk=s7.Pack(gal); P("SPARC",info["n_gal"],"galaxies",info["n_pts"],"points")
gN=pk.g+.5*pk.d+.7*pk.b; go=pk.V**2/pk.R*s7.ACC
if MUT: go=np.random.default_rng(1).permutation(go)
res=lambda law,A:np.log10(go)-np.log10(gN)-np.log10(LAWS[law](gN/A))
rms=lambda law,A:np.sqrt(np.mean(res(law,A)**2))
def free(law): r=minimize_scalar(lambda l:rms(law,10**l),bounds=(-12,-9),method="bounded",options=dict(xatol=1e-5)); return 10**r.x,r.fun
def like(law,A,f=None):
    """-2 ln L with nuisances integrated; error floor f free"""
    fn=lambda f:pk.m2lnL(s7.table(law,1.0),np.log10(A),pk.sig("f",f)).sum()
    r=minimize_scalar(fn,bounds=(.01,.15),method="bounded",options=dict(xatol=5e-4)); return r.fun,r.x
def like_free(law,l0):
    r=minimize_scalar(lambda l:like(law,10**l)[0],bounds=(l0-.4,l0+.4),method="bounded",options=dict(xatol=2e-3)); return 10**r.x,r.fun
J["free"]={}
for law in LAWS:
    A,m=free(law); J["free"][law]=[A,m]; P(f"free scale, plain miss: {law:5s} A={A:.4e} rms={m:.5f} dex")
for foot in ("canonical","alt"):
    U=s7.UNIT[foot]; aB=.5*U; A1=cH[foot]/(2*np.pi); R={}
    cand={"B kappa=1/2":("B",aB),"B at A=cH/2pi":("B",A1),"HOT rate g/c":("HOT",A1),"HOT rate 2pi g/c":("HOT",A1/(2*np.pi)),
          "COTH rate g/c (r=1)":("COTH",A1),"HELD-body temperature":("HELD",A1)}
    ref=rms("B",aB); P(f"\n== {foot}: a0(kappa=1/2)={aB:.4e}  cH/2pi={A1:.4e} (kappa {A1/U:.4f})")
    for n,(law,A) in cand.items():
        m=rms(law,A); R[n]=dict(A=A,rms=m,d=m-ref); R[n]["mean"]=float(res(law,A).mean())
        if not MUT: R[n]["m2lnL"],R[n]["f"]=like(law,A)
        P(f"{n:26s} A={A:.3e} rms={m:.5f} minus B={m-ref:+.5f} {'PASS' if m-ref<=.005 else 'FAIL'}  mean resid {R[n]['mean']:+.4f}"+("" if MUT else f"  -2lnL={R[n]['m2lnL']:.1f} (f={R[n]['f']:.3f}) minus B={R[n]['m2lnL']-R['B kappa=1/2']['m2lnL']:+.1f}"))
    # bootstrap over galaxies of the rms difference
    d=res("HOT",A1)**2; e=res("B",aB)**2; ng=pk.N; S=np.array([np.bincount(pk.id,v,minlength=ng) for v in (d,e,np.ones(len(d)))])
    w=np.random.default_rng(7).multinomial(ng,np.ones(ng)/ng,4000); T=w@S.T; q=np.sqrt(T[:,0]/T[:,2])-np.sqrt(T[:,1]/T[:,2])
    R["boot"]=[float(q.mean()),float(q.std()),float(np.mean(q<=.005))]; P(f"bootstrap: difference {q.mean():+.5f} +- {q.std():.5f}; below the line in {np.mean(q<=.005):.3f} of draws")
    J[foot]=R
if not MUT:
    J["like_free"]={}
    for law in LAWS:
        A,m=like_free(law,np.log10(J["free"][law][0])); J["like_free"][law]=[A,m]; P(f"free scale, likelihood: {law:5s} A={A:.4e}, -2lnL={m:.1f}")
    for foot in ("canonical","alt"):
        P(foot,"best-fit scale over cH/2pi: plain",round(J["free"]["HOT"][0]/(cH[foot]/2/np.pi),3),"likelihood",round(J["like_free"]["HOT"][0]/(cH[foot]/2/np.pi),3))
    # scale in star mass: does a common star-mass change favour HOT?
    for Yf in (.8,1.0,1.2,1.4):
        g2=pk.g+Yf*(.5*pk.d+.7*pk.b); rr=lambda law,A:np.sqrt(np.mean((np.log10(go/g2)-np.log10(LAWS[law](g2/A)))**2))
        P(f"star masses x{Yf}: "+"; ".join(f"{f}: B {rr('B',.5*s7.UNIT[f]):.4f} HOT {rr('HOT',cH[f]/2/np.pi):.4f}" for f in ("canonical","alt")))
    P("\nadded after the first run: one common star-mass factor free")
    for f in ("canonical","alt"):
        r=[]
        for law,A in (("B",.5*s7.UNIT[f]),("HOT",cH[f]/2/np.pi)):
            h=lambda F:np.sqrt(np.mean((np.log10(go/(pk.g+F*(.5*pk.d+.7*pk.b)))-np.log10(LAWS[law]((pk.g+F*(.5*pk.d+.7*pk.b))/A)))**2))
            q=minimize_scalar(h,bounds=(.5,2.5),method="bounded")
            def L(F): pk.Yc=.5*F; return like(law,A)[0]
            z=minimize_scalar(L,bounds=(.6,2.2),method="bounded",options=dict(xatol=.01)); pk.Yc=.5; r.append((q.x,q.fun,z.x,z.fun))
        P(f"  {f}: B star factor {r[0][0]:.2f} rms {r[0][1]:.5f} | HOT {r[1][0]:.2f} rms {r[1][1]:.5f}, difference {r[1][1]-r[0][1]:+.5f} || likelihood: B factor {r[0][2]:.2f}, HOT {r[1][2]:.2f}, -2lnL difference {r[1][3]-r[0][3]:+.1f}"); J.setdefault("free_stars",{})[f]=r
# second method: residual in bins, HOT solved by root finding instead of the table
from scipy.optimize import brentq
i=np.arange(0,len(gN),97); A=cH["canonical"]/2/np.pi
t=np.array([brentq(lambda l:l+np.log(-np.expm1(-np.exp(l)))-np.log(gN[k]/A),-30,20) for k in i])
c1=np.max(np.abs(np.exp(t)*A/gN[i]/LAWS["HOT"](gN[i]/A)-1)); P("\ncheck: table against root finder",f"{c1:.1e}")
for lo in np.arange(-12,-8.4,.4):
    k=(np.log10(gN)>=lo)&(np.log10(gN)<lo+.4)
    if k.sum()>10: P(f"log b {lo:.1f}..{lo+.4:.1f} n={k.sum():4d} median miss: "+"; ".join(f"{f[:5]} B {np.median(res('B',.5*s7.UNIT[f])[k]):+.3f} HOT {np.median(res('HOT',cH[f]/2/np.pi)[k]):+.3f}" for f in ("canonical","alt")))
ok=c1<1e-4 and rms("B",.5*s7.UNIT["canonical"])<.25
P("CHECKS","PASS" if ok else "FAIL"); open(os.path.join(HERE,TAG+".out"),"w").write("\n".join(OUT)+"\n"); json.dump(J,open(os.path.join(HERE,TAG+".json"),"w"),indent=1)
sys.exit(0 if ok else 1)
