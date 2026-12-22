"""SYN19: PKW's law (section 1 of its rules) at the Sun: pull toward the plane 1.1 kpc up on RKZ2's census rows, m = 3 and 4, both footings. Own e(u) (syn19_point.py).
python3 -B syn19_sun.py part <row 0-3> [fine] -> $SYN19_SCRATCH/row<n>[_fine].json ; control ; show -> syn19_sun.out
Controls in the same code: extra term switched to 1 must give Newton; e = 1 with w = c or c^2 (not clipped) must give 1/3 and 2/9 of Newton (Int x^n e^-x dx / 3^n); a small ball must give the law.
Information only; adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import os,sys,json,io,contextlib,importlib.util
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,*[".."]*3)); SC=os.environ.get("SYN19_SCRATCH","/tmp"); arg=sys.argv[1:]
import numpy as np
from scipy.special import ive
from scipy.interpolate import CubicSpline
RK=REPO+"/closure_2026_12_07/RKZ2_vertical_bracket_halo_free_rows/rkz2.py"; T={}
for m in (3,4):
    d=np.load(f"{HERE}/e_m{m}.npz"); T[m]=(d["lu"],CubicSpline(d["lu"],d["le"]))
def e_of(u,m):
    """e and u e' ; power laws beyond the table"""
    lu,S=T[m]; x=np.log(np.maximum(u,1e-300)); q=np.clip(x,lu[0],lu[-1]); s=np.where(x<lu[0],-.5,np.where(x>lu[-1],-1.,S(q,1))); e=np.exp(S(q)+s*(x-q)); return e,e*s
def rings(R,S,t):
    """Gaussian of variance t (two axes) averaged over a ring: value, its slope in R, its 2D Laplacian and that Laplacian's slope in R"""
    x=R*S/t; g=np.exp(-(R-S)**2/2/t)/t; i0,i1=ive(0,x),ive(1,x); d=i0-i1; k=g*i0; kR=g*(-(R-S)*i0-S*d)/t                     # d/dR: (-R i0 + S i1)/t
    D=(R*R+S*S)/t; q=((R-S)**2/t-2)/t; L=g*(q*i0+2*x/t*d)                                                                   # mean of (d^2/t^2 - 2/t) G, d^2 = R^2 + S^2 - 2RS cos
    return k,kR,L
def nodes(lo,hi,h,g=.12):
    x=[max(lo,0.)]
    while x[-1]<hi: x.append(x[-1]+min(h,max(g*x[-1],.004)))
    return np.array(x)
def trap(x): w=np.gradient(x); w[0]=(x[1]-x[0])/2; w[-1]=(x[-1]-x[-2])/2; return w
def pull(rho,R0,z0,a0s,Gc,dl=.25,lmin=.02,lmax=800.,step=.35,g=.12,gz=.15,Rm=60.,zm=12.,keep=None):
    """pull toward the plane at (R0,z0) for every law; 'N' extra term = 1, 'c1','c2' the exact controls, then (m,k) m = 3, 4 and footing k"""
    names=["N","c1","c2"]+[(m,k) for m in (3,4) for k in range(len(a0s))]; out={n:0. for n in names}; per=[]
    for l in np.exp(np.arange(np.log(lmin),np.log(lmax)+dl/2,dl)):
        t=l*l; n=int(5.5/step)+1; S=(np.floor(R0/(step*l))+np.arange(-n,n+1)+.5)*step*l; S=S[S>0]; wS=np.where(S<.6*step*l,step*l*11/12,step*l); z=(np.floor(z0/(step*l))+np.arange(-n,n+1)+.5)*step*l; z=z[z>0] if z0<5.6*l else z
        X=nodes(max(S[0]-5.7*l,0),min(S[-1]+5.7*l,Rm),min(.25*l,.6),g); Z=nodes(max(z[0]-5.7*l,0),min(z[-1]+5.7*l,zm),min(.25*l,.25),gz)
        if len(X)<3 or len(Z)<3 or X[0]>=Rm: continue
        XX,ZZ=np.meshgrid(np.maximum(X,1e-4),Z,indexing="ij"); r=rho(XX,ZZ); k,_,L=rings(S[:,None],np.maximum(X,1e-4)[None],t); wX=X*trap(X); a,b=z[:,None]-Z[None],z[:,None]+Z[None]; c0=trap(Z)/np.sqrt(2*np.pi)/l; ea,eb=np.exp(-a*a/2/t),np.exp(-b*b/2/t)
        gz0=(c0*(ea+eb)).T; gz2=(c0*((a*a/t-1)*ea+(b*b/t-1)*eb)/t).T; q=(k*wX)@r@gz0; lap=(L*wX)@r@gz0+(k*wX)@r@gz2; q=np.maximum(q,1e-300); c=-t*lap/3/q
        kk,_,LL=rings(R0,S,t); w=S*wS; dm,dp=z0-z,z0+z; em,ep=np.exp(-dm**2/2/t),np.exp(-dp**2/2/t); cz=step*l/np.sqrt(2*np.pi)/l; d1=-cz*(dm*em+dp*ep)/t; d3=cz*(-(dm**3/t-3*dm)*em-(dp**3/t-3*dp)*ep)/t/t       # first and third z slope of the mirrored Gaussian
        def add(A,B): return -2*np.pi*Gc*2*t*dl*((kk*w)@A@d1+(LL*w)@B@d1+(kk*w)@B@d3)            # d Phi/dz at (R0,z0); ds = 2 l^2 dln l
        v={"N":add(2*q,0*q),"c1":add(q*c,-t/3*q),"c2":add(0*q,-t/3*q*2*c)}
        cp=np.maximum(c,0)
        for m in (3,4):
            for j,a0 in enumerate(a0s): e,ue=e_of(Gc*q*l/a0,m); v[m,j]=add(q*cp**m*((2-m)*e+ue),-t/3*q*e*m*cp**(m-1))
        for n_ in names: out[n_]+=v[n_]
        per.append((l,{str(n_):float(v[n_]) for n_ in names}))
    if keep is not None: keep.extend(per)
    return out
def census():
    k=sys.argv; sys.argv=[RK,REPO,"stage1"]; s=open(RK).read(); s=s[:s.index("def dist(")]; G={"__file__":RK,"__name__":"rkz2"}
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s,RK,"exec"),G)
    sys.argv=k; return G
if __name__=="__main__" and arg[0]=="part":
    G=census(); i=int(arg[1]); fine=len(arg)>2; tag=G["ROWS"][i][1]; rho,_=G["FB"].census_density(tag); ACC=G["ACC"]; a0=[G["A0_SI"][f]/ACC for f in G["FOOT"]]; u=G["KZ_UNIT"]/ACC; keep=[]
    N=-float(G["F"][f"N__{tag}"]["iz"](np.array([[G["R0"],1.1]]))[0])/ACC/u; o=pull(rho,G["R0"],1.1,a0,G["G"],keep=keep,**(dict(dl=.18,lmin=.013,step=.26,g=.09,gz=.11) if fine else {}))
    d=dict(row=G["ROWS"][i][0],newton=N,**{str(k):v/u for k,v in o.items()},below24pc={str(k):sum(p[1][str(k)] for p in keep if p[0]<.024)/u for k in o}); json.dump(d,open(f"{SC}/row{i}{'_fine' if fine else ''}.json","w")); print(d,flush=True)
if __name__=="__main__" and arg[0]=="control":
    O=open(HERE+"/syn19_control.out","w"); Gc=4.30091e-6; M=1e10; sg=.05; law=lambda y:(y+np.sqrt(y*y+4*y))/2; w=0
    for R,z in ((1.,1.),(4.,3.),(10.,10.)):
        rho=lambda A,Z:M*(2*np.pi*sg*sg)**-1.5*np.exp(-(A*A+Z*Z)/2/sg/sg); r=np.hypot(R,z); gN=Gc*M/r**2; a0=[2888.3,3490.6]; v=pull(rho,R,z,a0,Gc,dl=.15,lmin=.02,lmax=3000,step=.3); s=z/r; x=[v[m,k]/s/((law(gN/a)-gN/a)*a) for m in (3,4) for k,a in enumerate(a0)]; w=max(w,max(abs(q-1) for q in x),abs(v["N"]/s/gN-1))
        t=f"ball of 1e10 Msun, width 0.05 kpc, at R {R:g} z {z:g} kpc (g_N/a0 {gN/a0[0]:.3g}): Newton {v['N']/s/gN:.4f}, 3 x control c {3*v['c1']/s/gN:.4f}, 4.5 x control c^2 {4.5*v['c2']/s/gN:.4f}; extra pull over the law's, m 3 {x[0]:.4f} {x[1]:.4f}, m 4 {x[2]:.4f} {x[3]:.4f}"; print(t,flush=True); print(t,file=O,flush=True)
    t=("PASS " if w<.01 else "FAIL ")+f"one small ball gives the law, largest error {w:.1e} (line 0.01)"; print(t); print(t,file=O)
if __name__=="__main__" and arg[0]=="collect": json.dump({f:json.load(open(f"{SC}/{f}")) for f in sorted(os.listdir(SC)) if f.startswith("row")},open(HERE+"/rows.json","w"),indent=0)
if __name__=="__main__" and arg[0]=="show":
    D=json.load(open(HERE+"/rows.json")); O=open(HERE+"/syn19_sun.out","w"); BAD=0
    def P(s): print(s); print(s,file=O)
    P("Pull toward the plane at the Sun, 1.1 kpc up, over 2 pi G [Msun/pc^2]; measured 66.4 +- 2.2; errors above in brackets"); worst=0; fine=0
    for i in range(4):
        d=D[f"row{i}.json"]; worst=max(worst,abs(d["N"]/d["newton"]-1),abs(3*d["c1"]/d["newton"]-1),abs(4.5*d["c2"]/d["newton"]-1)); x={k:d["newton"]+d[f"({k[0]}, {k[1]})"] for k in ((3,0),(3,1),(4,0),(4,1))}
        P(f"{d['row']:13s} Newton {d['newton']:6.2f} | "+" | ".join(f"m = {m}: canonical {x[m,0]:6.2f} ({(x[m,0]-66.4)/2.2:+.1f}), alt {x[m,1]:6.2f} ({(x[m,1]-66.4)/2.2:+.1f})" for m in (3,4))+f" | sizes below 24 pc add {max(abs(v) for k,v in d['below24pc'].items() if k[0]=='('):.3f}")
        P(f"{'':13s} controls over Newton: switched off {d['N']/d['newton']:.4f}, 3 c {3*d['c1']/d['newton']:.4f}, 4.5 c^2 {4.5*d['c2']/d['newton']:.4f}")
        q=D.get(f"row{i}_fine.json")
        if q: fine=max(fine,max(abs(q[k]/d[k]-1) for k in q if k[0]=="(")); P(f"{'':13s} finer grid, extra pull: "+", ".join(f"{k} {d[k]:.3f} -> {q[k]:.3f}" for k in q if k[0]=="("))
    for ok,s in ((worst<.02,f"controls: largest miss {worst:.1e} (line 0.02)"),(0<fine<.01,f"finer grid moves the extra pull by at most {fine:.1e} (line 0.01)")): BAD+=not ok; P(("PASS " if ok else "FAIL ")+s)
    P("ALL PASS" if not BAD else f"{BAD} FAIL")
