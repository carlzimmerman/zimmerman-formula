"""Lead's independent check of SHO37: amplitude A of (true disc field minus round relation) in SPARC speeds. A = 1 field, A = 0 round.
Own reading of the raw files, own round relation, own Gauss-Newton marginalisation. Shared with the lanes: SHO23's field tables T and, for the calibration, the sealed mock speeds of SHO37.
usage: lead_check37.py ROOT real | noise | mocks PART (PART 0, 1 or 2); ROOT is the top folder of the repository. Output: lead_check37.out"""
import os,sys,json,warnings
import numpy as np
from scipy.optimize import minimize
from scipy.interpolate import RectBivariateSpline
warnings.filterwarnings("ignore",category=RuntimeWarning)
ROOT,STEP=sys.argv[1],sys.argv[2]; SW=os.path.join(ROOT,"closure_2026_12_21","SHO_shutoff_swing"); DATA=os.path.join(ROOT,"real_research","data"); TAB=os.path.join(SW,"SHO23_disc_field_kappa","tables")
KPC=3.0857e13; LN=np.log(10); L0=np.log(9.3603e-11); LALT=np.log(1.1312e-10); UN=np.log([.2,.32,.5,.8,1.28]); AN=np.log(np.array([.4,.6,.9,1.35,2.025])*1e-10); LANE=(.155,.98,0.)
AG=np.array([-3,-2,-1,0,1,2,3.]); LG=np.log(np.array([.55,.75,.95,1.2,1.5,1.9])*1e-10); RAW=[]
for l in open(os.path.join(DATA,"SPARC_Lelli2016c.mrt")):
    w=l.split()
    if len(w)<18 or not w[1].isdigit(): continue
    n=w[0]; t=os.path.join(TAB,n+".npz")
    if int(w[17])>2 or float(w[5])<30 or not os.path.exists(t): continue
    d=np.loadtxt(os.path.join(DATA,"sparc_data",n+"_rotmod.dat"),ndmin=2); d=d[(d[:,0]>0)&(d[:,1]>0)]; h=73/67.4 if int(w[4])==1 else 1.
    RAW.append(dict(n=n,R=d[:,0],V=d[:,1],e=d[:,2],g=d[:,3]*abs(d[:,3]),d=.5*d[:,4]**2,b=.7*d[:,5]**2,T=np.load(t)["T"]*LN,sD=float(w[3])/float(w[2]),inc=np.radians(float(w[5])),ei=max(np.radians(float(w[6])),1e-4),Rd=max(float(w[11]),.05),lh=.5*np.log(h)))
class G:
    def __init__(s,x,V=None,cut=None,ml=.10):
        k=np.isfinite(x["T"]).all((0,1))&(abs(x["T"][2,2])<=.3*LN)&(x["g"]+x["d"]+x["b"]>0)
        if cut: k&=cut(x)
        s.ok=k.any(); s.k=k; s.n=x["n"]; s.V=(x["V"] if V is None else V)[k]; s.R=x["R"][k]; s.e=x["e"][k]; s.b=[x[q][k]/s.R for q in "gdb"]; s.T=x["T"][:,:,k]; s.ml=ml*LN; s.x=x; i=np.flatnonzero(k); s.lag=abs(i[:,None]-i[None])
    def curve(s,t,A,la):
        """predicted speed and its slopes in the four nuisances (disc and bulge mass-to-light, distance, inclination)"""
        yd,yb=np.exp(s.ml*t[0])*s.b[1],np.exp(s.ml*t[1])*s.b[2]; g=np.maximum(s.b[0]+yd+yb,.02*(yd+yb)+1e-9); a=np.exp(la)*KPC; r=np.sqrt(.25+a/g); nu=.5+r; q=1-(a/g)/(2*r*nu)
        u=np.clip(np.interp(UN[2]+s.ml*t[0],UN,np.arange(5)),0,3.999); v=np.clip(np.interp(la,AN,np.arange(5)),0,3.999); i,j=int(u),int(v); u-=i; v-=j; T=(1-u)*((1-v)*s.T[i,j]+v*s.T[i,j+1])+u*((1-v)*s.T[i+1,j]+v*s.T[i+1,j+1])
        inc=max(s.x["inc"]+s.x["ei"]*t[3],.05); M=np.exp(.5*np.log(nu*g*s.R)+.5*A*T+s.x["lh"]+.5*s.x["sD"]*t[2])*np.sin(inc)/np.sin(s.x["inc"])
        return M,M[:,None]*np.stack([.5*q*s.ml*yd/g,.5*q*s.ml*yb/g,np.full(len(M),.5*s.x["sD"]),np.full(len(M),s.x["ei"]/np.tan(inc))],1)
    def fit(s,W,A,la,it=8):
        t=np.zeros(4)
        for _ in range(it):
            M,J=s.curve(t,A,la); r=W@(s.V-M); J=W@J; d=np.linalg.solve(J.T@J+np.eye(4),J.T@r-t); m=np.sqrt(d@d); t=t+d*min(1,3/max(m,1e-12))
            if m<1e-4: break
        M,J=s.curve(t,A,la); r=W@(s.V-M); J=W@J; return r@r+t@t,np.linalg.slogdet(J.T@J+np.eye(4))[1],M
    def white(s,nz):
        f,r,fl=nz; M=s.V
        for _ in range(3): Q=np.diag(s.e**2+(fl*M)**2+1e-9)+f*f*np.outer(M,M)*r**s.lag; L=np.linalg.cholesky(Q); W=np.linalg.inv(L); M=s.fit(W,.5,L0)[2]
        return W,2*np.log(np.diag(L)).sum()
def table(S,nz):
    o=np.empty((len(S),len(AG),len(LG),2))
    for i,g in enumerate(S):
        W,_=g.white(nz); o[i]=[[g.fit(W,a,l)[:2] for l in LG] for a in AG]
    return o
FA=np.linspace(-3,3,601); FL=np.linspace(LG[0],LG[-1],201)
def best(Z,la=None):
    S=RectBivariateSpline(AG,LG,Z,kx=3,ky=3)
    if la is None: z=S(FA,FL); i,j=np.unravel_index(z.argmin(),z.shape); return FA[i],np.exp(FL[j]),S(1.,FL).min()-S(0.,FL).min()
    z=S(FA,la)[:,0]; return FA[z.argmin()],np.exp(la),float(S(1.,la)[0,0]-S(0.,la)[0,0])
def boot(T,la=None,n=300):
    w=np.random.default_rng(1).multinomial(len(T),np.ones(len(T))/len(T),n); return np.diff(np.percentile([best(np.tensordot(q,T,1),la)[0] for q in w],[16,84]))[0]/2
def sample(V=None,**k): return [g for g in (G(x,None if V is None else V[x["n"]],**k) for x in RAW) if g.ok]
if STEP=="real":
    CUT={"whole sample":None,"R < 2 disc lengths":lambda x:x["R"]<2*x["Rd"],"R > 2 disc lengths":lambda x:x["R"]>=2*x["Rd"],"R < 1 disc length":lambda x:x["R"]<x["Rd"],"1 to 3 disc lengths":lambda x:(x["R"]>=x["Rd"])&(x["R"]<3*x["Rd"]),"quoted error up to 10 per cent of V":lambda x:x["e"]<=.1*x["V"]}
    print(f"noise as fitted by the lane {LANE}; {len(RAW)} galaxies. A +- resampling of whole galaxies; in brackets -2 ln L, field minus round"); print(f"{'':38s} {'a0 free':>32s} {'canonical':>24s} {'alt':>24s}")
    for nm,c in CUT.items():
        S=sample(cut=c); T=table(S,LANE).sum(-1); r=[(best(T.sum(0),l),boot(T,l)) for l in (None,L0,LALT)]; print(f"  {nm:36s} "+"  ".join(f"{b[0]:+.2f} +- {s:.2f} ({b[2]:+4.0f})"+(f" a0 {b[1]*1e10:.2f}" if i==0 else "") for i,(b,s) in enumerate(r)),flush=True)
if STEP=="noise":
    S=sample(); X=S[::2]
    def cost(v,fl):
        nz=(v[0],v[1],v[2] if fl else 0.)
        if not(.01<nz[0]<.5 and 0<=nz[1]<.9995 and 0<=nz[2]<.2): return 1e9
        o=0
        for g in X: W,ld=g.white(nz); c,h,_=g.fit(W,.5,L0); o+=c+h+ld
        return o
    print("noise fitted at A = 1/2 on every second galaxy")
    for nm,x0,fl in (("no floor, r up to 0.9995",(.15,.96),0),("floor per point, r up to 0.9995",(.12,.9,.02),1)):
        x0=np.array(x0); q=minimize(cost,x0,args=(fl,),method="Nelder-Mead",options=dict(initial_simplex=[x0]+[x0+d for d in np.diag([.04,.03,.01])[:len(x0),:len(x0)]],xatol=5e-4,fatol=.1,maxfev=70)); nz=(q.x[0],q.x[1],q.x[2] if fl else 0.)
        T=table(S,nz).sum(-1); b=best(T.sum(0)); print(f"  {nm:34s} f {nz[0]:.3f} r {nz[1]:.4f} floor {nz[2]:.3f}: A = {b[0]:+.2f} +- {boot(T):.2f}, a0 {b[1]*1e10:.2f}",flush=True)
    for nz in ((.06,.70,0.),(.155,.98,.03),(.01,0.,.05)): T=table(S,nz).sum(-1); b=best(T.sum(0)); print(f"  held at f {nz[0]} r {nz[1]} floor {nz[2]}: A = {b[0]:+.2f} +- {boot(T):.2f}, a0 {b[1]*1e10:.2f}",flush=True)
    T=table(S,LANE); print(f"  lane's noise, without the volume term of the nuisances: A = {best(T[...,0].sum(0))[0]:+.2f}; with it {best(T.sum(-1).sum(0))[0]:+.2f}")
if STEP=="mocks":
    D=os.path.join(SW,"SHO37_inner_discs"); part=int(sys.argv[3]); s=json.load(open(D+"/mock_sealed_wide.json")); Z=np.load(D+"/mock_speeds_wide.npz"); Z={k:Z[k].astype(float) for k in Z.files}; o=[]
    for j in range(part,24,3): T=table(sample({k:v[j] for k,v in Z.items()}),LANE).sum(-1); b=best(T.sum(0)); o.append((s["kind"][j],b[0],b[1],s["a0"][j])); print("mock",j,"kind",s["kind"][j],f"A {b[0]:+.2f}  a0 {b[1]*1e10:.2f} (true {s['a0'][j]*1e10:.2f})",flush=True)
