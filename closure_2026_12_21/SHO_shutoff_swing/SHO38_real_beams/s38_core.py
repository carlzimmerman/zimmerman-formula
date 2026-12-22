"""SHO38 core: predicted rotation curves are blurred with the real beam, then compared with the data. Amplitude A: 1 = true disc field, 0 = round relation. Information only; kappa = 1/2 is FITTED.
Two estimators use the same blurring matrix: the lead's (class G here, from SHO37's lead_check37.py) and SHO37's own (s37_core, hooked in s37())."""
import os,sys,warnings
import numpy as np
from scipy.interpolate import RectBivariateSpline,PchipInterpolator
sys.dont_write_bytecode=True; warnings.filterwarnings("ignore",category=RuntimeWarning)
HERE=os.path.dirname(os.path.abspath(__file__)); SW=os.path.dirname(HERE); ROOT=os.path.abspath(os.path.join(SW,"..","..")); DATA=os.path.join(ROOT,"real_research","data"); TAB=os.path.join(SW,"SHO23_disc_field_kappa","tables")
KPC=3.0857e13; LN=np.log(10); L0=np.log(9.3603e-11); LALT=np.log(1.1312e-10); UN=np.log([.2,.32,.5,.8,1.28]); AN=np.log(np.array([.4,.6,.9,1.35,2.025])*1e-10); LANE=(.155,.98)
AG=np.array([-3,-2,-1,0,1,2,3.]); LG=np.log(np.array([.55,.75,.95,1.2,1.5,1.9])*1e-10); RAW=[]
for l in open(os.path.join(DATA,"SPARC_Lelli2016c.mrt")):
    w=l.split()
    if len(w)<18 or not w[1].isdigit(): continue
    n=w[0]; t=os.path.join(TAB,n+".npz")
    if int(w[17])>2 or float(w[5])<30 or not os.path.exists(t): continue
    d=np.loadtxt(os.path.join(DATA,"sparc_data",n+"_rotmod.dat"),ndmin=2); d=d[(d[:,0]>0)&(d[:,1]>0)]; z=np.load(t); sg=np.maximum(z["sig"],.05*z["sig"].max()+1e-6)
    RAW.append(dict(n=n,R=d[:,0],V=d[:,1],e=d[:,2],g=d[:,3]*abs(d[:,3]),d=.5*d[:,4]**2,b=.7*d[:,5]**2,T=z["T"]*LN,sD=float(w[3])/float(w[2]),inc=np.radians(float(w[5])),ei=max(np.radians(float(w[6])),1e-4),Rd=max(float(w[11]),.05),
                    lh=.5*np.log(73/67.4) if int(w[4])==1 else 0.,D=float(w[2]),gas=sg,star=np.maximum(d[:,6],1e-3*d[:,6].max()+1e-6),refs=w[18] if len(w)>18 else ""))
NAME={x["n"]:x for x in RAW}
GRAD=0.
def grad(x,gam=None):
    """log10 factor on the disc mass-to-light ratio: gam dex per disc length, higher inside, pivot at one length, constant beyond three"""
    return -(GRAD if gam is None else gam)*np.clip(x["R"]/x["Rd"]-1,-1,2)
def used(x,cut=None):
    k=np.isfinite(x["T"]).all((0,1))&(abs(x["T"][2,2])<=.3*LN)&(x["g"]+x["d"]+x["b"]>0); return k&cut(x) if cut else k
def neutral(x,k):
    """round relation times half the pattern, catalogue values: only used to see how a line profile is read"""
    g=(x["g"]+x["d"]+x["b"])[k]/x["R"][k]; a=np.exp(L0)*KPC; return np.sqrt((.5+np.sqrt(.25+a/g))*g*x["R"][k])*np.exp(.25*x["T"][2,2][k])
def blur(R,inc,beam,wt,how="mean",v0=None,disp=8.,nx=49,ny=97,az=(0.,),thr=.2,vv=None):
    """speeds read from data with a round beam (FWHM, same unit as R), as a first-order expansion about a template curve v0: read = B v + c. wt = tracer weight at R.
    how = mean, peak or envelope (level thr of the peak, minus the dispersion term) of the line profile at each radius on the major axis; az: azimuths averaged with weight cos^2 (ring fit, variant).
    Between the radii the curve follows a smooth template (PCHIP from zero at the centre) times a ratio interpolated in straight lines. For the mean the expansion is exact. vv (tests only): speeds at R that differ from the template; the reading itself is then returned."""
    n=len(R); s=beam/2.355; ci=max(np.cos(inc),.05); B=np.zeros((n,n)); f=np.zeros(n); sg=disp/np.sin(inc); lev=sg*np.sqrt(-2*np.log(thr)); tp=PchipInterpolator(np.concatenate([[0.],R]),np.concatenate([[0.],v0])); W=np.cos(np.radians(az))**2; W=W/W.sum()
    for i in range(n):
        for th,wa in zip(np.radians(az),W):
            ct,st=np.cos(th),np.sin(th); Ym=min(3*s/ci,1.3*R[-1]+3*s); Y=np.linspace(0,Ym,ny) if th==0 else np.linspace(-Ym,Ym,2*ny-1); x,y=np.meshgrid(R[i]*ct+np.linspace(-3,3,nx)*s,Y,indexing="ij"); yy=y if th==0 else y+R[i]*st; r=np.hypot(x,yy)+1e-9
            w=np.exp(-((x-R[i]*ct)**2+(y*ci)**2)/2/s/s)*np.interp(r,R,wt)*np.where(r>R[-1],np.exp(-(r-R[-1])/(.3*R[-1])),1)
            if th==0: w[:,0]*=.5
            w=(w/w.sum()).ravel(); r=r.ravel(); v=tp(np.minimum(r,R[-1]))*x.ravel()/r; j=np.clip(np.searchsorted(R,r)-1,0,max(n-2,0)); j2=np.minimum(j+1,n-1); u=np.clip((r-R[j])/(R[j2]-R[j]),0,1) if n>1 else np.zeros_like(r); v=v if vv is None else v*((1-u)*(vv/v0)[j]+u*(vv/v0)[j2]); D=lambda q:(np.bincount(j,q*v*(1-u),n)+np.bincount(j2,q*v*u,n))/v0
            if how=="mean": b=D(w); q0=b@v0
            else:
                q=np.arange(v.min()-6*sg,v.max()+6*sg,1.); h=np.histogram(v,np.append(q,q[-1]+1)-.5,weights=w)[0]; m=np.arange(-np.ceil(4*sg),np.ceil(4*sg)+1); p=np.convolve(h,np.exp(-m*m/2/sg/sg),"same"); qa=q[p.argmax()]
                def P(q0): z=(q0-v)/sg; g=w*np.exp(-z*z/2); return g,z
                for _ in range(4): g,z=P(qa); d2=(g*(z*z-1)).sum()/sg**2; qa=qa+np.clip((g*z).sum()/sg/d2,-2,2) if d2<0 else qa
                ga,za=P(qa); pa=ga.sum(); d2=(ga*(za*za-1)).sum()/sg**2
                if how=="peak": q0=qa; b=D(ga*(za*za-1)/sg**2)/d2
                else:
                    qb=q[np.flatnonzero(p>=thr*p.max())[-1]]
                    for _ in range(6): g,z=P(qb); d1=-(g*z).sum()/sg; qb=qb-np.clip((g.sum()-thr*pa)/d1,-3,3)
                    g,z=P(qb); d1=-(g*z).sum()/sg; q0=qb-lev; b=(D(-g*z/sg)-thr*D(-ga*za/sg))/d1
            B[i]+=wa*b/ct; f[i]+=wa*q0/ct
    return (B,f-B@v0) if vv is None else f
def matrix(x,k,b,v0=None,**kw):
    """b: dict with per-point arrays beam (arcsec), how, opt (optical weight), scale (0 to 1) for all radii of the galaxy; returns B, c with read = B v + c"""
    R=x["R"][k]*206.265/x["D"]; n=len(R); M=np.eye(n); c=np.zeros(n); v0=neutral(x,k) if v0 is None else v0; key={}
    for i in range(n):
        q=(float(b["beam"][k][i]),str(b["how"][k][i]),bool(b["opt"][k][i]),float(b["scale"][k][i])); key.setdefault(q,[]).append(i)
    for (bm,how,opt,sc),i in key.items():
        if bm>0 and sc>0: K,o=blur(R,x["inc"],bm,(x["star"] if opt else x["gas"])[k],how,v0,**kw); M[i]=((1-sc)*np.eye(n)+sc*K)[i]; c[i]=sc*o[i]
    return M,c
class G:
    """lead's estimator: Gauss-Newton marginalisation of two mass-to-light ratios, distance and inclination"""
    def __init__(s,x,V=None,cut=None,B=None,ml=.10,k=None):
        k=used(x,cut) if k is None else k; s.ok=k.any(); s.V=(x["V"] if V is None else V)[k]; s.R=x["R"][k]; s.e=x["e"][k]; s.b=[x[q][k]/s.R for q in "gdb"]; s.b[1]=s.b[1]*10**grad(x)[k]; s.T=x["T"][:,:,k]; s.ml=ml*LN; s.x=x; i=np.flatnonzero(k); s.lag=abs(i[:,None]-i[None]); s.B=B; s.k=k
    def true(s,t,A,la):
        yd,yb=np.exp(s.ml*t[0])*s.b[1],np.exp(s.ml*t[1])*s.b[2]; g=np.maximum(s.b[0]+yd+yb,.02*(yd+yb)+1e-9); a=np.exp(la)*KPC; r=np.sqrt(.25+a/g); nu=.5+r; q=1-(a/g)/(2*r*nu)
        u=np.clip(np.interp(UN[2]+s.ml*t[0],UN,np.arange(5)),0,3.999); v=np.clip(np.interp(la,AN,np.arange(5)),0,3.999); i,j=int(u),int(v); u-=i; v-=j; T=(1-u)*((1-v)*s.T[i,j]+v*s.T[i,j+1])+u*((1-v)*s.T[i+1,j]+v*s.T[i+1,j+1])
        inc=max(s.x["inc"]+s.x["ei"]*t[3],.05); M=np.exp(.5*np.log(nu*g*s.R)+.5*A*T+s.x["lh"]+.5*s.x["sD"]*t[2])*np.sin(inc)/np.sin(s.x["inc"])
        return M,M[:,None]*np.stack([.5*q*s.ml*yd/g,.5*q*s.ml*yb/g,np.full(len(M),.5*s.x["sD"]),np.full(len(M),s.x["ei"]/np.tan(inc))],1)
    def curve(s,t,A,la):
        M,J=s.true(t,A,la); return (M,J) if s.B is None else (np.maximum(s.B[0]@M+s.B[1],1.),s.B[0]@J)
    def fit(s,W,A,la,it=8):
        t=np.zeros(4)
        for _ in range(it):
            M,J=s.curve(t,A,la); r=W@(s.V-M); J=W@J; d=np.linalg.solve(J.T@J+np.eye(4),J.T@r-t); m=np.sqrt(d@d); t=t+d*min(1,3/max(m,1e-12))
            if m<1e-4: break
        M,J=s.curve(t,A,la); r=W@(s.V-M); J=W@J; return r@r+t@t+np.linalg.slogdet(J.T@J+np.eye(4))[1],M,t
    def white(s,nz):
        f,r=nz; M=s.V
        for _ in range(3): L=np.linalg.cholesky(np.diag(s.e**2+1e-9)+f*f*np.outer(M,M)*r**s.lag); W=np.linalg.inv(L); M=s.fit(W,.5,L0)[1]
        return W,2*np.log(np.diag(L)).sum()
def table(S,nz=LANE):
    o=np.empty((len(S),len(AG),len(LG)))
    for i,g in enumerate(S): W,_=g.white(nz); o[i]=[[g.fit(W,a,l)[0] for l in LG] for a in AG]
    return o
FA=np.linspace(-3,3,601); FL=np.linspace(LG[0],LG[-1],201)
def best(Z,la=None):
    S=RectBivariateSpline(AG,LG,Z,kx=3,ky=3)
    if la is None: z=S(FA,FL); i,j=np.unravel_index(z.argmin(),z.shape); return FA[i],np.exp(FL[j])
    return FA[S(FA,la)[:,0].argmin()],np.exp(la)
def boot(T,la=None,n=300):
    w=np.random.default_rng(1).multinomial(len(T),np.ones(len(T))/len(T),n); return np.diff(np.percentile([best(np.tensordot(q,T,1),la)[0] for q in w],[16,84]))[0]/2
ZONES={"whole":None,"inside 2 lengths":lambda x:x["R"]<2*x["Rd"],"beyond 2 lengths":lambda x:x["R"]>=2*x["Rd"]}
def sample(beams,V=None,cut=None,names=None,noblur=False):
    """the blurring always uses the whole curve; a cut only removes points from the comparison"""
    o=[]
    for x in RAW:
        if names is not None and x["n"] not in names: continue
        k=used(x)
        if not k.any() or (cut and not (k&cut(x)).any()): continue
        B=None if noblur or beams is None else beams[x["n"]]["M"] if "M" in beams[x["n"]] else matrix(x,k,beams[x["n"]]); g=G(x,None if V is None else V[x["n"]],B=B,k=k)
        if cut: c=cut(x)[k]; g=Cut(g,c)
        o.append(g)
    return o
class Cut(G):
    def __init__(s,g,c): s.__dict__.update(g.__dict__); s.c=c; s.V=g.V[c]; s.e=g.e[c]; s.lag=g.lag[np.ix_(c,c)]
    def curve(s,t,A,la): M,J=G.curve(s,t,A,la); return M[s.c],J[s.c]
