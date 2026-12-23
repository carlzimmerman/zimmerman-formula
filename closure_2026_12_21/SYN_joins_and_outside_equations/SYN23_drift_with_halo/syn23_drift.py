"""SYN23: drift of the Milky Way's disc against far halo stars when cold dark energy carries momentum. Rules ../FROZEN_CRITERIA_SYN23.md.
python3 -B syn23_drift.py layout                       the adopted halos -> parts/layout.npz
python3 -B syn23_drift.py k1 | k2 | k2stiff <footing>   checks
python3 -B syn23_drift.py S|H <footing> <row>           one forecast -> parts/<reading>_<footing>_<row>.json   (S first looks for the start with few tracers)
Lengths kpc, speeds km/s, masses Msun. The halo is followed with tracers; cold dark energy is a field component, not a particle. kappa = 1/2 FITTED; footings never pooled."""
import os,sys,json,math,time; os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS","1")
import numpy as np, ctypes as ct; np.seterr(all='ignore')
from scipy.optimize import nnls
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from concurrent.futures import ThreadPoolExecutor
HERE=os.path.dirname(os.path.abspath(__file__)); SC=os.environ["SYN23_SCRATCH"]; REPO=os.path.abspath(HERE+"/../../.."); G=4.30091727e-6; TU=977.7922; NT=int(os.environ.get("SYN23_THREADS","1")); PARTS=HERE+"/parts"
lib=ct.CDLL(SC+"/field4.dylib"); D_=ct.c_double; I_=ct.c_int; P_=np.ctypeslib.ndpointer(float,flags="C")
lib.moments.argtypes=[I_,P_,P_,P_,I_,I_,D_,D_,P_,P_,I_]; lib.pull.argtypes=[I_,P_,P_,I_,I_,D_,D_,P_,P_,P_,I_]; lib.ball.argtypes=[I_,P_,P_,I_,D_,D_,P_,P_,P_,P_,I_]
MMW,MCL=6.672e10,4.07e9; TODAY=(49.0820,68.2,312.7); RQ=np.geomspace(.05,3000,1200); LQ=np.log(RQ); DL=LQ[1]-LQ[0]
# ---- ordinary matter, as SYN22
def mw_ball(f=1.,st=1.):
    r=RQ; disc=lambda m,h:m*(1-(1+r/h)*np.exp(-r/h)); return f*(st*(disc(3.52e10,2.5)+disc(1.0484e10,3.02)+9.23e9*r*r/(r+.7)**2)+disc(1.1883e10,7.5))
def cl_ball(m):
    from scipy.special import erf
    return m*sum(w*(erf(RQ/np.sqrt(2*v))-np.sqrt(2/np.pi/v)*RQ*np.exp(-RQ**2/2/v)) for w,v in ((.6,1.),(.4,9.)))
# ---- the adopted halos (rules 4 and 6), from XJ1's own functions
MASS=dict(mw=MMW,mw_hi=1.1*MMW,mw_lo=.9*MMW,mw_rc_canonical=7.08e10+1.1883e10,mw_rc_alt=6.42e10+1.1883e10,cl=MCL,cl_hi=1.25*MCL,cl_lo=.75*MCL,cl_alone=3.2e9,cl_stream=6.73e9)
def layout():
    XJ=REPO+"/closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface"; src=open(XJ+"/xj1_lens3.py").read(); N={"__file__":XJ+"/xj1_lens3.py","__name__":"lib"}; exec(compile(src[:src.index("# ---------------- JNT2's boundary (main mode), copied")],"p","exec"),N); o={}
    for ft in ("canonical","alt"):
        for k,M in MASS.items():
            X,xs,xta,xf,rM=N["halo"](ft,math.log10(M),0.); _,M3,inf=N["profile_E"](ft,math.log10(M),0.,"k3"); q=rM/3.0857e19; o[f"{ft}_{k}"]=np.asarray(M3(RQ/q),float)*M; o[f"{ft}_{k}_R3"]=float(inf["xset"]*q)
    np.savez_compressed(PARTS+"/layout.npz",**o); [print(k,"R_3",round(float(o[k+"_R3"]),1),"cold mass inside 20, 50, 100, 200 kpc / 1e10",[round(float(np.interp(math.log(r),LQ,o[k]))/1e10,2) for r in (20,50,100,200)]) for k in o if not k.endswith("R3")]
def shape(M,cut,w=.1):
    """density of a layout, joint smoothed over 5 per cent in radius, faded beyond the cut over a tenth of it; returns density and mass"""
    d=np.gradient(M,LQ)/(4*np.pi*RQ**3); d=np.exp(gaussian_filter1d(np.log(np.maximum(d,1e-12)),.05/DL)); d=d*np.where(RQ>cut,np.exp(-(RQ-cut)/(w*cut)),1.); d[RQ>cut*(1+20*w)]=0; y=4*np.pi*RQ**3*d; m=np.concatenate([[y[0]/2],y[0]/2+np.cumsum((y[1:]+y[:-1])/2)*DL]); return d,m
def speeds(ps,ro,K=150,J=420,Q=1200,fine=False):
    """f(E) >= 0, straight lines between K energies, that gives the density ro(ps) back (non-negative least squares on J depths, relative errors). Returns energies, f, mean relative miss of the density, by depth"""
    top=ps[-1]-ps[0]; g=np.geomspace(2e-4,1,K); h=np.geomspace(6e-4,1,J)
    if fine: g=np.unique(np.concatenate([np.geomspace(2e-4,.6,90),1-np.geomspace(1e-6,.4,110),[1.]])); h=np.unique(np.concatenate([np.geomspace(6e-4,.6,260),1-np.geomspace(3e-6,.4,300)])); K=len(g); J=len(h); Q=4000
    E=ps[0]+np.concatenate([[1e-7],g])*top; y=ps[0]+h*top; r=np.exp(np.interp(y,ps,np.log(ro))); t2=((np.arange(Q)+.5)/Q)**2; A=np.zeros((J,K+1))
    for n in range(J):
        e=y[n]-(y[n]-ps[0])*t2; c=np.clip(np.searchsorted(E,e)-1,0,K-1); w=np.clip((e-E[c])/(E[c+1]-E[c]),0,1); u=4*np.pi*(2*(y[n]-ps[0]))**1.5*t2/Q; A[n]=np.bincount(c,u*(1-w),K+1)+np.bincount(c+1,u*w,K+1)
    A/=r[:,None]; z=(A*A).sum(0); z=np.where(z>0,1/np.sqrt(np.maximum(z,1e-300)),0.); f=nnls(A*z,np.ones(J),maxiter=60*K)[0]*z; bad=float(abs(A@f-1).mean()); return speeds(ps,ro,fine=True) if bad>.01 and not fine else (E,f,bad)            # a cusp needs finer energies near the centre (the textbook halos; form B's have none)
def settled(d,m,bar,n,g):
    """places and speeds of n tracers: density d, speeds equal in all directions and settled in the pull of m+bar (f(E) solved so that the density comes back). Lighter tracers near the centre (mass as (r+5 kpc)^0.7), and each has its mirror image, so that the galaxy left alone gives its disc no kick. Returns places, speeds, masses, mean relative miss of the density"""
    n=n//2
    M=m+bar; p=np.concatenate([np.cumsum((G*M[1:]/RQ[1:]+G*M[:-1]/RQ[:-1])[::-1]/2*DL)[::-1],[0.]])+G*M[-1]/RQ[-1]          # psi > 0
    k=d>0; E,f,bad=speeds(p[k][::-1],d[k][::-1])
    wt=(RQ[k]+5)**-.7; dm=np.diff(np.concatenate([[0],m[k]])); cw=np.cumsum(dm*wt); u=(np.arange(n)+g.uniform(size=n))/n*cw[-1]; r=np.exp(np.interp(u,cw,LQ[k])); g.shuffle(r); ma=(r+5)**.7; ma*=m[k][-1]/ma.sum()/2; pr=np.interp(np.log(r),LQ,p); v=np.empty(n); todo=np.arange(n); tab=np.linspace(0,1,120); lg=np.geomspace(RQ[0],RQ[k][-1],400); pt=np.interp(np.log(lg),LQ,p); top=np.array([(np.interp(q*(1-tab**2),E,f,left=0)*tab**2).max() for q in pt])*1.05
    while len(todo): t=g.uniform(size=len(todo)); q=pr[todo]; y=np.interp(q*(1-t*t),E,f,left=0)*t*t; ok=g.uniform(size=len(todo))*np.interp(np.log(r[todo]),np.log(lg),top)<y; v[todo[ok]]=t[ok]*np.sqrt(2*q[ok]); todo=todo[~ok]
    a,b=[(lambda w:w/np.sqrt((w*w).sum(1))[:,None])(g.normal(size=(n,3))) for _ in (0,1)]; X,V=r[:,None]*a,v[:,None]*b; return np.concatenate([X,-X]),np.concatenate([V,-V]),np.concatenate([ma,ma]),bad
# ---- far stars and the measurement, as SYN22 (copied)
def stars(n,seed,M,beta=0.):
    n//=4; g=np.random.default_rng(seed); r=12*np.exp(g.uniform(size=n)*np.log(500/12)); u=g.normal(size=(n,3)); u/=np.sqrt((u*u).sum(1))[:,None]; q=RQ[RQ>8]; y=q**(2*beta-4)*G*M[RQ>8]/q**2; I=np.concatenate([np.cumsum(((y[1:]+y[:-1])/2*np.diff(q))[::-1])[::-1],[0]])/q**(2*beta-4); sr=np.sqrt(np.interp(r,q,I)); w=g.normal(size=(n,3)); rad=(w*u).sum(1)[:,None]*u; X,V=r[:,None]*u,sr[:,None]*(rad+np.sqrt(1-beta)*(w-rad)); return np.concatenate([X,X,-X,-X]),np.concatenate([V,-V,V,-V]),np.tile(1/r,4)
def measure(X,V,W,lo=40.,hi=120.):
    r=np.sqrt((X*X).sum(1)); k=(r>lo)&(r<hi); X,V,W,r=X[k],V[k],W[k],r[k]; n=X/r[:,None]; ph=np.stack([-n[:,1],n[:,0],0*r],1); th=np.cross(ph,n); A=np.concatenate([np.repeat(np.eye(3)[None],len(X),0),ph[:,:,None],n[:,:,None],th[:,:,None]],2); w=np.sqrt(W); c=np.linalg.lstsq((A*w[:,None,None]).reshape(-1,6),(V*w[:,None]).ravel(),rcond=None)[0]; vl=(V*n).sum(1); B=np.concatenate([np.ones((len(X),1)),n],1); b=np.linalg.lstsq(B*w[:,None],vl*w,rcond=None)[0]; return -c[:3],-b[1:]
def plain(X,V,W,lo=40.,hi=120.):
    """the same with only a free turning of the stars taken off (the fit of SYN22's blind repeat)"""
    r=np.sqrt((X*X).sum(1)); k=(r>lo)&(r<hi); X,V,W,r=X[k],V[k],W[k],r[k]; n=X/r[:,None]; q=np.sqrt(W); I=np.eye(3); A=np.concatenate([np.repeat(I[None],len(X),0)]+[np.cross(I[j],n)[:,:,None] for j in range(3)],2); return -np.linalg.lstsq((A*q[:,None,None]).reshape(-1,6),(V*q[:,None]).ravel(),rcond=None)[0][:3]
def lb(v): return float(np.degrees(np.arctan2(v[1],v[0]))),float(np.degrees(np.arcsin(v[2]/np.sqrt(v@v))))
def today():
    import astropy.units as u; from astropy.coordinates import SkyCoord,Galactocentric,CartesianDifferential
    f=Galactocentric(galcen_distance=8.122*u.kpc,z_sun=20.8*u.pc,galcen_v_sun=CartesianDifferential([12.9,245.6,7.78]*u.km/u.s)); c=SkyCoord(ra=78.76*u.deg,dec=-69.19*u.deg,distance=49.59*u.kpc,pm_ra_cosdec=1.910*u.mas/u.yr,pm_dec=.229*u.mas/u.yr,radial_velocity=262.2*u.km/u.s,frame="icrs").transform_to(f); return np.array([c.x.to_value(u.kpc),c.y.to_value(u.kpc),c.z.to_value(u.kpc)]),np.array([c.v_x.to_value(u.km/u.s),c.v_y.to_value(u.km/u.s),c.v_z.to_value(u.km/u.s)])
def frame(x,v): a=x/np.sqrt(x@x); L=np.cross(x,v); L/=np.sqrt(L@L); return np.stack([a,np.cross(L,a),L])
BINS=((20,30),(30,40),(40,50),(50,60),(60,80),(80,120),(50,120),(90,110))
def report(S,T,W,z,u,x,v):
    """S,T stars; z,u disc; x,v Clouds minus disc. Turned so that the Clouds sit where they are on the sky"""
    R=frame(*today()).T@frame(x,v); S,T=(S-z)@R.T,(T-u)@R.T; f,l=measure(S,T,W); p=plain(S,T,W); r=np.sqrt((S*S).sum(1)); return dict(plain=float(np.linalg.norm(p)),plain_toward=lb(p),plain_bins={f"{a}-{b}":float(np.linalg.norm(plain(S,T,W,a,b))) for a,b in BINS},los_bins={f"{a}-{b}":float(np.linalg.norm(measure(S,T,W,a,b)[1])) for a,b in BINS},full=float(np.linalg.norm(f)),los=float(np.linalg.norm(l)),toward=lb(f),toward_los=lb(l),stars=int(((r>40)&(r<120)).sum()),bins={f"{a}-{b}":float(np.linalg.norm(measure(S,T,W,a,b)[0])) for a,b in BINS})
# ---- live run
DRAWN={}
def drawn(d,m,bar,n,seed):
    """the same galaxy asked for twice is drawn once"""
    k=(settled.__name__,n,seed,hash(d.tobytes()),hash(m.tobytes()),hash(bar.tobytes()))
    if k not in DRAWN:
        if len(DRAWN)>60: DRAWN.clear()
        DRAWN[k]=settled(d,m,bar,n,np.random.default_rng(seed))
    X,V,ma,b=DRAWN[k]; return X.copy(),V.copy(),ma,b
class Live:
    def __init__(s,g1,g2,x,v,N,L=4,dt=2.,seed=1,nstar=0,beta=0.,nt=NT):
        """g1,g2: (ball mass profile, halo density, halo mass profile); x,v: Clouds minus Milky Way. Milky Way frame at the start"""
        g=np.random.default_rng(seed); s.b=[g1[0].copy(),g2[0].copy()]; s.mb=np.array([q[-1] for q in s.b]); s.L=L; s.dt=dt/TU; s.nt=nt; s.n=[N,max(int(N*g2[2][-1]/g1[2][-1]*4),8000) if g2[2][-1]>0 else 0]; s.X=[];s.V=[];s.m=[];s.bad=[]
        for (bar,d,m),n in zip((g1,g2),s.n):
            if n==0: s.X.append(np.zeros((0,3)));s.V.append(np.zeros((0,3)));s.m.append(np.zeros(0));continue
            X,V,ma,b=drawn(d,m,bar,n,seed*10+len(s.X)); s.X.append(X);s.V.append(V);s.m.append(ma);s.n[len(s.X)-1]=len(X);s.bad.append(b)
        s.X[1]=s.X[1]+x; s.V[1]=s.V[1]+v; s.c=np.array([np.zeros(3),x],float); s.u=np.array([np.zeros(3),v],float)
        if nstar: s.S,s.T,s.W=stars(nstar,seed+10,g1[0]+g1[2],beta)
        else: s.S,s.T,s.W=np.zeros((0,3)),np.zeros((0,3)),np.zeros(0)
        s.X=[np.ascontiguousarray(q) for q in s.X]; s.nr=130; s.s0=math.log(.25); s.ds=math.log(3000/.25)/(s.nr-1); s.t=0.; s.acc()
    def acc(s):
        nl=(s.L+1)*(s.L+2)//2; s.A=[np.zeros_like(q) for q in s.X]; s.B=np.zeros_like(s.S); f=np.zeros((2,3)); Y=s.X+[s.S]; A=s.A+[s.B]
        for j in (0,1):
            if s.n[j]:
                I=np.zeros((s.nr,nl,2)); O=np.zeros_like(I); c=s.c[j].copy(); lib.moments(s.n[j],s.X[j],s.m[j],c,s.L,s.nr,s.s0,s.ds,I,O,s.nt)
                for y,a in zip(Y,A):
                    if len(y): lib.pull(len(y),y,c,s.L,s.nr,s.s0,s.ds,I,O,a,s.nt)
        F=[]
        for j in (0,1):
            c=s.c[j].copy()
            for i,(y,a) in enumerate(zip(Y,A)):
                if len(y): q=np.zeros(3); lib.ball(len(y),y,c,len(RQ),LQ[0],DL,s.b[j],a,s.m[i] if i<2 else s.W*0,q,s.nt); f[j]-=q
        e=s.c[1]-s.c[0]; d=np.sqrt(e@e); q=G*np.interp(math.log(d),LQ,s.b[0])*s.mb[1]/d**3*e; f[0]+=q; f[1]-=q; s.a=f/s.mb[:,None]
    def step(s):
        h=s.dt; s.u=s.u+h/2*s.a; s.c=s.c+h*s.u; s.T+=h/2*s.B; s.S+=h*s.T
        for j in (0,1): s.V[j]+=h/2*s.A[j]; s.X[j]+=h*s.V[j]
        s.acc(); s.u=s.u+h/2*s.a; s.T+=h/2*s.B
        for j in (0,1): s.V[j]+=h/2*s.A[j]
        s.t+=h*TU
    def P(s): return s.mb@s.u+sum(s.m[j]@s.V[j] for j in (0,1))
    def rel(s): return s.c[1]-s.c[0],s.u[1]-s.u[0]
def sky(x,v): r=np.sqrt(x@x); a=x@v/r; return r,a,np.sqrt(max(v@v-a*a,0))
def fly(s,dtar=TODAY[0],cap=6000.):
    """to the first closest approach and on until the distance of today; returns speeds there and the history"""
    H=[]; low=1e9; P0=s.P(); 
    while s.t<cap:
        s.step(); r,a,b=sky(*s.rel()); H.append((s.t,r,a,b)); low=min(low,r)
        if a>0 and r>=dtar and s.t>200: break
        if a>0 and r>low*1.02 and low>dtar: break
        if low<dtar and r>low+30: break
    z=np.array(H); i=int(np.clip(z[:,1].argmin(),1,len(z)-2)); c=np.polyfit(z[i-1:i+2,0]-z[i,0],z[i-1:i+2,1],2); tm=-c[1]/2/c[0]; vl=float(np.interp(z[i,0]+tm,z[:,0],np.hypot(z[:,2],z[:,3]))); low=float(np.polyval(c,tm))
    p,q=H[-2],H[-1]; w=np.clip((dtar-p[1])/(q[1]-p[1]+1e-9),0,1); return dict(vlow=vl,reached=bool(q[1]>=dtar and low<dtar),vr=p[2]+w*(q[2]-p[2]),vt=p[3]+w*(q[3]-p[3]),low=low,t=q[0],r=q[1],dP=float(np.linalg.norm(s.P()-P0))),H
# ---- rows
LAY=None
def lay(ft,k):
    global LAY
    if LAY is None: LAY=dict(np.load(PARTS+"/layout.npz"))
    return LAY[f"{ft}_{k}"],float(LAY[f"{ft}_{k}_R3"])
ROWS=dict(main={},cl_hi=dict(cl="cl_hi"),cl_lo=dict(cl="cl_lo"),mw_hi=dict(mw="mw_hi"),mw_lo=dict(mw="mw_lo"),slow=dict(vs=1-24/320.085),fast=dict(vs=1+24/320.085),seed2=dict(seed=2),alone=dict(cl="cl_alone"),stream=dict(cl="cl_stream"),rc=dict(mw="rc"),beta=dict(beta=.5),far=dict(far=1.3),r3=dict(cut="R3"),wide=dict(cut=2.),mw250=dict(mwcut=250.),quarter=dict(N=.25),order6=dict(L=6),halfstep=dict(dt=1.),inside=dict(inside=1))
def galaxies(ft,row,D):
    o=ROWS[row]; k=o.get("mw","mw"); k={"rc":"mw_rc_"+ft}.get(k,k); f=MASS[k]/MMW; Mb=mw_ball(f) if o.get("mw")!="rc" else mw_ball(1.,(MASS[k]-1.1883e10)/5.4838e10); Mb*=1; c=o.get("cl","cl"); Cb=cl_ball(MASS[c]); M,R3=lay(ft,k); m,r3=lay(ft,c)
    d,mm=shape(M,o.get("mwcut",400.)); tot=np.interp(math.log(D),LQ,mm+Mb); y=(m+Cb)/RQ**3; rt=float(RQ[np.flatnonzero(y>2*tot/D**3)[-1]]); cut={"R3":r3}.get(o.get("cut"),rt*(o.get("cut") or 1.) if o.get("cut")!="R3" else r3); e,ee=shape(m,cut); return (Mb,d,mm),(Cb,e,ee),rt,cut,R3,r3
def target(row): s=ROWS[row].get("vs",1.); return np.array([TODAY[1]*s,TODAY[2]*s])
def startstate(ft,row,D,vt):
    f=ROWS[row].get("far"); return np.array([D,0,0.]),np.array([0.,vt,0.])
# ---- reading S: look for the start with few tracers, then the full run
def engine():
    """the same run on the graphics chip when SYN23_CHIP=1 (syn23_gpu.py)"""
    if os.environ.get("SYN23_CHIP")!="1": return Live
    import syn23_gpu; return syn23_gpu.Live
def one(ft,row,D,vt,N,vr=0.,nstar=0,nt=NT,L=None,dt=None,seed=None,eng=None):
    o=ROWS[row]; a,b,rt,cut,R3,r3=galaxies(ft,row,D/o.get("far",1.)); s=(eng or engine())(a,b,np.array([D,0,0.]),np.array([vr,vt,0.]),N,L or o.get("L",4),dt or o.get("dt",2.),seed or o.get("seed",1),nstar,o.get("beta",0.),nt); s.info=dict(r_t=rt,cut=cut,R3=[R3,r3],cold=[a[2][-1],b[2][-1]]); return s
def side(fs):
    """side by side on the chip, one after the other otherwise"""
    if os.environ.get("SYN23_CHIP")!="1": return [f() for f in fs]
    import hub; return hub.par(fs)
def search(ft,row,guess,N=120000,log=print,tol=2.5,J=None,full=None,eng=None,known=()):
    """two numbers at the start (distance and sideways speed; for 'far': inward and sideways speed at 1.3 times the distance of the main row) for two speeds today. Few tracers make each run's speeds uncertain by some km/s, so the start is read off a straight-line fit to all runs near the goal"""
    far=ROWS[row].get("far"); T=target(row); p=np.array(guess,float); st=np.array([12.,4.]) if not far else np.array([6.,4.]); D0=None
    if far: D0=json.load(open(f"{PARTS}/S_{ft}_main.json"))["start"][0]*far
    def shot(q,N=N,dt=3.,**k):
        s=one(ft,row,*( (D0,q[1],N,-q[0]) if far else (q[0],q[1],N) ),nt=1,dt=dt,eng=eng,**k); r,H=fly(s); return np.array([r["vr"],r["vt"]])-T,r,s,H
    P=[];E=[];w=[]; k=0; p0=p.copy()
    def even(z):
        """what the straight lines are fitted to: near the turning point the square of the speed outward is even in the start, the speed is not. A run that turns outside today's distance gets the (negative) square it lacks"""
        g=z[1]; q=z[0][0]+T[0]; return np.array([(q*abs(q)-T[0]**2)/2/T[0],z[0][1]]) if g["reached"] else np.array([(-1800*(g["low"]-TODAY[0])-T[0]**2)/2/T[0],g["vlow"]*g["low"]/TODAY[0]-T[1]])
    for q,z in known: P.append(np.array(q,float)); E.append(np.array([((z[0]+T[0])*abs(z[0]+T[0])-T[0]**2)/2/T[0],z[1]])); w.append(1.)
    def add(q,z,wt=1.):
        log(f"  {ft} {row} {len(P)}: start {np.round(q,1)} -> speeds today off by {np.round(z[0],1) if z[1]['reached'] else 'not reached'}, closest {z[1]['low']:.1f}, {z[1]['t']:.0f} Myr",flush=True)
        P.append(np.array(q)); E.append(even(z)); w.append(wt)
    def solve(J):
        """straight lines through the runs nearest to the goal; with the slopes J of the main row as a weak guide"""
        flat=(lambda z:np.c_[z[:,0],z[:,0]*z[:,1]/p0[0]]) if not far else (lambda z:z); vD=0. if far else p0[1]/p0[0]             # distance and turning momentum: straighter than distance and speed
        if J is not None: J=np.c_[J[:,0]-J[:,1]*vD,J[:,1]]
        e=np.array(E); p_=flat(np.array(P)); g=np.exp(-(e**2).sum(1)/2/40**2)*np.array(w); c=(p_*g[:,None]).sum(0)/g.sum(); X=np.c_[np.ones(len(p_)),(p_-c)/st]; k=np.diag([0,.02,.02])*g.sum() if J is not None else np.diag([0,1e-6,1e-6]); B=np.linalg.solve(X.T@(X*g[:,None])+k,X.T@(e*g[:,None])+(k@np.r_[np.zeros((1,2)),(J*st).T] if J is not None else 0)); K=(B[1:]/st[:,None]).T; n=np.linalg.solve(K,-B[0])+c
        if not far: l_=flat(P[-1][None])[0]; n=np.array([np.clip(n[0],l_[0]-60,l_[0]+60),np.clip(n[1],l_[1]-8,l_[1]+8)]); n[1]*=p0[0]/n[0]; K=np.c_[K[:,0]+K[:,1]*vD,K[:,1]]
        return n,K
    pts=[p] if J is not None else [p,p+[st[0],0],p+[0,st[1]],p-[st[0],0],p-[0,st[1]]]
    if not P: 
        for q,z in zip(pts,side([lambda q=q:shot(q) for q in pts])): add(q,z)
    K=J; p=P[-1]
    for it in range(6 if J is not None else 9):
        n,K=solve(J); d=n-p if it else n-P[int(np.argmin([(z*z).sum() for z in E]))]; n=np.maximum(n,[0. if far else 60.,5.]); done=it>1 and abs((n-p)/st).max()<.12; p=n
        if done: break
        add(p,shot(p))
    for tries in range(8):
        z=shot(p,N=full[0],dt=ROWS[row].get("dt",2.),nstar=full[1]); print("  full:",end=""); add(p,z,6.)
        if not z[1]["reached"]: z=(z[0]+999.,)+z[1:]
        if tries==0 or abs(z[0]).max()<abs(keep[0]).max(): keep=z+(p.copy(),)
        if z[1]["reached"] and abs(z[0]).max()<4: break
        p,K=solve(J)
    return keep,K,D0
def forecast(ft,row,N=420000,nstar=96000,guess=None,J=None):
    t0=time.time(); f=ROWS[row].get("N",1.); far=ROWS[row].get("far"); (e,r,s,H,p),J,D0=search(ft,row,guess,J=J,full=(int(N*f),nstar))
    x,v=s.rel(); out=report(s.S,s.T,s.W,s.c[0],s.u[0]+getattr(s,"w",np.zeros((2,3)))[0],x,v); q=np.sqrt(((s.X[1]-s.c[1])**2).sum(1)); q0=np.sqrt(((s.X[0]-s.c[0])**2).sum(1))
    out.update(reading="S",footing=ft,row=row,start=[D0,p[1],-p[0]] if far else [p[0],p[1],0.],ends=r,off=[float(z) for z in e],info=s.info,clouds_mass_inside_33_50_100=[float(s.m[1][q<k].sum()+s.mb[1]) for k in (33,50,100)],mw_cold_inside_50_100=[float(s.m[0][q0<k].sum()) for k in (50,100)],momentum=r["dP"]/((s.m[1][q<50].sum()+s.mb[1])*324.),tracers=s.n,J=J.tolist(),seconds=time.time()-t0,path=[[round(z,1) for z in h] for h in H[::20]])
    json.dump(out,open(f"{PARTS}/S_{ft}_{row}.json","w"),default=float); print("S",ft,row,{k:(round(z,1) if isinstance(z,float) else z) for k,z in out.items() if k not in ("path","J","info")},flush=True); return out
# ---- reading H: stiff balls
def stiff(M1,d2,M2):
    """pull between two stiff round balls at distance d: ball 2's mass in the field of ball 1; the same both ways"""
    R=np.geomspace(20,1500,220); mu,w=np.polynomial.legendre.leggauss(48); k=d2[1]>0; r=RQ[k][::3]; dm=np.diff(np.concatenate([[0],np.interp(np.log(r),LQ,d2[1])])); F=[]
    for D in R: q=np.sqrt(r[:,None]**2+D*D+2*r[:,None]*D*mu); g=G*np.interp(np.log(q),LQ,M1)/q**3*(D+r[:,None]*mu); F.append(float((dm*(g*w).sum(1)/2).sum()))
    return CubicSpline(np.log(R),np.log(F)),R
def stiffrun(M1,M2,row="main",nstar=96000,seed=1,beta=0.,far=None,dt=1.,back=None,shortcut=False,push=False):
    """path back from today to the last farthest point (or 'back' Myr), then stars forward. M1, M2: whole mass inside r of each ball"""
    m1,m2=M1[-1],M2[-1]; S_,R=stiff(M1,(None,M2),None); F=lambda d:math.exp(float(S_(math.log(d)))); h=-dt/TU; T=target(row); x=np.array([TODAY[0],0,0.]); v=np.array([T[0],T[1],0.]); q=(1/m1+1/m2); a=lambda x:(lambda d:-F(d)*q*x/d)(np.sqrt(x@x)); A=a(x); P=[(x,v)]; rs=[TODAY[0]]; turn=None
    for k in range(9000):
        v=v+h/2*A; x=x+h*v; A=a(x); v=v+h/2*A; P.append((x,v)); rs.append(np.sqrt(x@x))
        if back and k*dt>=back: break
        if not back and len(rs)>200 and rs[-1]<rs[-2]: break
    P=P[::-1]; f=m2/(m1+m2); X,V,W=stars(nstar,seed,M1,beta); X=X-f*P[0][0]; V=V-f*P[0][1]; X,V=[np.ascontiguousarray(z) for z in (X,V)]
    def acc(k):
        B=np.zeros_like(X); s=np.zeros(3)
        for M,c in ((M1,-f*P[k][0]),(M2,(1-f)*P[k][0])): lib.ball(len(X),X,np.ascontiguousarray(c),len(RQ),LQ[0],DL,np.ascontiguousarray(M),B,W,s,NT)
        if push: d=np.sqrt(P[k][0]@P[k][0]); B+=(F(d)/m1-G*np.interp(math.log(d),LQ,M2)/d**2)*P[k][0]/d            # addendum A2: the far stars take the push that keeps the disc in the middle of its ball
        return B
    st=2; H=st*dt/TU; B=acc(0); last=0
    for k in range(st,len(P),st): V+=H/2*B; X+=H*V; B=acc(k); V+=H/2*B; last=k
    x,v=P[last]; return report(X,V,W,-f*x,-f*v,x,v),max(rs),len(P)*dt
def held(ft,row,push=False):
    t0=time.time(); o=ROWS[row]; D=250.
    for it in range(12):
        a,b,rt,cut,R3,r3=galaxies(ft,row,D); 
        if o.get("inside"): a=(a[0],)+shape(lay(ft,"mw")[0],R3,.02); b=(b[0],)+shape(lay(ft,"cl")[0],r3,.02)
        M1,M2=a[0]+a[2],b[0]+b[2]; S_,R=stiff(M1,(None,M2),None); E=.5*(target(row)@target(row)); q=1/M1[-1]+1/M2[-1]; L=TODAY[0]*target(row)[1]; dd=np.geomspace(TODAY[0],1400,3000); w=np.concatenate([[0],np.cumsum((np.exp(S_(np.log(dd)))[1:]+np.exp(S_(np.log(dd)))[:-1])/2*np.diff(dd))])*q; k=np.flatnonzero(2*(E-w)-L*L/dd**2<0); Dn=dd[k[0]] if len(k) else 1400.
        if abs(Dn-D)<.5: break
        D=.5*(D+Dn)
    out,Dm,T=stiffrun(M1,M2,row,seed=o.get("seed",1),beta=o.get("beta",0.),push=push); out.update(reading="H+" if push else "H",footing=ft,row=row,start=[Dm],time=T,masses=[M1[-1],M2[-1]],r_t=rt,cut=cut,seconds=time.time()-t0); json.dump(out,open(f"{PARTS}/{'Hp' if push else 'H'}_{ft}_{row}.json","w"),default=float); print("H",ft,row,{k:(round(z,1) if isinstance(z,float) else z) for k,z in out.items()},flush=True); return out
# ---- checks
def hern(m,a,cut): M=np.where(RQ<cut,m*RQ**2/(RQ+a)**2,m*cut**2/(cut+a)**2); d=np.where(RQ<cut,m*a/(2*np.pi*RQ*(RQ+a)**3),0.); return d,M
def k1(ft,N=420000):
    a,b,*_=galaxies(ft,"main",300.); z=(np.zeros_like(RQ)+1e-3,np.zeros_like(RQ),np.zeros_like(RQ)); s=engine()(a,z,np.array([5000.,0,0]),np.zeros(3),N,nstar=48000); inside=lambda:np.array([s.m[0][((s.X[0]-s.c[0])**2).sum(1)<r*r].sum() for r in (20,50,100,200)]); i0=inside(); drift=[]; prof=[]
    while s.t<3000:
        s.step()
        if int(s.t)%300<2: s.P(); f,l=measure(s.S-s.c[0],s.T-s.u[0],s.W); drift.append(round(float(np.linalg.norm(f)),2)); prof.append((inside()/i0).round(3).tolist())
    o=dict(footing=ft,bad=s.bad,drift=drift,mass_ratio=prof,passes=bool(max(drift)<1.5 and abs(np.array(prof)-1).max()<.04)); json.dump(o,open(f"{PARTS}/k1_{ft}.json","w")); print("K1",o,flush=True)
def rough(d,m,bar,n,g):
    """SYN22's textbook halos as SYN22 drew them: speeds from round balance as bell curves, held below 0.95 of the escape speed; equal masses, no mirror images"""
    A,mm,cut=(35.,1e12,300.) if m[-1]>3e11 else (17.,1.5e11,100.); M=lambda r:mm*r*r/(r+A)**2; f=M(cut)/mm; u=np.sqrt(g.uniform(size=n)*f); r=A*u/(1-u); q=np.geomspace(.05,cut,1500); D=1/(q*(q+A)**3); y=D*G*M(q)/q**2; I=np.concatenate([np.cumsum(((y[1:]+y[:-1])/2*np.diff(q))[::-1])[::-1],[0]])/D; s=np.sqrt(np.interp(r,q,I)); e=g.normal(size=(n,3)); e/=np.sqrt((e*e).sum(1))[:,None]; w=g.normal(size=(n,3))*s[:,None]; v=np.sqrt((w*w).sum(1)); ve=.95*np.sqrt(2*G*mm/(r+A)); w*=np.minimum(1,ve/v)[:,None]; return e*r[:,None],w,np.full(n,f*mm/n),0.
def k2():
    """SYN22's textbook control: Hernquist 1e12 (35 kpc, cut 300) and 1.5e11 (17 kpc, cut 100), path run back 2 Gyr by SYN22's shortcut; light balls mark the two centres. With SYN22's own starting speeds (graded, like with like), and with this program's"""
    import syn23_drift as mod                                    # the chip version draws its halos from this module, not from the running script
    mM,aM,mL,aL=1e12,35.,1.5e11,17.; gb=lambda m,a,d:G*m/(d+a)**2; h=-1/TU; x=np.array([TODAY[0],0,0]); v=np.array([TODAY[1],TODAY[2],0.]); A=lambda x:(lambda d:-(gb(mM,aM,d)+gb(mL,aL,d))*x/d)(np.sqrt(x@x)); a=A(x); own=mod.settled; O={}
    for k in range(2000): v=v+h/2*a; x=x+h*v; a=A(x); v=v+h/2*a
    for how,f,seed in (("syn22_speeds",rough,1),("syn22_speeds_2",rough,2),("syn22_speeds_3",rough,3),("syn22_speeds_4",rough,4),("own_speeds",own,1)):
        mod.settled=f; s=mod.engine()((cl_ball(1e9),)+hern(mM,aM,300.),(cl_ball(2e8),)+hern(mL,aL,100.),x,v,600000,nstar=96000,seed=seed); mod.settled=own; r,H=fly(s,49.6); y,w=s.rel(); o=report(s.S,s.T,s.W,s.c[0],s.u[0],y,w); q=((s.X[0]-s.c[0])**2).sum(1); o.update(ends=r,momentum=r["dP"]/(mL*300),mass_inside_100_end_over_start=float(s.m[0][q<1e4].sum()/(mM*(100/135)**2))); O[how]=o
    D=[O[k] for k in O if k.startswith("syn22")]; F,Z=[[d[k] for d in D] for k in ("full","los")]; O.update(wanted=[28.1,31.7],mean=[float(np.mean(F)),float(np.mean(Z))],scatter=[float(np.std(F,ddof=1)),float(np.std(Z,ddof=1))],passes=bool(abs(np.mean(F)-28.1)<3 and abs(np.mean(Z)-31.7)<3)); json.dump(O,open(PARTS+"/k2.json","w"),default=float); print("K2",O["passes"],O["mean"],O["scatter"],[(k,round(O[k]["full"],1),round(O[k]["los"],1),round(O[k]["plain"],1),round(O[k]["mass_inside_100_end_over_start"],3)) for k in O if "speeds" in k],flush=True)
def k2stiff():
    """the blind repeat's stiff textbook balls: 1e12 (30 kpc, cut 400) and 1.5e11 (17 kpc, cut 150) gave 2.7 +- 1.0, by the line of sight from the Sun 4.9; and SYN22's live set-up made stiff"""
    o={}
    for k,(a1,c1,a2,c2,bk) in dict(repeat=(30.,400.,17.,150.,6000.),repeat_two_gyr=(30.,400.,17.,150.,2000.),live_setup=(35.,300.,17.,100.,2000.)).items(): r,D,T=stiffrun(hern(1e12,a1,c1)[1],hern(1.5e11,a2,c2)[1],back=bk); o[k]=dict(r,start=D,time=T)
    o.update(wanted=2.7,passes=bool(abs(o["repeat"]["plain"]-2.7)<1.5),note="the 2.7 was measured with the plain fit, so that is what is compared"); json.dump(o,open(PARTS+"/k2stiff.json","w"),default=float); print("K2 stiff",o,flush=True)
if __name__=="__main__" and len(sys.argv)>1 and sys.argv[1]!="x":
    a=sys.argv[1:]
    if a[0]=="layout": layout()
    if a[0]=="k1": k1(a[1])
    if a[0]=="k2": k2()
    if a[0]=="k2stiff": k2stiff()
    if a[0] in ("H","H+"): [held(a[1],r,push=a[0]=="H+") for r in a[2:]]
    if a[0]=="S":
        for r in a[2:]:
            m=f"{PARTS}/S_{a[1]}_main.json"; g=json.load(open(m)) if r!="main" and os.path.exists(m) else None
            if g and r in ("quarter","order6","halfstep","seed2","beta"): forecast(a[1],r,guess=g["start"][:2],J=np.array(g["J"]))
            else: forecast(a[1],r,guess=[float(z) for z in os.environ.get("SYN23_GUESS","260,60").split(",")] if g is None else ([60.,g["start"][1]*.8] if r=="far" else g["start"][:2]),J=None if (g is None or r=="far") else np.array(g["J"]))
