"""Blind repeat, test D. python3 -B rp_D.py <can|alt> <case> [N pairs] -> appends one JSON line to parts/<...>.json
Frame: the Milky Way's centre (its own acceleration is taken off every star). Units kpc, km/s, 1e10 Msun."""
from rp_lib import *
from rp_mass import *
import json
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline,PchipInterpolator
G=6.674e-11*1.989e30/3.0857e19/1e6*1e10; ACC=3.0857e19/1e6; A0={"can":9.3603e-11*ACC,"alt":1.1312e-10*ACC}; TU=3.0857e19/1e3/3.15576e13  # Myr
X0=np.array([-1.046,-40.616,-27.537]); V0=np.array([-53.95,-228.51,217.55]); RC={"can":7.08e10,"alt":6.42e10}; SUN=np.array([-8.122,0,.0208])
CL=4.07; 
def lb(v): return [round(float(np.degrees(np.arctan2(v[1],v[0]))),1),round(float(np.degrees(np.arcsin(v[2]/np.linalg.norm(v)))),1)]
CASES={"main":{}, "cloud+":dict(mc=1.25),"cloud-":dict(mc=.75),"mw+":dict(mw=1.1),"mw-":dict(mw=.9),"v+":dict(dv=24),"v-":dict(dv=-24),
 "lmc_only":dict(mc=3.2/4.07),"stream":dict(mc=6.73/4.07),"rcmass":dict(rc=1),"beta05":dict(beta=.5),"turn2":dict(turn=2),"bary":dict(bary=1),
 "wide_cloud":dict(sc=6.),"half":dict(half=1),"dens3":dict(slope=3.),"dens5":dict(slope=5.),"hot":dict(hot=1),
 "hot15":dict(vfac=1.5),"cold05":dict(vfac=.5),"heavy":dict(mc=25/4.07),"null":dict(mc=1e-6),"fine":dict(fine=1),"control_c":dict(newton=1,centre=1),"control":dict(newton=1),"control_a":dict(newton=1,ah=20.),"control_n":dict(newton=1,ah=45.)}
def bodies(ft,o):
    if o.get("newton"):
        a=o.get("ah",30.); r,m=hern(100.,a,400.); mm,s,_=fit(r,m,np.geomspace(1,1200,30)); mm*=100/mm.sum(); r,m=hern(15.,17.,150.); q,t,_=fit(r,m,np.geomspace(1,400,25)); q*=15/q.sum(); return (mm,s),(q,t)
    r,st,g=mw_shell(); st=st*(RC[ft]/5.49e10 if o.get("rc") else 1.); M=(st+g)/1e10
    if o.get("hot"): M=M+.3846*np.minimum(r/50,1)**1.5
    m,s,_=fit(r,M,np.geomspace(.1,60,30)); return (m*o.get("mw",1.),s),(np.array([CL*o.get("mc",1.)/10]),np.array([o.get("sc",3.)]))
def orbit(P,o):
    mu=P.M[1]/sum(P.M); dg=np.geomspace(5,3000,260); F=np.array([P.force(d)[0][0] for d in dg]); sF=CubicSpline(np.log(dg),np.log(F)); red=1/P.M[0]+1/P.M[1]
    if o.get("centre"): F=(P.gN(0,dg)+P.gN(1,dg))/red; sF=CubicSpline(np.log(dg),np.log(F))
    v0=V0*(1+o.get("dv",0.)/np.linalg.norm(V0))
    def rhs(t,y): d=np.linalg.norm(y[:3]); return np.r_[y[3:],-red*np.exp(sF(np.log(d)))*y[:3]/d]

    s=solve_ivp(rhs,(0,-14000/TU),np.r_[X0,v0],method="DOP853",rtol=1e-10,atol=1e-9,dense_output=True,events=[lambda t,y:y[:3]@y[3:]])
    te=s.t_events[0]; ye=s.y_events[0]; dd=np.linalg.norm(ye[:,:3],axis=1); far=[i for i in range(1,len(te)) if dd[i]>dd[i-1]]; peri=[i for i in range(len(te)) if i not in far][0]
    want=o.get("turn",1)-1
    if len(far)>want: i=far[want]; t0=te[i]; yf=ye[i]; cap=False
    else: t0=-(8000/TU); yf=s.sol(t0); cap=True
    if o.get("newton") and t0<-8000/TU: t0=-(8000/TU); yf=s.sol(t0); cap=True
    if o.get("half"): t0=t0/2; yf=s.sol(t0)
    return s.sol,t0,yf,mu,v0,dict(peri=[float(dd[peri]),float(te[peri]*TU)],far=[float(np.linalg.norm(yf[:3])),float(t0*TU)],capped=cap,vfar=float(np.linalg.norm(yf[3:])))
def settled(P,N,rng,beta=0.,slope=4.):
    """pairs (x,v),(-x,-v), equal numbers per ln r in 10..500 kpc with weights; speeds from the energy distribution that keeps the density still"""
    r=np.geomspace(.02,1e6,3000); k=r<2000; g=np.empty_like(r); g[k]=P.one(0,r[k]); gN=G*P.M[0]/r[~k]**2; g[~k]=P.a0*law(gN/P.a0) if P.extra else gN
    lr=np.log(r); sg=CubicSpline(lr,g*r); phi=sg.antiderivative()(lr); phi-=phi[-1]; rho=(r*r+4)**(-slope/2); rho*=(r*r+4)**beta
    d1=np.gradient(np.log(rho),lr)*rho/(g*r)      # d rho/d phi
    if beta==0:
        d2=np.gradient(d1,lr)/(g*r); S=PchipInterpolator(phi,np.log(np.maximum(d2,1e-300))); E=phi[:2850:4]; f=np.empty_like(E)
        for i,e in enumerate(E): qm=np.sqrt(phi[-1]-e); q=np.linspace(0,1,801)**2*qm; f[i]=np.trapz(np.exp(S(np.minimum(e+q*q,phi[-1]))),q)*2
        lf=PchipInterpolator(E,np.log(f))
    else: E=phi[:2850]; lf=PchipInterpolator(E,np.log(-d1[:2850]))
    x=np.exp(rng.uniform(np.log(10),np.log(500),N)); ph=np.interp(np.log(x),lr,phi); vm=np.sqrt(2*(E[-1]-ph)); y=np.linspace(0,1,601)[None]; v=y*vm[:,None]
    p=v**(2 if beta==0 else 1)*np.exp(lf(ph[:,None]+v*v/2)); c=np.cumsum((p[:,1:]+p[:,:-1])/2,1); c=np.c_[np.zeros(N),c]; c/=c[:,-1:]; u=rng.random(N); sp=np.array([np.interp(u[i],c[i],v[i]) for i in range(N)])
    def iso(n): z=rng.uniform(-1,1,n); a=rng.uniform(0,2*np.pi,n); q=np.sqrt(1-z*z); return np.c_[q*np.cos(a),q*np.sin(a),z]
    n=iso(N); t=np.cross(n,iso(N)); t/=np.linalg.norm(t,axis=1)[:,None]
    ct=rng.uniform(-1,1,N) if beta==0 else np.cos(rng.uniform(0,np.pi,N)); X=x[:,None]*n; V=sp[:,None]*(ct[:,None]*n+np.sqrt(1-ct**2)[:,None]*t); w=x**3*(x*x+4)**(-slope/2)
    return np.r_[X,-X],np.r_[V,-V],np.r_[w,w]
def drift(x,v,w,lo,hi,kind="3d"):
    r=np.linalg.norm(x,axis=1); k=(r>lo)&(r<hi)&(w>0); x,v,w,r=x[k],v[k],w[k],r[k]; n=x/r[:,None]; q=np.sqrt(w); I=np.eye(3)
    if kind=="3d":
        # v = u + W x n
        A=np.zeros((len(r),3,6)); A[:,:,:3]=I; 
        for j in range(3): A[:,:,3+j]=np.cross(I[j],n)
        A=(A*q[:,None,None]).reshape(-1,6); b=(v*q[:,None]).ravel()
    else:
        s=x-SUN if kind=="sun" else x; s=s/np.linalg.norm(s,axis=1)[:,None]; A=np.c_[s,np.ones(len(r))]*q[:,None]; b=(v*s).sum(1)*q
    return -np.linalg.lstsq(A,b,rcond=None)[0][:3]
BINS=[(40,50),(50,60),(60,80),(80,120),(40,120),(50,120)]
if __name__=="__main__":
    ft,case=sys.argv[1:3]; N=int(sys.argv[3]) if len(sys.argv)>3 else 8000; o=CASES[case]; np.seterr(all="ignore")
    b0,b1=bodies(ft,o); P=Pair(b0,b1,G,A0[ft],.01,1e9,dens=.4,ng=8,extra=not o.get("newton")); sol,t0,yf,mu,v0,info=orbit(P,o)
    bnd=-mu*(v0-yf[3:]); info.update(ft=ft,case=case,mL=P.M[1],mMW=P.M[0],mu=mu,bound=[float(np.linalg.norm(bnd))]+lb(bnd),N=2*N)
    x,v,w=settled(P,N,np.random.default_rng(5),o.get("beta",0.),o.get("slope",4.)); r0=np.linalg.norm(x,axis=1); x0,vi=x.copy(),v.copy()
    v=v*o.get("vfac",1.)
    if o.get("bary"): v=v+mu*yf[3:]
    fi=o.get("fine"); P.dens=.6 if fi else .25; n=int(np.ceil(-t0*TU/(1.25 if fi else 2.5))); h=-t0/n; red=1/P.M[0]
    def acc(t):
        d=sol(t)[:3]; D_=np.linalg.norm(d); e=d/D_; A=P.gN(1,np.array([D_]))[0] if o.get("centre") else red*P.force(D_)[0][0]; return P.stars(x,D_,e)-A*e,A*e
    x=np.ascontiguousarray(x); a,am=acc(t0); VM=np.zeros(3)
    for i in range(n): VM+=.5*h*am; v+=.5*h*a; x+=h*v; a,am=acc(t0+(i+1)*h); v+=.5*h*a; VM+=.5*h*am
    info["disc_velocity_gained"]=[float(np.linalg.norm(VM))]+lb(VM); r1=np.linalg.norm(x,axis=1); f_=lambda r,vv,k:[float(w[k].sum()),float(np.sqrt((w[k]*(vv[k]**2).sum(1)).sum()/w[k].sum()/3))]
    info["settled_check_40_120"]=f_(r0,vi,(r0>40)&(r0<120))+f_(r1,v,(r1>40)&(r1<120))
    fro=np.where((r0>20)&(r0<250),w,0); half=np.r_[np.arange(N)%2==0]*1; half=np.r_[half,half]
    for nm,ww in (("frozen",fro),("wide",w)):
        for kd in ("3d","gc","sun"):
            for lo,hi in BINS: u=drift(x,v,ww,lo,hi,kd); info[f"{nm}_{kd}_{lo}_{hi}"]=[round(float(np.linalg.norm(u)),2)]+lb(u)
    u=[drift(x,v,fro*(half==j),40,120) for j in (0,1)]; info["star_noise"]=float(np.linalg.norm(u[0]-u[1])/2)
    k=(r0>30)&(r0<150); info["start_sigma_1d"]=float(np.sqrt((w[k]*(vi[k]**2).sum(1)).sum()/w[k].sum()/3))
    os.makedirs(HERE+"/parts",exist_ok=True); json.dump(info,open(f"{HERE}/parts/{ft}_{case}.json","w")); 
    if os.environ.get("SCR"): np.savez(f"{os.environ['SCR']}/{ft}_{case}.npz",x=x,v=v,w=w,r0=r0)
    print({k:info[k] for k in info if k[:4] not in("wide",) and "gc" not in k})
