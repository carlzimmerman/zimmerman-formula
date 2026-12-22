"""NWT35 quick look: nwt35_halo.py CONCENTRATION v_k/v200,... TAG -> tab_CONCENTRATION_TAG.json"""
# quick look: NFW lump in balance, every cold bit gets one kick v_k (units G = M200 = R200 = 1, v200 = 1), then evolves on its own; no later infall (that would only add)
import numpy as np, sys, json, math
c=float(sys.argv[1]); xs=[float(v) for v in sys.argv[2].split(",")]; rng=np.random.default_rng(3); fb=1/6.41
N=16000; m=lambda y: np.log(1+y)-y/(1+y); rt=1.6
r=np.geomspace(1e-3,60,6000); rho=1/((r*c)*(1+r*c)**2)*np.exp(-np.maximum(r-1,0)/.3); dr=np.gradient(r); Mr=np.cumsum(4*np.pi*rho*r*r*dr); k=1/np.interp(1,r,Mr); rho*=k; Mr*=k; MT=Mr[-1]
phi=-(Mr/r+np.cumsum((4*np.pi*rho*r*dr)[::-1])[::-1]); psi=-phi
o=np.argsort(psi); ps,rs_=psi[o],rho[o]; d1=np.gradient(rs_,ps); E=np.geomspace(ps[0]*1.02,ps[-1]*.999,500); F=np.zeros(500)
for i,e in enumerate(E):
    u=np.linspace(0,math.sqrt(e-ps[0]),800); F[i]=np.trapz(2*np.interp(e-u*u,ps,d1),u)
f=np.maximum(np.gradient(F,E),0)/(math.sqrt(8)*np.pi**2)
u=(np.arange(N)+.5)/N; R0=np.interp(u*Mr[-1],Mr,r); P0=np.interp(R0,r,psi); V=np.zeros(N)
for i in range(N):
    v=np.linspace(0,math.sqrt(2*P0[i]),200); g=v*v*np.interp(P0[i]-v*v/2,E,f,left=0); C=np.cumsum(g); V[i]=np.interp(rng.random()*C[-1],C,v)
mu=rng.uniform(-1,1,N); w0=np.stack([V*mu,V*np.sqrt(1-mu*mu),0*V],1); RG=np.array([.01,.02,.03,.05,.08,.12,.2,.3,.45,.65,1.,2.])
mc=(1-fb)*MT/N; eps=.004
def run(x,T=(3.0,7.0),dt=.0015):
    a=rng.normal(size=(N,3)); a/=np.linalg.norm(a,axis=1)[:,None]; w=w0+x*a; R=R0.copy(); vr=w[:,0].copy(); L=R*np.hypot(w[:,1],w[:,2]); out={}; lg=np.log(r)
    def acc(R):
        o=np.argsort(R); M=np.empty(N); M[o]=mc*(np.arange(N)+.5); return -(M+fb*np.interp(R,r,Mr))*R/(R*R+eps*eps)**1.5+L*L/np.maximum(R,1e-4)**3
    q=np.zeros(len(RG)); nq=0; n=int(T[-1]/dt); marks=[int(t/dt) for t in T]; ac=acc(R)
    for i in range(1,n+1):
        # small-radius bits: sub-stepping by a centrifugal-safe drift: exact free drift in the plane
        vr+=.5*dt*(ac-L*L/np.maximum(R,1e-4)**3); vt=L/R; Rn=np.sqrt((R+vr*dt)**2+(vt*dt)**2); vr=((R+vr*dt)*vr+vt*vt*dt)/Rn; R=np.maximum(Rn,1e-5); ac=acc(R); vr+=.5*dt*(ac-L*L/np.maximum(R,1e-4)**3)
        for t,mk in zip(T,marks):
            if mk-int(.5/dt)<i<=mk and i%10==0: out.setdefault(t,[]).append(np.searchsorted(np.sort(R),RG))
    return {t:np.mean(v,0)*mc for t,v in out.items()}
base=(1-fb)*np.interp(RG,r,Mr); res={}
for x in xs: res[x]={t:(v/base).round(3).tolist() for t,v in run(x).items()}; print(f"c {c} v_k/v200 {x}: "+" | ".join(f"after {t}: "+" ".join(f"{q:.2f}" for q in v) for t,v in res[x].items()),flush=True)
json.dump(dict(RG=RG.tolist(),res={str(k):{str(t):v for t,v in q.items()} for k,q in res.items()}),open(f"tab_{c}_{sys.argv[3]}.json","w"))
