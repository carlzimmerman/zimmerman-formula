"""SYN20 P2, P3, P10: two bodies and small ripples. python3 -B syn20_two.py [MUTATE] -> syn20_two.out. No data. Units G = a0 = 1.
Bodies are Gaussian balls. For every size all maxima of the smoothed matter on the line through both are found; the potential is the full variation: density, curvatures, shift of the peak."""
import sys,numpy as np
import syn20_lib as B
from syn20_lib import E_n,HERE,law,xlaw
MUTATE="MUTATE" in sys.argv; O=open(HERE+"/syn20_two"+("_MUTATE" if MUTATE else "")+".out","w"); BAD=0
if MUTATE: B.MUT=2/3
def P(t): print(t,flush=True); print(t,file=O,flush=True)
def ck(ok,t):
    global BAD; BAD+=not ok; P(("PASS " if ok else "FAIL ")+t)
def field(x,s,M,X,V):
    """rho, d, d2, transverse d2, d3, d of transverse d2 on the line at x, for Gaussian balls (mass, place, variance)"""
    d=x[...,None]-X; v=s+V; g=M*(2*np.pi*v)**-1.5*np.exp(-d*d/2/v); f=lambda w:(w*g).sum(-1); return f(1.),f(-d/v),f(d*d/v**2-1/v),f(-1/v),f(-d**3/v**3+3*d/v**2),f(d/v**2)
def peaks(s,M,X,V):
    w=np.sqrt(s+V.min()); lo,hi=X.min()-.5*w,X.max()+.5*w; x=np.unique(np.concatenate([np.linspace(lo,hi,1200)]+[c+w*np.linspace(-3,3,1200) for c in X])); x=x[(x>=lo)&(x<=hi)]
    f1=field(x,s,M,X,V)[1]; k=np.where((f1[:-1]>0)&(f1[1:]<=0))[0]; out=[]
    for a,b in zip(x[k],x[k+1]):
        for _ in range(60):
            c=(a+b)/2
            if field(np.array(c),s,M,X,V)[1]>0: a=c
            else: b=c
        out.append((a+b)/2)
    return np.array(out)
def terms(xp,s,M,X,V):
    r,_,hp,ht,h3,dt=field(np.array(xp),s,M,X,V); D=-s**3*hp*ht**2/r**3; e,n=E_n(r*np.sqrt(s),1); return r,hp,ht,D,r*r*s**1.5*e,n,D*(h3/hp+2*dt/ht)
def phi(y,S,dl,M,X,V):
    """extra potential at points y (N,2): along the line, across"""
    o=np.zeros(len(y))
    for s in S:
        for xp in peaks(s,M,X,V):
            r,hp,ht,D,F,n,dD=terms(xp,s,M,X,V)
            if D<=0: continue
            a=xp-y[:,0]; q=y[:,1]**2; g=(2*np.pi*s)**-1.5*np.exp(-(a*a+q)/2/s); o-=s*dl*F*g*(D*(n-3)/r+D*((a*a/s-1)/s/hp+(q/s-2)/s/ht)+dD/hp*a/s)
    return o
def energy(S,dl,M,X,V):
    U=0.
    for s in S:
        for xp in peaks(s,M,X,V): t=terms(xp,s,M,X,V); U-=s*dl*t[4]*max(t[3],0)
    return U
mu,wm=np.polynomial.legendre.leggauss(10)
def mean_pull(S,dl,M,X,V,eps=2e-3):
    n=len(mu); r=np.repeat([1+eps,1-eps],n); m=np.tile(mu,2); f=phi(np.stack([r*m,r*np.sqrt(1-m*m)],1),S,dl,M,X,V); return ((f[:n]-f[n:])/2/eps*wm).sum()/2
one=lambda *a:np.array(a,float); grid=lambda a,b,d:np.exp(np.arange(np.log(a),np.log(b),d))
if __name__=="__main__":
    dl=.04; v=.01
    if not MUTATE:
        S=grid(1e-6,1e5,dl); g=mean_pull(S,dl,one(1.),one(0.),one(1e-4)); ck(abs(g/xlaw(1.)-1)<3e-3,f"one small body alone gives the law: {g/xlaw(1.):.5f} (a ball of width 0.01 at distance 1; of width 0.1: 1.013, its own size)")
        # the potential against a brute difference of the energy: move a test speck
        M,X,V=one(1.,30.),one(0.,10.),one(v,v); S=grid(1e-2,1e4,.02); m=1e-4; bad=0.
        for y in (one(1.5),one(4.),one(-3.)):
            a=(energy(S,.02,one(1.,30.,m),one(0.,10.,y[0]),one(v,v,1.))-energy(S,.02,one(1.,30.,1e-30),one(0.,10.,y[0]),one(v,v,1.)))/m
            zz,ww=np.polynomial.hermite_e.hermegauss(20); qq,wq=np.polynomial.laguerre.laggauss(20); pts=np.array([(y[0]+i,np.sqrt(2*j)) for i in zz for j in qq]); w=np.array([i*j for i in ww/np.sqrt(2*np.pi) for j in wq]); b=(phi(pts,S,.02,M,X,V)*w).sum(); bad=max(bad,abs(a/b-1)); P(f"   potential at {y[0]:+.1f} from the variation {b:+.6f}, from the energy of a small speck {a:+.6f}")
        ck(bad<.02,f"the potential is the variation of the energy, within {bad:.1e}")
        P("P2. Change of the body's mean extra pull at r = 1 when a host is added, host's own field taken off, per cent; H = host's Newtonian pull over the body's there"); worst=9; far=0
        for y in (.01,1.):
            for H in (.1,1.,10.):
                c=[]
                for D_ in (10.,30.,100.):
                    S=grid(1e-4,400*D_**2,dl); Mh=H*y*D_**2; both=mean_pull(S,dl,one(y,Mh),one(0.,D_),one(v,v)); host=mean_pull(S,dl,one(Mh),one(D_),one(v)); lone=mean_pull(S,dl,one(y),one(0.),one(v)); c.append(100*((both-host)/lone-1))
                sl=np.log(abs(c[0])/max(abs(c[2]),1e-9))/np.log(10); worst=min(worst,sl); far=max(far,abs(c[2])); q=np.sqrt(y**2+(H*y)**2-2*y*H*y*mu); nu=law(q)/q-1; e0=law(H*y)/(H*y)-1; pt=((nu*(y-H*y*mu)+e0*H*y*mu)*wm).sum()/2
                P(f"   y {y:5.2f} H {H:5.1f}: D = 10, 30, 100 r: "+", ".join(f"{k:+8.3f}" for k in c)+f" ; steepness {sl:.2f} ; the law read at one point {100*(pt/xlaw(y)-1):+.0f} at every D")
        ck(worst>=1.5 and far<=1,f"P2: the change falls at least as D^-{worst:.2f} (line 1.5) and is at most {far:.3f} per cent at 100 r (line 1)")
    P("P3. Force between two bodies at low pulls over (2/3) sqrt(G a0) [(M + m)^1.5 - M^1.5 - m^1.5]/D"); w=0
    for q in (1.,.1,.01):
        M=1e-6; D_=1.; S=grid(1e-6,1e6,.01); U=lambda d:energy(S,.01,one(M,q*M),one(0.,d),one(1e-6,1e-6)); f=(U(D_*1.03)-U(D_/1.03))/(2*np.log(1.03)*D_); e=2/3*((M+q*M)**1.5-M**1.5-(q*M)**1.5)/D_; w=max(w,abs(f/e-1)); P(f"   m/M {q:5.2f}: {f/e:.4f}")
    ck(w<.02,f"P3: within {w:.1e} of the formula (line 0.02)")
    if not MUTATE:
        n=64; rng=np.random.default_rng(20); k=2*np.pi*np.fft.fftfreq(n); K=np.stack(np.meshgrid(k,k,k,indexing="ij")); k2=(K**2).sum(0); W=np.fft.fftn(rng.normal(size=(n,)*3))*(k2>0)*np.exp(-k2*2); W/=np.fft.ifftn(W).real.std(); es=np.array([.01,.02,.05,.1]); U=np.zeros(4)
        for s in (2.,4.,8.,16.):
            Ws=W*np.exp(-k2*s/2); d=np.fft.ifftn(Ws).real; pk=np.ones(d.shape,bool)
            for a in np.ndindex(3,3,3):
                b=tuple(i-1 for i in a)
                if any(b): pk&=d>np.roll(d,b,(0,1,2))
            H=np.array([[np.fft.ifftn(-K[i]*K[j]*Ws).real[pk] for j in range(3)] for i in range(3)]).transpose(2,0,1)
            for i,e in enumerate(es): r=1+e*d[pk]; D=np.linalg.det(-s*e*H)/r**3; U[i]+=(np.maximum(D,0)*r*r*s**1.5*E_n(1e-3*r*np.sqrt(s),1)[0]*s).sum()
        sl=np.polyfit(np.log(es),np.log(U),1)[0]; ck(abs(sl-3)<.15,f"P10: small ripples, extra energy goes as (ripple)^{sl:.2f} (line 3.00 +- 0.15)")
    P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(BAD>0)
