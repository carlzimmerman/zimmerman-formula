"""T2 and T9 in spherical wells, exact K(p, eta). Lengths Mpc, eta dimensionless, pulls in 1/Mpc (g/c^2)."""
import sys, numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from common11b import *
hc=H0*MPC/C; K02=(3*hc)**2
AU={f:a*MPC/C**2 for f,a in A0.items()}
GM=lambda M:G*M*MSUN/C**2/MPC              # Mpc
class Term:
    """range term at redshift z with the slicing condition: p fixed at its uniform value"""
    def __init__(s,n,xi,z,off=False):
        s.n,s.xi,s.off=n,xi,off; s.kb=np.sqrt(E2(z)); s.eb=brentq(lambda e:1.5*xi*s.kb**n*e*2*hc**2*3-3*OC*(1+z)**3*hc**2*np.exp(-e),0,10)
        s.p=2*s.kb+1.5*n*xi*s.kb**(n-1)*s.eb**2; s.S0=s.raw(np.array([s.eb]))[0][0]
    def kap(s,eta):
        k=np.full_like(eta,s.kb); c=1.5*s.n*s.xi*eta**2
        k=np.minimum(k,s.p/2)
        for _ in range(200):
            f=2*k+c*k**(s.n-1)-s.p; d=f/(2+c*(s.n-1)*k**(s.n-2)); k=k-d
            if np.max(np.abs(d))<1e-15*s.kb: break
        return k
    def raw(s,eta):
        n,xi=s.n,s.xi; k=s.kap(eta); e=xi*k**(n-2)*eta**2
        S=K02*(k**2/3+(n-1)/2*xi*k**n*eta**2+0.5*xi*k**n*eta)
        # d/d eta at fixed p:  -G_eta/2 of the first two terms, plus the eta term's own derivative
        m=0.5*xi*K02*k**n*(1-6*n*n*e/(4+3*n*(n-1)*e))
        return S, m-xi*K02*k**n*eta, m, e, k
    def __call__(s,eta):
        if s.off: return 0*eta,0*eta,0*eta,0*eta,0*eta+s.kb
        S,dS,m,e,k=s.raw(eta); return S-s.S0,dS,m,e,k
def invlaw(y,a): ay=np.minimum(np.abs(y),a*(1-1e-13)); return y*ay/(a-ay)
def dinv(y,a): ay=np.minimum(np.abs(y),a*(1-1e-13)); return ay*(2*a-ay)/(a-ay)**2
class Well:
    def __init__(s,Mb,term,a,rmin,rmax,N=1500):   # Mb: function r-> G M_b(<r)/c^2 in Mpc
        s.r=np.geomspace(rmin,rmax,N); s.t=term; s.a=a; s.rh=np.sqrt(s.r[1:]*s.r[:-1]); s.dr=np.diff(s.r)
        ed=np.concatenate([[0],s.rh,[rmax]]); s.vol=np.diff(ed**3)/3; s.src=np.diff(Mb(ed)); s.Mb=Mb
    def res(s,eta,f):
        y=np.diff(eta)/s.dr; X=s.rh**2*invlaw(y,s.a); S=s.t(eta); R=np.zeros_like(eta)
        R[:-1]=X; R[1:]-=X; R-=f*s.src+s.vol*S[0]; R[-1]=0; return R,y,S
    def bands(s,y,S):
        c=s.rh**2*(dinv(y,s.a)+1e-30)/s.dr; d=np.zeros(len(s.r)); d[:-1]-=c; d[1:]-=c; d-=s.vol*S[1]
        return c,d
    def newton(s,eta,f,it=400):
        eta=eta.copy(); eta[-1]=s.t.eb; scale=max(f*s.src.sum(),1e-30)
        R,y,S=s.res(eta,f); 
        for i in range(it):
            nr=np.abs(R).sum()
            if nr<1e-9*scale: return eta,True,i
            c,d=s.bands(y,S); A=np.zeros((3,len(d))); A[1]=d; A[0,1:]=c; A[2,:-1]=c; A[1,-1]=1; A[2,-2]=0
            de=solve_banded((1,1),A,-R); st=1.; good=False
            while st>1e-6:
                e2=eta+st*de; y2=np.diff(e2)/s.dr
                if np.max(np.abs(y2))<s.a:
                    R2,y2,S2=s.res(e2,f)
                    if np.abs(R2).sum()<nr*(1-1e-4*st): good=True; break
                st*=.5
            if not good: return eta,nr<1e-6*scale,i
            eta,R,y,S=e2,R2,y2,S2
        return eta,False,it
    def free(s,f):   # no range term
        y=extra(f*s.Mb(s.rh)/s.rh**2,s.a); e=np.zeros_like(s.r); e[:-1]=-np.cumsum((y*s.dr)[::-1])[::-1]; return e+s.t.eb
    def lowest(s,eta,l=0):
        """lowest eigenvalue (units of the uniform eta mass^2) by bisection on a pivot count that keeps relative accuracy (DEPARTURES D2)"""
        R,y,S=s.res(eta,1.); c=(s.rh**2*(dinv(y,s.a)+1e-30)/s.dr)
        yn=np.interp(s.r,s.rh,np.abs(y)); unit=0.5*s.t.xi*K02*s.t.kb**s.t.n
        m=s.vol*S[1]+(l*(l+1))*s.vol/s.r**2*invlaw(yn,s.a)/np.maximum(yn,1e-30); w=s.vol*unit
        c=c.tolist(); n=len(c)
        def neg(lam):
            mm=(m-lam*w).tolist(); u=mm[0]
            for i in range(n-1):
                d=c[i]+u
                if d<=0: return True
                u=mm[i+1]+c[i]*u/d
            return c[n-1]+u<=0          # last node held fixed
        lo,hi=-50.,2.
        if not neg(0.): lo=0.
        else: hi=0.
        for _ in range(14):
            q=(lo+hi)/2
            if neg(q): hi=q
            else: lo=q
        return (lo+hi)/2
    def shoot(s,num=500,steps=2000,pts=False):
        """all spherical solutions: scan the central value from 1.3 times the free depth up to the uniform value; count changes of the end state"""
        t=s.t; ef=s.free(1.)[0]-t.eb; g=np.concatenate([-np.geomspace(1e-4,1.3,num)[::-1]*abs(ef)])+t.eb
        eta=g.copy(); X=np.full(num,s.Mb(np.array([s.r[0]]))[0]); st=np.zeros(num); L=np.linspace(np.log(s.r[0]),np.log(s.r[-1]),steps+1); dl=L[1]-L[0]
        up=np.zeros(num)
        def rhs(l,eta,X):
            r=np.exp(l); d=r*1e-4; src=(s.Mb(np.array([r+d]))[0]-s.Mb(np.array([r-d]))[0])/2e-4
            x=X/r**2; return r*np.sign(x)*extra(np.abs(x)+1e-300,s.a), src+r**3*t(eta)[0]
        for i in range(steps):
            a=st==0
            if not a.any(): break
            e,x=eta[a],X[a]; k1=rhs(L[i],e,x); k2=rhs(L[i]+dl/2,e+dl/2*k1[0],x+dl/2*k1[1]); k3=rhs(L[i]+dl/2,e+dl/2*k2[0],x+dl/2*k2[1]); k4=rhs(L[i+1],e+dl*k3[0],x+dl*k3[1])
            e=e+dl/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); x=x+dl/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1]); eta[a],X[a]=e,x
            q=st[a]; q[e>t.eb]=1; q[(x<0)&(e<t.eb)]=-1; st[a]=q
        st[st==0]=-1
        ch=np.nonzero(np.diff(st))[0]; return len(ch),g[ch]
    def lapse(s,eta,z):
        """chi: with N = exp(eta) u it is div(exp(eta) D u) = m2 exp(eta) u - s. Returns smallest m2/uniform m2, N range"""
        S,dS,m,e,k=s.t(eta); n,xi=s.t.n,s.t.xi; Lam=3*hc**2*OL
        geo=K02*(k**2/3+(n-1)/2*xi*k**n*eta**2)-Lam
        kb,eb=s.t.kb,s.t.eb; bg=K02*(kb**2/3+(n-1)/2*xi*kb**n*eb**2)-Lam; rb=1.5*OM*(1+z)**3*hc**2
        m2=geo*s.vol+rb*s.vol+s.src*(1+OC/OB*np.exp(-eta+eb)); c=s.rh**2/s.dr*np.exp((eta[1:]+eta[:-1])/2)
        d=np.zeros_like(eta); d[:-1]-=c; d[1:]-=c; d-=m2*np.exp(eta); b=-(bg+rb)*s.vol*np.ones_like(eta); d[-1]=1.; c2=c.copy(); c2[-1]=0; b[-1]=np.exp(-eb)
        A=np.zeros((3,len(d))); A[1]=d; A[0,1:]=c; A[2,:-1]=c2; N=np.exp(eta-eb)*(u:=solve_banded((1,1),A,b))*np.exp(eb)
        return (m2/s.vol).min()/(bg+rb),N.min(),N.max()
def hern(M,b): return lambda r:GM(M)*r**2/(r+b)**2
def beta(M,rc,R):
    m=lambda x:x-np.arctan(x); return lambda r:GM(M)*m(np.minimum(r,R)/rc)/m(R/rc)
def R200(M,z): return (M/(4*np.pi/3*200*RHOC*E2(z)*MPC**3/MSUN))**(1/3)
def cases():
    yield 'galaxy z0',0.,hern(1e11,3e-3),1e-5,30.,0
    yield 'galaxy z2.5',2.5,hern(1e11,1.5e-3),1e-5,15.,0
    for z in (1.,2.5):
        R=R200(6.41e14,z); 
        for q,b in ((.1,0),(.05,0),(.2,0),(.1,5e11),(.05,5e11)):
            f=beta(1e14,q*R,R); g=(lambda r,f=f,b=b:f(r)+hern(b,5e-3)(r)) if b else f
            yield f'cluster z{z:g} core {q} R200'+(' +BCG' if b else ''),z,g,1e-4,20.,0 if (q==.1 and not b) else 1
def growthmax(w,eta,z):
    """largest ratio of growth rate^2 to collapse with the full law, over r, direction, k >= 1/r; cold share 5.41 and 0"""
    R,y,S=w.res(eta,1.); r=w.rh; x=invlaw(np.abs(y),w.a)+1e-30; m=np.interp(r,w.r,S[2]); out=0.
    for W in (dextra(x,w.a),extra(x,w.a)/x):
        for k in np.geomspace(1,1e3,25)/r[None].T.repeat(25,1).T if False else [q/r for q in np.geomspace(1,1e3,25)]:
            den=k*k/W+m; B=np.where(den>0,k*k/np.where(den>0,den,1),np.inf)
            for fb in (FB,1.):
                lam=lambda b:((1+fb*b)+np.sqrt((1+fb*b)**2-4*fb*(1-fb)*b))/2 if True else 0
                with np.errstate(invalid='ignore'): q=np.where(np.isfinite(B),lam(np.where(np.isfinite(B),B,0))/lam(W),np.inf)
                out=max(out,q.max())
    return out
if __name__=='__main__':
    MUT='MUTATE' in sys.argv; ok=True
    print('KNOWN: reach of 1e11 Msun point mass at z=0.2 (pull 0.90 of free), want about 1.0 Mpc')
    for f in A0:
        for n in (6,8,10):
            t=Term(n,XI[f][n],.2); t0=Term(n,XI[f][n],.2); eb=t.eb
            # NWT26 convention: eta to zero far out, mass 4.5 xi (H0/c)^2 E^n
            w=Well(lambda r:np.where(r>0,GM(1e11),0.),t,AU[f],1e-2,60.,2500); eta,c,_=w.newton(w.free(1.)*.5,1.)
            y=np.diff(eta)/w.dr; y0=extra(GM(1e11)/w.rh**2,AU[f]); q=y/y0; i=np.argmax(q<.9)
            print(f'  {f} n={n}: R = {w.rh[i]:.3f} Mpc, converged {c}'); ok&=c and abs(w.rh[i]-1)<.15
    zs=np.concatenate([[0],np.geomspace(.01,1100,300)])
    words2={}; words9={}
    for f in ([a for a in sys.argv[1:] if a in A0] or A0):
        for n in ((10,) if MUT else (6,8,10)):
            lim=4/(3*n*(n+1)); T=[Term(n,XI[f][n],z) for z in zs]; sb=max(t.xi*t.kb**(n-2)*t.eb**2 for t in T)
            print(f'\n{f} n={n}  uniform: eta today {T[0].eb:.2e}, largest s = {sb:.1e} against limit {lim:.4f}, over z 0 to 1100: {"one root, no zero mode" if sb<lim else "FAIL"}')
            t2=sb<lim; t9=True; fl2=fl9=False
            for name,z,Mb,r0,r1,var in cases():
                t=Term(n,XI[f][n],z); Mb=(lambda r,M=Mb:30*M(r)) if MUT else Mb; w=Well(Mb,t,AU[f],r0,r1); eta=np.full_like(w.r,t.eb); conv=True; lowp=9.; lost=None
                for q in np.linspace(0,1,41)[1:]:
                    e2,c,_=w.newton(eta if q>.03 else w.free(q)*.3,q)
                    if not c: e2,c,_=w.newton(w.free(q),q)
                    if not c and lost is None: lost=q
                    conv&=c; eta=e2; lowp=min(lowp,w.lowest(eta)) if round(q*40)%4==0 else lowp
                S=t(eta); smax=S[3].max(); mm=(S[2]/(0.5*t.xi*K02*S[4]**n)).min(); l=[w.lowest(eta,j) for j in (0,1,2)]
                gr=growthmax(w,eta,z) if conv else np.inf
                ns,roots=w.shoot(); lm,N0,N1=w.lapse(eta,z); p2=bool(conv and lowp>0 and min(l)>0 and ns==1 and lm>0 and N0>0); p9=bool(smax<lim and gr<1.01 and p2)
                print(f'  {name:27s} eta0 {eta[0]:.2e} s/limit {smax/lim:8.4f} mass factor {mm:6.3f} lowest l0,1,2 {l[0]:.3f} {l[1]:.3f} {l[2]:.3f} path {lowp:.3f} solutions by shooting {ns} {["%.2e"%q for q in roots]} lapse mass {lm:.3f} N-1 {N0-1:.1e} growth {gr:.4f}'
                      f' | T2 {"PASS" if p2 else "FAIL"} T9 {"PASS" if p9 else "FAIL"}{" (lost at mass x %.2f)"%lost if lost else ""}{" variant" if var else ""}')
                if var: fl2|=not p2; fl9|=not p9
                else: t2&=p2; t9&=p9
            words2[f,n]=('PASS' if t2 else 'FAIL')+(' FRAGILE' if t2 and fl2 else ''); words9[f,n]=('PASS' if t9 else 'FAIL')+(' FRAGILE' if t9 and fl9 else '')
    print('\nKNOWN ANSWER','MET' if ok else 'NOT MET'); print('T2',words2); print('T9',words9)
    sys.exit(1 if not ok or (MUT and any(v.startswith('FAIL') for v in words9.values())) else 0)
