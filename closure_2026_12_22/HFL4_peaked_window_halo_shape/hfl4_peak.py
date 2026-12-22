"""HFL4: halo of a stretched galaxy under the peaked window law (closure_2026_12_22/PKW_peaked_windows, section 1). Units G M = 1, a0 = 1 (lengths in r_M).
rho_R = matter smoothed by a Gaussian of width R = sqrt(s); u = rho_R R, c = -R^2 Lap(rho_R)/(3 rho_R), w = max(c,0)^m. With mu = Int rho exp(-(z-x)^2/2R^2) and A = (2e + u e') w - e c w', B = e w',
For windows small against their distance from the centre (z > ZC R) w is set to zero: there c is of order (R/z)^2 and w its cube. c is never above 1 for a positive density; the cap keeps the cut expansion in l from breaking that.
extra density(x) = -1/(2 pi)^3 Int dlnR R^-3 { [Lap k * mu A] - (1/3) [Lap Lap k * mu B] }, k the Gaussian, lengths over R. Everything in Legendre parts, the non-linear step at 16 angles, as in hfl2_soft.py."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); D1,D2=[os.path.join(HERE,"..",d) for d in ("HFL1_halo_flattening","HFL2_window_law_halo_shape")]; sys.path[:0]=[HERE,D2,D1]
import hfl2_window as W, hfl2_soft as S
import numpy as np
from scipy.special import loggamma,ive
H1=W.H1; MUT=os.environ.get("HFL4_MUTATE","")
def kummer(a,b,z):
    """1F1(a; b; -z) for complex a (column) and 0 <= z <= 1.5, by its series"""
    t=np.ones((len(a),len(z)),complex); o=t.copy()
    for n in range(1,400):
        t=t*(a[:,None]+n-1)/(b+n-1)*(-z[None])/n; o=o+t
        if abs(t).max()<1e-17*abs(o).max(): break
    return o
def k_of(p,m):
    """a law e = u^-p pulls on a point mass as g = gN y^-p k(p), y = gN/a0"""
    p=np.atleast_1d(p).astype(complex); lead=4*np.pi*(2*np.pi)**(-1.5*(1-p))*2**(-p)*np.exp(loggamma(1.5-p))/(np.sqrt(np.pi)/2)
    if m==0: q=1-p; return lead*(2-p)*np.sqrt(np.pi/2)*q**-1.5*(1+1/q)**(-1-p)
    t,wt=np.polynomial.legendre.leggauss(120); r=np.sqrt(3)*(t+1)/2; wt=wt*np.sqrt(3)/2; z=r*r/2; c=1-r*r/3; w,w1=c**m,m*c**(m-1); a=p+1; f0=kummer(a,1.5,z); f1=-(a/1.5)[:,None]*kummer(a+1,2.5,z); f2=(a*(a+1)/3.75)[:,None]*kummer(a+2,3.5,z)
    return lead*(np.exp(-(1-p)[:,None]*z)*(((2-p)[:,None]*w-c*w1)*f0-w1/3*(2*z*f2+3*f1))*r*r*wt).sum(1)
LU=np.linspace(np.log(1e-7),np.log(1e9),900); ET={}
def table_e(m):
    """e and u e' on LU: Mellin transform of nu - 1 over k(p), turned back"""
    e=np.empty(len(LU)); d=np.empty(len(LU)); t=np.arange(0,45,.004)
    for lo,hi,s in ((-99,0,.6),(0,99,.9)):
        p=s+1j*t; q=4**p/2*np.exp(loggamma(-p)+loggamma(p-.5))/(-2*np.sqrt(np.pi))/k_of(p,m); w=np.full(len(t),.004); w[0]/=2; i=np.where((LU>=lo)&(LU<hi))[0]; E=np.exp(-LU[i][:,None]*p[None]); e[i]=((E*q).real*w).sum(1)/np.pi; d[i]=((E*q*(-p)).real*w).sum(1)/np.pi
    return e,d
def strength(m,u):
    if m not in ET: a,b=table_e(m); s=np.exp(LU/2); s=s*(1+s); ET[m]=(a*s,b*s)
    a,b=ET[m]; l=np.log(np.maximum(u,1e-300)); s=np.exp(np.minimum(l,60)/2); s=s*(1+s); f=2/3 if MUT=="weak" else 1.; return f*np.interp(l,LU,a)/s,f*np.interp(l,LU,b)/s
def kern(xi,ze,Ls,n):
    """Legendre parts of the Gaussian (n = 0), its Laplacian (1) and twice the Laplacian (2) on xi x zeta"""
    X=xi[:,None]*ze[None]; s2=xi[:,None]**2+ze[None]**2; e=np.exp(-.5*(xi[:,None]-ze[None])**2); L=max(Ls)+2; d=[]; f=1.
    for l in range(L+1): f*=(2*l+1); d.append(e*np.where(X>1e-3*(l+1),np.sqrt(np.pi/(2*np.maximum(X,1e-12)))*ive(l+.5,np.maximum(X,1e-12)),np.exp(-X)*X**l/f*(1+X**2/(2*(2*l+3)))))
    up=lambda q: [s2*q[l]-2*X*((l+1)*q[l+1]+(l*q[l-1] if l else 0))/(2*l+1) for l in range(len(q)-1)]          # times the squared distance
    D=up(d); Q=up(D); return np.array([d[l] if n==0 else D[l]-3*d[l] if n==1 else Q[l]-10*D[l]+15*d[l] for l in Ls])
KC={}; LMAX,ZC=16,5.
def shells(body,n,Ls):
    old=W.LM_; W.LM_=Ls
    try: return W.shells(body,n)
    finally: W.LM_=old
def solve(body,ms=(3,4),f=1.6,xmax=2500.,xim=30.,x0=.1,lmax=None,zc=None,blind=False):
    """extra density (l = 0, 2, 4) at radii x for each m; blind=True is a probe, not a law: c is read off the round part of the smoothed matter only"""
    Ls=tuple(range(0,(lmax or LMAX)+1,2)); nl=len(Ls); zc=zc or ZC; PT=np.array(W.leg(W.CT,max(Ls)))[list(Ls)]; y,a,g,mm=shells(body,int(300*f),Ls); MB=W.Balls(y,a); h=.08/f; re=body.re; j0=int(np.floor(np.log(1e-3*re)/h)); lam=np.arange(j0,int(np.ceil(np.log(400*xmax)/h))); r=np.exp(lam*h); ny=int(np.searchsorted(r,MB.end))+1; d=MB.dens(lam[:ny]*h)*h; aL=np.array([d*(np.interp(lam[:ny]*h,MB.t,MB.q[i]) if i else 1.) for i in range(nl)]); aL*=.5/aL[0].sum()
    i0=int(np.searchsorted(r,.1*x0*re)); nR=len(r)-i0; de=.2/f; ze=np.arange(0,int((xim+8)/de)+1)*de; key=(round(h,6),round(de,6),xim,Ls); dmax=int(np.log(xim+8)/h); dmin=-int(np.log(1e7)/h)
    if key not in KC: q=np.exp(np.arange(dmin,dmax+1)*h); KC[key]=(kern(q,ze,Ls,0),kern(q,ze,Ls,1),kern(q,ze,W.LH,1),kern(q,ze,W.LH,2))
    k0,k1,kL,kLL=KC[key]; VA=np.zeros((len(ms),3,nR,len(ze))); VB=np.zeros_like(VA); z_=np.sqrt(2*np.pi)**3
    for n in range(nR):
        k=i0+n; q=np.arange(ny)-k; ok=q<=dmax; j=np.maximum(q[ok],dmin)-dmin; mu,ml=[np.einsum("lz,lt->zt",np.array([2*(aL[i][ok][None]@K[i][j])[0] for i in range(nl)]),PT) for K in (k0,k1)]; mr,nr=[2*(aL[0][ok][None]@K[0][j])[0][:,None] for K in (k0,k1)] if blind else (mu,ml); good=mu>1e-25; mu=np.where(good,mu,0); c=np.where(good&(ze[:,None]<=zc),np.minimum(-nr/(3*np.maximum(mr,1e-300)),1.),0.)
        for im,m in enumerate(ms):
            e,ue=strength(m,mu/(z_*r[k]**2)); e=np.where(good,e,0); ue=np.where(good,ue,0); cp=np.maximum(c,0); w,w1=(cp**m,m*cp**(m-1)) if m else (np.ones_like(c),0*c)
            A=mu*((2*e+ue)*w-e*c*w1); Bb=mu*e*w1*(0 if MUT=="nolap" else 1)
            for i,l in enumerate(W.LH): VA[im,i,n]=(2*l+1)*(A*(W.WT*W.PT[i])[None]).sum(1); VB[im,i,n]=(2*l+1)*(Bb*(W.WT*W.PT[i])[None]).sum(1)
    ix=np.arange(int(np.searchsorted(r,x0*re)),int(np.searchsorted(r,xmax)),max(1,int(round(.05/h)))); x=r[ix]; o=np.zeros((len(ms),3,len(x))); wz=ze**2*de; R3=r[i0:]**-3.*h; jl=int(round(np.log(2)/h))
    for n,k in enumerate(ix):
        q=k-(i0+np.arange(nR)); u=(q<=int(np.log(xim)/h))&(q>=dmin); J=q[u]-dmin
        for i in range(3):
            K1=kL[i][J]*wz; K2=kLL[i][J]*wz
            for im in range(len(ms)):
                v=R3[u]*((VA[im,i][u]*K1).sum(1)-(VB[im,i][u]*K2).sum(1)/3); o[im,i,n]=v.sum()
                if q[0]>=int(np.log(xim)/h) and v[0]*v[jl]>0: sl=np.log(v[jl]/v[0])/(jl*h); o[im,i,n]+=(v[0]/h/sl-.5*v[0] if .5<sl<6 else 0)
    return x,-o/(2*np.pi**2),(y,a,g,mm)
def table(body,ms=(3,4),f=1.6,**kw):
    """projected round and shape signals (own light plus halo) on W.RG, one per m"""
    x,o,(y,a,g,mm)=solve(body,ms,f=f,**kw); A0,D0=W.signals(W.RG,*W.own(y,a[:5],W.RG)); q=[W.signals(W.RG,*W.project(x,v,W.RG)) for v in o]; return W.RG,[np.array([A0+A,D0+D]) for A,D in q],(x,o,y,a,g,mm)
