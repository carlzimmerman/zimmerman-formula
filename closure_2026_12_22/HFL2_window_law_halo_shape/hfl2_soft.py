"""HFL2: the same law with soft windows (BLW1's S-gauss, weight exp(-s^2/2), and S-poisson, (1+s^2)^-2, s = distance / R) in place of balls. Units as hfl2_window.py.
mu(z,R) = Int rho w(|x-z|/R); Phi(x) = -Int dR Int d3z C mu H(mu/R^2)/R^5 w(|x-z|/R). With lengths over R both steps use one fixed kernel, k_l(xi, zeta) = 1/2 Int dc P_l(c) w(|xi - zeta|), on grids that are even in ln x and in zeta."""
import sys,os
import hfl2_window as W
import numpy as np
from scipy.special import loggamma,ive
H1=W.H1; C={"gauss":1/np.pi**2,"poisson":16/np.pi**3}
def k_of(shape,p):
    """a window law with H = u^-p pulls on a point mass as g = gN y^-p k(p), y = gN/a0"""
    if shape=="gauss": b=(1-p)/(2-p); return C[shape]*(2*np.pi/(2-p))**1.5*(b/2)**(p-.5)*np.exp(loggamma(1.5-p))
    return 4**p*(1-p)*(1-4*p*p)/np.cos(np.pi*p)
def Hm1_table(shape):
    """H - 1 from the point mass: Mellin transform of nu - 1 (known) over k(p), turned back numerically"""
    lu=np.linspace(np.log(1e-6),np.log(1e9),700); o=np.empty(len(lu)); t=np.arange(0,60 if shape=="gauss" else 400,.004)
    for lo,hi,s in ((-99,0,.6),(0,99,.9)):
        p=s+1j*t; lg=loggamma(-p)+loggamma(p-.5)
        if shape=="gauss": q=4**p/2*np.exp(lg)/(-2*np.sqrt(np.pi))/k_of(shape,p)
        else: q=.5/(-2*np.sqrt(np.pi))*(np.exp(lg+1j*np.pi*p)+np.exp(lg-1j*np.pi*p))/2/((1-p)*(1-4*p*p))
        i=np.where((lu>=lo)&(lu<hi))[0]; w=np.full(len(t),.004); w[0]/=2
        for j in i: o[j]=((q*np.exp(-p*lu[j])).real*w).sum()/np.pi
    return lu,o
HT={}
def Hm1(shape,u):
    if shape not in HT: HT[shape]=Hm1_table(shape)
    lu,o=HT[shape]; c=(o[0]+.5)*np.sqrt(1e-6); u=np.maximum(u,1e-300); l=np.log(u); return np.where(u<1e-6,c/np.sqrt(u)-.5,np.where(u>=1e9,0,np.exp(np.interp(l,lu,np.log(np.maximum(o,1e-30))))))*((2/3) if W.MUT=="weak" else 1.)
GT,GWT=np.polynomial.legendre.leggauss(60)
def kern(shape,xi,ze,Ls,lap):
    """k_l (lap False) or its Laplacian (lap True) on xi x zeta, for l in Ls"""
    X=xi[:,None]*ze[None]
    if shape=="gauss":
        e=np.exp(-.5*(xi[:,None]-ze[None])**2); d={-1:0}; f=1.
        for l in range(0,max(Ls)+2):
            f*=(2*l+1); d[l]=e*np.where(X>1e-3*(l+1),np.sqrt(np.pi/(2*np.maximum(X,1e-12)))*ive(l+.5,np.maximum(X,1e-12)),np.exp(-X)*X**l/f*(1+X**2/(2*(2*l+3))))
        return np.array([((xi[:,None]**2+ze[None]**2-3)*d[l]-2*X*((l+1)*d[l+1]+(l*d[l-1] if l else 0))/(2*l+1)) if lap else d[l] for l in Ls])
    a=np.log(1+(xi[:,None]-ze[None])**2); b=np.log(1+(xi[:,None]+ze[None])**2); n=(b-a)[...,None]; o=np.zeros((len(Ls),)+X.shape); s=X<1e-3
    t=np.exp(.5*(b+a)[...,None]+.5*n*GT); c=np.clip((1+xi[:,None,None]**2+ze[None,:,None]**2-t)/(2*np.maximum(X,1e-12)[...,None]),-1,1); g=(12*(t-2)*t**-4 if lap else t**-2)*t*GWT*.5*n/(4*np.maximum(X,1e-12)[...,None]); P=W.leg(c,max(Ls))
    for i,l in enumerate(Ls): o[i]=(g*P[l]).sum(-1)
    c=GT; 
    if s.any():
        r2=1+(xi[:,None]**2+ze[None]**2)[s][:,None]-2*X[s][:,None]*c; g=(12*(r2-2)*r2**-4 if lap else r2**-2)*GWT/2; Pc=W.leg(c,max(Ls))
        for i,l in enumerate(Ls): o[i][s]=(g*Pc[l]).sum(-1)
    return o
KC={}
def solve(body,shape,newton=False,f=1.6,xmax=2500.,xim=30.,x0=.1):
    """extra density (l = 0, 2, 4) at radii x; newton=True: H = 1, returns the galaxy itself"""
    y,a,g,m=W.shells(body,int(300*f)); MB=W.Balls(y,a); h=(.08 if shape=="gauss" else .04)/f; re=body.re; j0=int(np.floor(np.log(1e-3*re)/h)); lam=np.arange(j0,int(np.ceil(np.log(400*xmax)/h))); r=np.exp(lam*h); ny=int(np.searchsorted(r,MB.end))+1; d=MB.dens(lam[:ny]*h)*h; aL=np.array([d*(np.interp(lam[:ny]*h,MB.t,MB.q[i]) if i else 1.) for i in range(5)]); aL*=.5/aL[0].sum()
    i0=int(np.searchsorted(r,.1*x0*re)); nR=len(r)-i0; de=.2/f; ze=np.arange(0,int((xim+8)/de)+1)*de; key=(shape,round(h,6),round(de,6),xim); dmax=int(np.log(xim+8)/h); dmin=-int(np.log(1e7)/h)
    if key not in KC: q=np.arange(dmin,dmax+1); KC[key]=(kern(shape,np.exp(q*h),ze,W.LM_,False),kern(shape,np.exp(q*h),ze,W.LH,True))
    kM,kL=KC[key]; V=np.zeros((3,nR,len(ze)))
    for n in range(nR):
        k=i0+n; q=np.arange(ny)-k; u=(q<=dmax); mu=np.array([2*(aL[i][u][None]@kM[i][np.maximum(q[u],dmin)-dmin])[0] for i in range(5)]); mu=np.clip(np.einsum("lz,lt->zt",mu,W.PT),0,1); e=mu if newton else mu*Hm1(shape,mu/r[k]**2)
        for i,l in enumerate(W.LH): V[i,n]=(2*l+1)*(e*(W.WT*W.PT[i])[None]).sum(1)
    ix=np.arange(int(np.searchsorted(r,x0*re)),int(np.searchsorted(r,xmax)),max(1,int(round(.05/h)))); x=r[ix]; o=np.zeros((3,len(x))); wz=ze**2*de; R3=r[i0:]**-3.*h
    for n,k in enumerate(ix):
        q=k-(i0+np.arange(nR)); u=(q<=int(np.log(xim)/h))&(q>=dmin)
        for i in range(3):
            v=R3[u]*((V[i][u]*kL[i][q[u]-dmin])@wz); o[i,n]=v.sum(); j=int(round(np.log(2)/h))
            if q[0]>=int(np.log(xim)/h) and v[0]*v[j]>0: sl=np.log(v[j]/v[0])/(j*h); o[i,n]+=(v[0]/h/sl-.5*v[0] if .5<sl<6 else 0)          # windows smaller than x/30, from the slope between x/30 and x/15
    o*=-C[shape]
    return x,o,(y,a,g,m)
def table(body,shape,f=1.6):
    x,o,(y,a,g,m)=solve(body,shape,f=f); A0,D0=W.signals(W.RG,*W.own(y,a,W.RG)); A,D=W.signals(W.RG,*W.project(x,o,W.RG)); return W.RG,np.array([A0+A,D0+D]),(x,o,y,a,g,m)
def point_law(q):
    """round signal of a point mass under the law, at radii q"""
    gx=lambda q:.5/q**2+np.sqrt(.25/q**4+1/q**2); xx=np.geomspace(1e-3,3e4,60001); M=xx**2*gx(xx); ph=np.gradient(M,xx)/(4*np.pi*xx**2)
    def S(p,qm): l=np.sinh(np.linspace(0,np.arcsinh(2e4/qm),4000))*qm; return 2*np.trapz(np.interp(np.sqrt(p*p+(l/qm*p)**2),xx,ph),l/qm*p)
    o=[]
    for v in q: pg=np.geomspace(1e-2,v,400); Sg=np.array([S(p,v) for p in pg]); mi=np.trapz(2*np.pi*pg**2*Sg,np.log(pg))+np.pi*pg[0]**2*Sg[0]; o.append((1+mi)/(np.pi*v*v)-Sg[-1])
    return np.array(o)
if __name__=="__main__":
    import time; bad=[]; say=lambda n,ok,t:(bad.append(n) if not ok else None,print(("PASS " if ok else "FAIL ")+n+" "+t,flush=True)); law=point_law([4.,10.,25.])
    for s in ("gauss","poisson"):
        t0=time.time(); lu,o=(Hm1(s,1.),HT[s])[1]; print(s,"H - 1 at u = 1e-4, 1e-2, 1, 10, 100, 1e4:",np.array2string(Hm1(s,np.array([1e-4,1e-2,1,10,100,1e4])),precision=5),"weak constant %.5f"%((o[0]+.5)*1e-3))
        b=H1.Body([(1,.4,.6,H1.sersic(4))]); x,o,(y,a,g,m)=solve(b,s,newton=True,x0=.02); print("one solve %.1f s"%(time.time()-t0)); A,D=W.signals(W.RG,*W.project(x,o,W.RG)); A1,D1=W.signals(W.RG,*W.own(y,a,W.RG)); R=np.geomspace(.4*5,.4*30,8); i=np.array([np.argmin(abs(W.RG-v)) for v in R]); say(s+" K1 H = 1 returns the galaxy",abs(A[i]/A1[i]-1).max()<.01 and abs(D[i]/D1[i]-1).max()<.01 and (A1[i]>0).all(),f"own quadrupole positive {bool((A1[i]>0).all())}, shape signal off by {np.array2string(A[i]/A1[i]-1,precision=4)}, round signal by {abs(D[i]/D1[i]-1).max():.4f}")
        r,T,_=table(H1.Body([(1,.01,1.,H1.sersic(1))]),s); w=(r>3)&(r<60); e=np.interp(np.log([4.,10.,25.]),np.log(r),T[1])/law-1; say(s+" K2a round galaxy",abs(e).max()<.01 and (abs(T[0])/T[1])[w].max()<1e-4,"round signal against the law's "+np.array2string(e,precision=4)+f", largest shape signal {(abs(T[0])/T[1])[w].max():.1e}")
        r,T1,_=table(b,s); _,T3,_=table(b,s,f=3.2); w=(r>1)&(r<30); say(s+" K4 grid halved",abs(T1[0]/T3[0]-1)[w].max()<.01,f"largest change {abs(T1[0]/T3[0]-1)[w].max():.4f}")
        if s=="gauss": b1=H1.Body([(1,1.,.6,H1.sersic(1))]); x,o,(y,a,g,m)=solve(b1,s,xmax=2e4); q2=2*(a[1]/5*y**2).sum(); k=(x>100)&(x<3000); rat=(o[1]/o[0]*x**2)[k]/q2; say("gauss K5 far coefficient",abs(rat[len(rat)//2]/(16/3)-1)<.03,"r^2 rho2/(rho0 q) at r = 100 to 3000: "+np.array2string(rat[::8],precision=3)+" against 5.333")
        F=H1.table(H1.Shape(b)); q=np.array([3.,6.,12.,25.]); print("example, half-light radius 0.4 r_M, axis ratio 0.6: shape signal / round signal at 3, 6, 12, 25 r_M:",s,np.array2string(np.interp(q,r,T1[0])/np.interp(q,r,T1[1]),precision=4),"field equation",np.array2string(np.interp(q,F["A"][0],F["A"][1])/np.interp(q,F["A"][0],F["A"][2]),precision=4))
    print("all checks","PASS" if not bad else "FAIL: "+", ".join(bad)); sys.exit(1 if bad else 0)
