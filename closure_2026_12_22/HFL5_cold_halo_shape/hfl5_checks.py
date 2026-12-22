"""HFL5 checks K1 to K4 of the simulator. python3 -B hfl5_checks.py [part]   (HFL5_MUTATE=sign must fail K3 or K4)"""
import sys,os,json,time; import numpy as np, mlx.core as mx, hfl5_sim as S; np.seterr(all="ignore")
G=S.G; bad=[]; part=sys.argv[1] if len(sys.argv)>1 else "all"
def say(n,ok,t): print(n,"PASS" if ok else "FAIL",t,flush=True); bad.append(n) if not ok else None
def fib(n): i=np.arange(n)+.5; c=1-2*i/n; p=np.pi*(1+5**.5)*i; s=np.sqrt(1-c*c); return np.stack([s*np.cos(p),s*np.sin(p),c],1)
def eddington(rho,Mtot,rg,n,rng):
    """n points of an isotropic settled halo: density rho(r) in the pull of enclosed mass Mtot(r) (tables on rg)"""
    lr=np.log(rg); g=G*Mtot/rg**2; psi=np.concatenate([np.cumsum((.5*(g*rg)[1:]+.5*(g*rg)[:-1])[::-1]*np.diff(lr)[::-1])[::-1],[0]])+G*Mtot[-1]/rg[-1]; d1=np.gradient(np.log(rho),lr)*rho/rg/(-g); d2=np.gradient(d1,lr)/rg/(-g)
    E=psi[::-1]; q=d2[::-1]; f=np.zeros(len(E))
    for i in range(1,len(E)):                                       # f(E) = 1/(sqrt 8 pi^2) Int d2rho/dpsi2 / sqrt(E - psi) dpsi, u = sqrt(E - psi)
        u=np.linspace(0,np.sqrt(E[i]-E[0]),400); f[i]=2*np.trapz(np.interp(E[i]-u*u,E,q),u)/(np.sqrt(8)*np.pi**2)
    f=np.maximum(f,0); M=np.concatenate([[0],np.cumsum(.5*((rho*rg**3)[1:]+(rho*rg**3)[:-1])*np.diff(lr))]); r=np.exp(np.interp((np.arange(n)+.5)/n*M[-1],M,lr)); rng.shuffle(r); P=np.interp(np.log(r),lr,psi); v=np.zeros(n); u=np.linspace(0,1,300)
    for k in range(0,n,4096):
        p=P[k:k+4096,None]; w=np.sqrt(2*p)*u; h=w*w*np.interp(p-.5*w*w,E,f); c=np.cumsum(h,1); c/=c[:,-1:]; z=rng.random(len(p)); j=np.array([np.searchsorted(a,b) for a,b in zip(c,z)]).clip(1,299); v[k:k+4096]=w[np.arange(len(p)),j]-rng.random(len(p))*w[:,1]
    e=lambda: (lambda a:a/np.sqrt((a*a).sum(1))[:,None])(rng.standard_normal((n,3))); return e()*r[:,None],e()*v[:,None],4*np.pi*M[-1]
def strength(x,c,r1=40.,r2=200.):
    """mean square quadrupole of the projected mass between r1 and r2, two random halves, over sight lines"""
    d=x-c; h=np.random.default_rng(5).random(len(d))<.5; o=[]
    for n in fib(40):
        a=np.cross(n,[0,0,1.]) if abs(n[2])<.9 else np.cross(n,[1.,0,0]); a/=np.sqrt(a@a); b=np.cross(n,a); X,Y=d@a,d@b; R2=X*X+Y*Y; i=(R2>r1**2)&(R2<r2**2); q=((X+1j*Y)**2/R2); o.append((q[i&h].mean()*np.conj(q[i&~h].mean())).real)
    return np.sqrt(max(np.mean(o),0))
if part in ("all","1"):
    rng=np.random.default_rng(1); x=rng.normal(size=(4000,3))*300; m=rng.random(4000)*2; a=np.array(S.pull(mx.array(x.astype(np.float32)),mx.array(m.astype(np.float32)),4.)); d=x[None]-x[:,None]; r=(d**2).sum(-1)+16; b=1e8*G*(d*(m[None]/r**1.5)[...,None]).sum(1); e=np.sqrt(((a-b)**2).sum(1).mean()/(b**2).sum(1).mean()); say("K1",e<1e-5,f"pull against a double-precision sum, 4000 points: {e:.1e}")
    # K4: circular speed
    for ft in ("canonical","alt"):
        w=0
        for k in ("U","B"):
            g=S.Galaxy(k,ft,static=70. if k=="B" else 0.); g.st=70. if k=="B" else 1e-9; r=np.array([10,20,35,50,65. if k=="B" else 300.]); X=np.concatenate([np.stack([r,0*r,0*r],1),np.zeros((3,3))+[1e6,1e6,1e6]]); a,_=S.forces(mx.array(X.astype(np.float32)),mx.zeros(8),4.,g,mx.zeros(3),1.); a=-np.array(a)[:5,0]; gn=G*g.mb/(r+g.ah)**2; w=max(w,np.abs(a*a/(g.a0+a)/gn-1).max())
        say("K4 "+ft,w<1e-4,f"g^2/(a0+g) = g_N in runs U and B: largest miss {w:.1e}")
if part in ("all","2"):
    a0=1/50.; q=(np.stack(np.meshgrid(*[np.arange(-14,15)]*3,indexing="ij"),-1).reshape(-1,3))*.27; q=q[(q**2).sum(1)<3.9**2]; q=q[:len(q)-len(q)%4]; mp=S.RHM*(.27e3)**3; r=np.sqrt((q**2).sum(1)); D=S.Dg(a0)
    for nm,de in (("even sphere",0.),("small lump of linear height 0.01",.01)):
        psi=-q*de/3*(r<2)[:,None]; x=a0*(q+D*psi)*1e3; v=S.Hub(a0)*x+a0*S.Hub(a0)*a0*S.dDda(a0)*psi*1e3; o,_=S.evolve(x,v,np.full(len(q),mp),S.t_of(a0),S.t_of(1/1.3),[S.t_of(1/1.3)],eps=lambda a:20.*a,dtm=.02,eta=.01); y=o[0][1]*1.3/1e3; i=(r>.3)&(r<1.8); s=((y[i]*q[i]).sum()/(q[i]**2).sum()); keep=s if de==0 else keep
        if de==0: say("K2a",abs(s-1)<.005,f"even sphere from z 49 to 0.3: size over the background's {s:.4f}")
        else: gr=((s/keep)**-3-1)/(de*S.Dg(1/1.3)); say("K2b",abs(gr-1)<.03,f"growth of a small lump over linear theory's {gr:.3f}")
    # tide and random field: early drift of every point against linear theory
    q,psi,mp,T=S.start(2); q,psi=q[:65116],psi[:65116]; x=a0*(q+D*psi)*1e3; v=S.Hub(a0)*x+a0*S.Hub(a0)*a0*S.dDda(a0)*psi*1e3; a1=1/20.; i=(q**2).sum(1)<2.5**2; W=lambda f: np.linalg.lstsq(np.c_[q[i],np.ones(i.sum())],f[i],rcond=None)[0][:3]
    for nm,tt in (("with the outside tide",T),("without it",None)):
        o,_=S.evolve(x,v,np.full(len(q),mp),S.t_of(a0),S.t_of(a1),[S.t_of(a1)],tide=tt); y=o[0][1]/a1/1e3-q; A,Bm=W(y),W(psi)*S.Dg(a1); sh=lambda M:(M+M.T)/2-np.eye(3)*np.trace(M)/3; e=(sh(A)*sh(Bm)).sum()/(sh(Bm)**2).sum(); 
        if tt is not None: say("K2c",abs(e-1)<.1,f"shear of a sphere of 2.5 Mpc at z 19 over linear theory's, {nm}: {e:.3f}")
        else: print("   ",nm,round(e,3))
if part in ("all","3"):
    rng=np.random.default_rng(2); n=20000; rg=np.geomspace(.05,3000,1500)
    for k in (("N",),("B",),("U",),("D",)) if len(sys.argv)<3 else [(sys.argv[2],)]:
        k=k[0]; M0,rs=(2.2e12,27.) if k!="U" else (5e11,18.); rho=1/(rg/rs*(1+rg/rs)**2)*np.exp(-(rg/400)**2); m=np.concatenate([[0],np.cumsum(.5*((rho*rg**3)[1:]+(rho*rg**3)[:-1])*np.diff(np.log(rg)))])*4*np.pi; i2=np.searchsorted(rg,210.); Mc=m*M0*.8/m[i2]; rho=rho*M0*.8/m[i2]
        g=None if k=="D" else S.Galaxy(k,"canonical"); gn=0 if g is None else G*g.mb/(rg+g.ah)**2; R3=70.
        if k=="D": Mt=Mc
        elif k=="N": Mt=Mc+gn*rg**2/G; g.st=1e-9
        elif k=="U": gl=S.law(gn,g.a0); gc=G*g.mb/(500+g.ah)**2; gc=S.law(gc,g.a0)-gc; Mt=Mc+(gn+np.where(rg<500,gl-gn,gc*(500/rg)**2))*rg**2/G; g.st=1e-9
        else: g.st=R3; ML=S.law(gn,g.a0)*rg**2/G; Mt=np.where(rg<R3,ML,np.interp(R3,rg,ML)+Mc-np.interp(R3,rg,Mc))
        x,v,MM=eddington(rho,Mt,rg,n,rng); mp=np.full(n,Mc[-1]/n); o,ns=S.evolve(x,v,mp,1.,1.+5/S.UG,[1.+5/S.UG],eps=lambda a:4.,gal=g,static=True); y,xg=o[0][1],o[0][3]; c=S.centre(y,xg,40,60); q=lambda x,c,r:(((x-c)**2).sum(1)<r*r).sum(); d50,d150=q(y,c,50)/q(x,0*c,50)-1,q(y,c,150)/q(x,0*c,150)-1; st=strength(y,c)
        say("K3 "+k,abs(d50)<.05 and abs(d150)<.05 and st<.03,f"settled halo after 5 Gyr: mass inside 50 kpc {100*d50:+.1f} per cent, inside 150 kpc {100*d150:+.1f}, strength of its stretch {st:.3f} (start {strength(x,0*c):.3f}), galaxy off centre {np.sqrt(((xg-c)**2).sum()):.1f} kpc")
print("checks","PASS" if not bad else "FAIL: "+", ".join(bad)); sys.exit(1 if bad else 0)
