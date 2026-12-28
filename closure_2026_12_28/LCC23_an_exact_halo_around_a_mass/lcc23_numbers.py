#!/usr/bin/env python3
"""LCC23, a check by numbers that does not use the Lean files. python3 lcc23_numbers.py (needs numpy; about a minute).
A. The whole action is written out again from its definitions, for the core, the gap, the halo and the empty outside, and its first change is worked out for random smooth changes of each field, at six places: it must vanish.
B. The same for spoiled worlds, one part one percent off: that must be seen.
C. What `Galaxy` says of the world, entry by entry as far as it can be computed, for 80 sets of numbers.
D. How large such a world would be, how well the law of galaxies holds in it and how flat the speeds are, with the record's numbers, on each footing by itself.
Not tested by A: changes of the flows Q, Z, Xi and of the helper L (in this world every piece of their first change is zero by itself: the 0e+00 below) and changes that depend on time. The flows themselves are tested through nu, kap and mu. For these the Lean proof stands alone.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from numpy.polynomial.legendre import leggauss, Legendre
np.seterr(all='ignore')
A0={'canonical':9.36e-11,'alt':1.13e-10}   # m/s^2, H0 = 67.4
def push(x,d,eps):
    """the push, over a0, at the flux x: none up to the threshold d; then x = d + eps Z; from Z = d/(1 - d) on x = Z/(1 + Z) + eps Z"""
    e1=d/(1-d); b=1+eps-x; up=2*x/(b+np.sqrt(b*b+4*eps*x)); lin=(x-d)/eps
    return np.where(np.real(x)<=np.real(d),0*x,np.where(np.real(lin)<=np.real(e1),lin,up))
def store(x,d,eps):
    """what the push has stored: the integral of push from 0 to x"""
    Z=push(x,d,eps); e1=d/(1-d)
    return np.where(np.real(Z)<=np.real(e1),eps*Z*Z/2,eps*Z*Z/2+np.log(1+Z)+1/(1+Z)-np.log(1+e1)-1/(1+e1))
def dens(b,g,k,y,nu,kap,mu,dy,dnu,dkap,dmu,P,Q,Z,X,spl,M,m,gm,ym,kapm,pace):
    # g[...,4,4], k[...,c,4,4]
    gi=np.linalg.inv(g); det=np.linalg.det(g); vol=np.sqrt(-det)
    G=np.einsum('ncd,nadb->ncab',gi,k)+np.einsum('ncd,nbda->ncab',gi,k)-np.einsum('ncd,ndab->ncab',gi,k); G=G/2
    Lag=vol*(np.einsum('nab,ncad,ndbc->n',gi,G,G)-np.einsum('nab,ncab,ndcd->n',gi,G,G))
    lap=1/np.sqrt(-gi[:,0,0]); dgi00=-np.einsum('na,ncab,nb->nc',gi[:,0,:],k,gi[:,:,0]); dlap=lap[:,None]**3/2*dgi00
    clock=-lap[:,None]*gi[:,:,0]; dgi=-np.einsum('nad,ncde,neb->ncab',gi,k,gi)
    Th=sum(-(lap**3/2*dgi[:,a,0,0])*gi[:,a,0]-lap*dgi[:,a,a,0] for a in range(4))+np.einsum('naab,nb->n',G,clock)
    h=g[:,1:,1:]; ln=np.sqrt(np.einsum('nij,ni,nj->n',h,P,P)); thr=b.D0+b.tau*(mu-b.mu0); kk=4*np.pi*b.G/b.a0; W=b.a0/kk*store(kk*ln,thr,b.eps)
    lift=lambda V:np.einsum('ni,ni->n',V,dlap[:,1:])/lap
    rt=np.sqrt(np.linalg.det(h)); li=spl/(rt*lap)
    D=Lag/(16*np.pi*b.G)+vol*(np.einsum('ni,ni->n',P,dy)-W+y*nu+kap*mu+np.einsum('ni,ni->n',Q,dkap)+np.einsum('ni,ni->n',Z,dnu)+np.einsum('ni,ni->n',X,dmu))+vol*(y*lift(P)+kap*lift(Q))+vol*(4*Th*li-6*li**2)/(16*np.pi*b.G)
    V=np.concatenate([np.ones((len(M),1)),pace],1); lm=1/np.sqrt(-np.linalg.inv(gm)[:,0,0])
    return D-(M*np.sqrt(-np.einsum('nab,na,nb->n',gm,V,V))+m*(ym+kapm)*lm)
NG=8; NP=6
g,w=leggauss(NG)
# matrix: integral of the interpolating polynomial from -1 to node i
CI=np.zeros((NG,NG))
for j in range(NG):
    c=np.zeros(NG); 
    # lagrange basis via legendre expansion
    co=np.array([(2*k+1)/2*w[j]*Legendre.basis(k)(g[j]) for k in range(NG)])
    P=Legendre(co).integ(); CI[:,j]=P(g)-P(-1)
class World:
    def __init__(s,D0,eps,c1,c3,G=0.7,a0=1.3,mu0=0.4,tau=0.9,far=3.,spoil=None):
        s.D0,s.eps,s.G,s.a0,s.mu0,s.tau,s.c1,s.c3=D0,eps,G,a0,mu0,tau,c1,c3; lam=s.lam=a0; st=lambda x:store(x,D0,eps); pu=lambda x:push(x,D0,eps); Op=lambda Z:Z/(1+Z)+eps*Z
        def E(L,v): k=1-L*L*eps; A=L*L-k+L*v; return (A+np.sqrt(A*A+4*k*L*v))/(2*k)   # the push that has Z/L - L Op(Z) = v
        def Sl(L,t,Z): X=Z/L; return np.sqrt(1+t*t*(X*X-2*st(Op(Z))))-t*X
        def nodes(e): h=np.diff(e)/2; return (e[:-1,None]+h[:,None]*(g+1)),h[:,None]
        def cum(F,h): inn=h*(F@CI.T); tot=(h*F*w).sum(1); c=np.concatenate([[0],np.cumsum(tot)]); return c[:-1,None]+inn,c
        def matter(L,e,p0):   # t^2 (Z/L - L Op(Z)) = p, p' = t^2 J/S: solved by going round until nothing moves
            t,h=nodes(e); p=np.full_like(t,p0); pe=np.full(len(e),p0)
            for _ in range(12):
                Z=E(L,p/t**2); J=2*Z*Op(Z)-2*st(Op(Z))-(Z/L)**2; q,qe=cum(t*t*J/Sl(L,t,Z),h); step=abs(p0+q-p).max(); p,pe=p0+q,p0+qe
                if step<=1e-15*abs(p).max(): break
            Z=E(L,p/t**2); end=E(L,pe[-1]/e[-1]**2); q=(2/L*(Z/(1+Z))**2+t*(1/(1+Z)**2+eps)*J/Sl(L,t,Z))/(1/L-L*(1/(1+Z)**2+eps)); return Z,q,end
        def void(e,Phi,D):   # t (1 - S^2) = D + the integral of 2 t^2 store
            t,h=nodes(e); O=Phi/t**2; I,Ie=cum(2*t*t*st(O),h); d=D+I; S=np.sqrt(1-d/t); return S,(d/t-2*t*t*st(O))/(2*t*S),O,D+Ie[-1]
        near=lambda L,t,Z:t*(2*Sl(L,t,Z)*t*Z/L+2*t*t*st(Op(Z)))
        e1=np.linspace(0,c1,NP+1); Z1,q1,Zc=matter(2,e1,0.); Ph=c1*c1*Op(Zc); D1=near(2,c1,Zc)
        def gap(t): S,X,O,D=void(np.array([c1,t]),Ph,D1); S=np.sqrt(1-D/t); return pu(np.array(Ph/t**2))-(D/t-2*t*t*st(np.array(Ph/t**2)))/(2*t*S)
        lo,hi=c1*(1+1e-13),1.25*c1; assert gap(lo)>0>gap(hi)
        for _ in range(60): m=(lo+hi)/2; lo,hi=(m,hi) if gap(m)>0 else (lo,m)
        t2=s.t2=(lo+hi)/2; e2=np.linspace(c1,t2,NP//2+1); S2,X2,O2,_=void(e2,Ph,D1); Y=float(pu(np.array(Ph/t2**2)))
        e3=np.geomspace(t2,c3,2*NP+1); Z3,q3,Zh=matter(1,e3,t2*t2*(Y-Ph/t2**2)); P3=c3*c3*Op(Zh); t4=s.t4=c3*np.sqrt(Op(Zh)/D0); e4=np.linspace(c3,t4,NP//2+1); S4,X4,O4,A=void(e4,P3,near(1,c3,Zh)); e5=np.linspace(t4,far*t4,NP+1); S5,X5,O5,_=void(e5,P3,A)
        s.Phi,s.A,s.Zc,s.Y,s.Zh=Ph,A,Zc,Y,Zh; es=[e1,e2,e3,e4,e5]; T=[nodes(e) for e in es]; t=np.concatenate([a for a,_ in T]); h=np.concatenate([b for _,b in T]); n4=sum(len(e)-1 for e in es[:4])
        ti=[a for a,_ in T]; S=np.concatenate([Sl(2,ti[0],Z1),S2,Sl(1,ti[2],Z3),S4,S5]); X=np.concatenate([Z1/2,X2,Z3,X4,X5]); O=np.concatenate([Op(Z1),O2,Op(Z3),O4,O5]); Z=pu(O)
        q=np.concatenate([q1,0*S2,q3,0*S4,0*S5]); p=np.concatenate([2*q1,0*S2,q3,0*S4,0*S5]); sm=2*(S*X+t*st(O))/(1+S); s.t=t.ravel(); s.wt=(h*w).ravel()
        Iq,Iqe=cum(sm/S,h); In,Ine=cum(X/S,h); m=A/2; r4=(t4-m+np.sqrt(t4*t4-2*m*t4))/2; C=r4/(t4*np.exp(Iqe[n4])); B=np.exp(-Iq)/C; N=np.sqrt(1-A/t4)*np.exp(In-Ine[n4]); r=t/B/lam
        IY,IYe=cum(-N*Z/S,h); Yp=IY-IYe[n4]; dr=r/(t*S); kk=4*np.pi*G/a0; fl=lam*O/(4*np.pi*G); I3,_=cum(r**2*B**3*dr,h); IZ,_=cum(r**2*B**3*Yp*dr,h); IX,_=cum(r**2*N*B**3*lam*np.minimum(Z,D0/(1-D0))*tau/kk*dr,h)
        mm=(lam*B)**3*S*q/(lam*4*np.pi*G*t); M=(lam*B)**3*S*p/(lam*4*np.pi*G*t); a=lam*B*X; rad=t/B
        s.F={k:v.ravel() for k,v in dict(r=r,N=N,B=B,y=Yp/N,Pr=-fl/B,Qr=(mu0*I3-r*r*B*B*fl)/(r*r*B**3),Zr=IZ/(r*r*N*B**3),Xr=IX/(r*r*N*B**3),M=M,m=mm,a=a,pp=-lam*B*sm,dy=-lam*B*Z-Yp/N*a,drdt=dr).items()}
        s.S,s.O=S.ravel(),O.ravel(); R=lambda k:float(es[k][-1]*C*np.exp(Iqe[sum(len(e)-1 for e in es[:k+1])])/lam); s.R=[R(k) for k in range(4)]
        out=s.t>t4; s.schw=max(abs(s.F['N']**2-(1-A/s.t))[out].max(),abs(s.F['B']-(1+m/(2*rad.ravel()))**2)[out].max())
        for u,v in (spoil or {}).items(): s.F[u]=s.F[u]*v
def test(b,kinds,seed,where,width,na=16,nph=32):
    rng=np.random.default_rng(seed); F=b.F; nT=len(b.t); cg,cw=leggauss(na); ph=2*np.pi*np.arange(nph)/nph
    ct,pp=np.meshgrid(cg,ph,indexing='ij'); st=np.sqrt(1-ct**2); u=np.stack([st*np.cos(pp),st*np.sin(pp),ct],-1).reshape(-1,3); wu=(np.repeat(cw[:,None],nph,1)*2*np.pi/nph).ravel()
    nU=len(u); ex=lambda a:np.repeat(a,nU); U=np.tile(u,(nT,1)); r=ex(F['r']); x=r[:,None]*U; W=ex(b.wt*F['drdt']*F['r']**2)*np.tile(wu,nT)
    cen=where*np.array([.48,.6,.64]); wd=width; use=((x-cen)**2).sum(1)<44*wd**2; U,r,x,W=U[use],r[use],x[use],W[use]; ex=lambda a:np.repeat(a,nU)[use]   # beyond that the changes are below 1e-19
    n,B,y=ex(F['N']),ex(F['B']),ex(F['y']); X=B*B; a=ex(F['a'])[:,None]*U; p=ex(F['pp'])[:,None]*U; dy=ex(F['dy'])[:,None]*U
    K=len(r); g0=np.zeros((K,4,4),complex); g0[:,0,0]=-n*n
    for i in (1,2,3): g0[:,i,i]=X
    k0=np.zeros((K,4,4,4),complex)
    for c in range(3):
        k0[:,c+1,0,0]=-2*n*n*a[:,c]
        for i in (1,2,3): k0[:,c+1,i,i]=2*X*p[:,c]
    vec=lambda q:ex(F[q])[:,None]*U
    def bump():
        c0=rng.normal(); c1=rng.normal(size=3)/wd; q=x-cen; e=np.exp(-(q**2).sum(1)/wd**2); val=(c0+q@c1)*e; return val,(c1[None,:]-2*q/wd**2*(c0+q@c1)[:,None])*e[:,None]
    s=1e-30j; z0=np.zeros(K); zv=np.zeros((K,3)); H=np.zeros((K,4,4)); HK=np.zeros((K,4,4,4))
    if 'g' in kinds:
        for i in range(4):
            for j in range(i,4):
                v,d=bump(); vt,_=bump(); H[:,i,j]=H[:,j,i]=v
                for c in range(3): HK[:,c+1,i,j]=HK[:,c+1,j,i]=d[:,c]
    sc=lambda name:bump() if name in kinds else (z0,zv)
    fy,dfy=sc('y'); fn,dfn=sc('nu'); fk,dfk=sc('kap'); fm,dfm=sc('mu')
    ve=lambda name:np.stack([bump()[0] for _ in range(3)],1) if name in kinds else zv
    VP,VQ,VZ,VX,Vv=ve('P'),ve('Q'),ve('Z'),ve('Xi'),ve('v'); sp=0.
    if 'L' in kinds: sp=sum(bump()[1][:,i] for i in range(3))
    dN=(Vv*a).sum(1)*n; dB=(Vv*p).sum(1)*B; dyv=(Vv*dy).sum(1); gm=g0+s*H; gm[:,0,0]+=-2*n*dN*s
    for i in (1,2,3): gm[:,i,i]+=2*B*dB*s
    one=np.ones(K)
    v=dens(b,g0+s*H,k0+s*HK,y+s*fy,0*one+s*fn,0*one+s*fk,b.mu0*one+s*fm,dy+s*dfy,zv+s*dfn,zv+s*dfk,zv+s*dfm,vec('Pr')+s*VP,vec('Qr')+s*VQ,vec('Zr')+s*VZ,vec('Xr')+s*VX,s*sp*one,ex(F['M']),ex(F['m']),gm,y+s*fy+s*dyv,0*one+s*fk,s*Vv*0).imag/1e-30
    return (W*v).sum(),(W*abs(v)).sum()

ALL=('g','y','nu','kap','mu','P','Q','Z','Xi','v','L')
PLACES=('the centre',"the core's edge",'the gap','half way out in the halo',"the halo's edge","the push's end")
def place(b,i): R1,R2,R3,R4=b.R; return [(0,.5*R1),(R1,.4*R1),((R1+R2)/2,.15*R1),(R3/2,.2*R3),(R3,.3*R3),(R4,.3*R4)][i]
def worst(job):
    v,spoil,i=job; b=World(*v,spoil=spoil); b0=World(*v,spoil={'dy':0.}); o={}   # b0: the same world with the slope of the push's potential taken away. For P and v the pieces cancel at every place; b0 gives their size
    at=place(b,i); fine=(12,24) if spoil else ((8,16),(16,32),(40,80),(16,32),(18,36),(18,36))[i]
    for k in ALL:
        A,S=test(b,(k,),3,*at,*fine)
        if k in 'Pv': S=test(b0,(k,),3,*at,*fine)[1]
        o[k]=abs(A)/S if S>0 else abs(A)
    return o
def main():
  fine=True
  sets=((.0741,.003,5e-6,5e-5),(.125,1/64,2.5e-5,1.5e-4),(.02,1e-4,1.2e-7,4e-6)); n=len(PLACES)
  parts=(('rest mass','M'),('calm charge','m'),("clock's slope",'a'),("rods' slope",'pp'),('flux','Pr'),('first flow','Qr'),('second flow','Zr'),('third flow','Xr'),('potential','y'))
  with ProcessPoolExecutor(6) as pool: got=list(pool.map(worst,[(v,None,i) for v in sets for i in range(n)]+[(sets[0],{q:1.01},i) for _,q in parts for i in (1,)]))
  print('A. first change of the whole action, over the size of its pieces: the worst of %d places (%s)'%(n,', '.join(PLACES)))
  for i,v in enumerate(sets):
    r=got[n*i:n*i+n]; m={k:max(q[k] for q in r) for k in ALL}; good=max(m.values())<1e-7; fine&=good
    print("  threshold %g, eps %g, core %g, halo's edge %g:"%v,' '.join('%s %.0e'%q for q in m.items()),'' if good else 'NOT zero: '+str(r),flush=True)
  print('B. one part of the world one percent off, seen at the core\'s edge: the largest first change (above 1e-4 is seen)')
  seen=0
  for j,(name,q) in enumerate(parts):
    o=got[n*len(sets)+j]; k=max(o,key=o.get); seen+=o[k]>1e-4; print('  %s: %.0e (field %s)'%(name,o[k],k),flush=True)
  print('  seen: %d of %d'%(seen,len(parts))); fine&=seen==len(parts)
  rng=np.random.default_rng(5); bad=num=0; q=1e-9; far=[1e9,-1e9]; wide=0.
  T=[(.0741,.003,5e-6,5e-5),(.0741,.003,5e-6,1e-5),(.0741,.003,5e-9,5e-8),(.125,1/64,2.5e-5,1.5625e-4),(.125,1/64,1.24e-4,1.5625e-4),(.125,1e-9,2.5e-5,1.5e-4),(1e-3,1.25e-4,1.3e-11,1e-8),(1e-3,1e-8,1.25e-11,1e-8)]
  while len(T)<80:
      D=.125*10**rng.uniform(-2,0); e=D/8*10**rng.uniform(-5,0); c3=D*D/100*10**rng.uniform(-4,0); c1=c3*D/.8*(.8/(1.25*D))**rng.uniform(0,.999)
      if 1.25*c1<c3: T.append((D,e,c1,c3))
  for D0,eps,c1,c3 in T:
      G,a0=10**rng.uniform(-1,1,2); b=World(D0,eps,c1,c3,G=G,a0=a0,mu0=rng.normal()); F=b.F; t=b.t; t2,t4=b.t2,b.t4; co=t<c1; gp=(t>c1)&(t<t2); ha=(t>t2)&(t<c3); no=t>c3; A=t/a0
      pull=F['a']/F['B']; E=-(F['dy']+F['y']*F['a'])/F['B']; x=4*np.pi*G*abs(F['Pr'])*F['B']/a0; Mc=(b.wt*F['drdt']*4*np.pi*F['r']**2*(F['M']-F['m']))[co].sum(); err=(pull**2/(a0+pull)-eps*pull-G*Mc/A**2)/(a0*a0*A)
      v4=(t*pull/a0/b.S)**2; W=G*Mc*a0
      c={'edges':c1<t2<c3<t4,'gap':t2<=1.25*c1,"the push's end":D0*t4**2<=c3**2*(1+q),'core':(F['m'][co]>0).all() and np.allclose(F['M'][co],2*F['m'][co],rtol=1e-12),'halo':(F['m'][ha]>0).all() and np.allclose(F['M'][ha],F['m'][ha],rtol=1e-12),'no matter elsewhere':not F['M'][gp|no].any() and not F['m'][gp|no].any(),
         'the push acts within':(x[t<t4]>D0).all(),'and not beyond':(x[t>t4]<=D0*(1+q)).all(),"the push's rule":abs(push(x,D0,eps)-E/a0).max()<1e-7*(1/eps)**.5*max(E.max()/a0,1),'held':(abs(F['M']*pull-F['m']*E)<=q*F['M']*pull).all(),
         'strong':(E[t<c3]>=a0*D0/(1-D0)*(1-q)).all() and (E[co]>=2.9*a0).all(),"the halo's start":b.Y>=.9 and (pull[ha]<=1.1*a0).all(),'the mass in the middle':abs(W-b.Phi)<1e-9*b.Phi and .7*c1**2<=W<=.9*c1**2,'the law of galaxies':(abs(err[ha])<=2).all(),
         'speeds':(.95*W<=v4[ha]).all() and (v4[ha]<=1.2*W*(1+pull[ha]/a0)).all(),'mass above zero':b.A>0,'Schwarzschild outside':b.schw<1e-9}
      num+=1; bad+=sum(not v for v in c.values()); [print('  FAILS',k,(D0,eps,c1,c3)) for k,v in c.items() if not v]; far=[min(far[0],err[ha].min()),max(far[1],err[ha].max())]; wide=max(wide,t2/c1)
  print("C. %d worlds, %d of %d claims fail; the error of the law of galaxies, over a0^2 A, lies between %.3f and %.3f (at most 2 either way is claimed); the gap ends at %.3f cores at the most"%(num,bad,num*len(c),*far,wide)); fine&=bad==0
  print('D. eps 0.003, threshold 0.0741, H0 = 67.4 km/s/Mpc, a halo out to ten cores. M is the core\'s excess, its rest mass less its charge; its rest mass is 2 M')
  cc,GN,kpc,Msun=299792458.,6.6743e-11,3.0856775814913673e19,1.98892e30
  for foot,a0 in A0.items():
      for Mt in (1e10,1e11):
          c1=np.sqrt(GN*Mt*Msun*a0/cc**4/.7626)
          for _ in range(4): b=World(.0741,.003,c1,10*c1); c1*=np.sqrt(GN*Mt*Msun*a0/cc**4/b.Phi)
          b=World(.0741,.003,c1,10*c1); t=b.t; ha=(t>b.t2)&(t<b.c3); X=(b.F['a']/b.F['B']/b.a0)[ha]; v=np.sqrt(t[ha]*X/b.S[ha])*cc/1e3; L=cc*cc/a0/kpc; err=abs(X**2/(1+X)-.003*X-b.Phi/t[ha]**2)/(b.Phi/t[ha]**2)
          kv=np.sqrt(b.Phi/t[ha])*cc/1e3
          print('  %s, %.0e Msun: core %.1f kpc, halo %.1f to %.0f kpc, push ends at %.0f kpc; speeds %.0f to %.0f km/s (largest over smallest %.3f), by Newton around an ordinary mass M %.0f to %.0f; the law off by at most %.0e of its size; mass seen from outside %.1f M'%(foot,Mt,c1*L,b.t2*L,b.c3*L,b.t4*L,v.min(),v.max(),v.max()/v.min(),kv.min(),kv.max(),err.max(),b.A/2/b.Phi))
          fine&=v.max()/v.min()<=1.3
  print('ALL AS CLAIMED' if fine else 'NOT ALL AS CLAIMED'); sys.exit(0 if fine else 1)
if __name__=='__main__': main()
