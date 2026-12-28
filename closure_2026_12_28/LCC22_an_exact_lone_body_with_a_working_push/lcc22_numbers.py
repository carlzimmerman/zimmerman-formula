#!/usr/bin/env python3
"""LCC22, a check by numbers that does not use the Lean files. python3 lcc22_numbers.py (needs numpy; about a minute).
A. The whole action is written out again from its definitions, for the lone ball, and its first change is worked out for random smooth changes of each field, at the centre, half way and at the edge: it must vanish.
B. The same for spoiled balls, one part of the world one percent off: that must be seen.
C. What `Lone` says of the ball, entry by entry as far as it can be computed, for 70 sets of numbers.
D. How large such a ball would be, with the record's numbers, on each footing by itself.
Not tested by A: the flows Q, Z, Xi and the helper L (in this world every piece of their first change is zero by itself: the 0e+00 below), changes that depend on time, and the higher stretch of the push's rule, which the ball never reaches. For these the Lean proof stands alone.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from numpy.polynomial.legendre import leggauss, Legendre
np.seterr(all='ignore')
A0={'canonical':9.36e-11,'alt':1.13e-10}   # m/s^2, H0 = 67.4
def dens(b,g,k,y,nu,kap,mu,dy,dnu,dkap,dmu,P,Q,Z,X,spl,M,m,gm,ym,kapm,pace):
    # g[...,4,4], k[...,c,4,4]
    gi=np.linalg.inv(g); det=np.linalg.det(g); vol=np.sqrt(-det)
    low=k.transpose(0,2,3,1) # placeholder
    G=np.einsum('ncd,nadb->ncab',gi,k)+np.einsum('ncd,nbda->ncab',gi,k)-np.einsum('ncd,ndab->ncab',gi,k); G=G/2
    Lag=vol*(np.einsum('nab,ncad,ndbc->n',gi,G,G)-np.einsum('nab,ncab,ndcd->n',gi,G,G))
    lap=1/np.sqrt(-gi[:,0,0]); dgi00=-np.einsum('na,ncab,nb->nc',gi[:,0,:],k,gi[:,:,0]); dlap=lap[:,None]**3/2*dgi00
    clock=-lap[:,None]*gi[:,:,0]; dgi=-np.einsum('nad,ncde,neb->ncab',gi,k,gi)
    Th=sum(-(lap**3/2*dgi[:,a,0,0])*gi[:,a,0]-lap*dgi[:,a,a,0] for a in range(4))+np.einsum('naab,nb->n',G,clock)
    h=g[:,1:,1:]; ln=np.sqrt(np.einsum('nij,ni,nj->n',h,P,P)); thr=b.D0+b.tau*(mu-b.mu0); kk=4*np.pi*b.G/b.a0; u=kk*ln-thr
    W=np.where(u.real>0,b.a0/(2*kk*b.eps)*u*u,0)
    lift=lambda V:np.einsum('ni,ni->n',V,dlap[:,1:])/lap
    rt=np.sqrt(np.linalg.det(h)); li=spl/(rt*lap)
    D=Lag/(16*np.pi*b.G)+vol*(np.einsum('ni,ni->n',P,dy)-W+y*nu+kap*mu+np.einsum('ni,ni->n',Q,dkap)+np.einsum('ni,ni->n',Z,dnu)+np.einsum('ni,ni->n',X,dmu))+vol*(y*lift(P)+kap*lift(Q))+vol*(4*Th*li-6*li**2)/(16*np.pi*b.G)
    V=np.concatenate([np.ones((len(M),1)),pace],1); lm=1/np.sqrt(-np.linalg.inv(gm)[:,0,0])
    return D-(M*np.sqrt(-np.einsum('nab,na,nb->n',gm,V,V))+m*(ym+kapm)*lm)
NG=8; NP=5
g,w=leggauss(NG)
# matrix: integral of the interpolating polynomial from -1 to node i
CI=np.zeros((NG,NG))
for j in range(NG):
    c=np.zeros(NG); 
    # lagrange basis via legendre expansion
    co=np.array([(2*k+1)/2*w[j]*Legendre.basis(k)(g[j]) for k in range(NG)])
    P=Legendre(co).integ(); CI[:,j]=P(g)-P(-1)
class Ball:
    def __init__(s,D0,eps,dl,G=0.7,a0=1.3,mu0=0.4,tau=0.9,far=3.,spoil=None):
        s.D0,s.eps,s.dl,s.G,s.a0,s.mu0,s.tau=D0,eps,dl,G,a0,mu0,tau; s.k=1/((1-eps)*(1-dl)**2); s.lam=a0*D0*np.sqrt(s.k); s.ek=eps*s.k
        fd=s.f(dl); wd=np.sqrt(1+s.ek*fd**2); s.sd=np.sqrt(1+dl*dl)-dl*wd; s.Q=dl*dl*(1+s.ek*fd); s.t2=np.sqrt(s.Q); s.al0=dl*(1-s.sd**2)
        s.aoo=s.alpha(s.t2); m=s.aoo/2; t2=s.t2; tau2=(t2-m+np.sqrt(t2*t2-2*m*t2))/2
        cuts=[0,dl,t2,far*t2]; T=[];W=[];pan=[]
        for i in range(3):
            e=np.linspace(cuts[i],cuts[i+1],NP+1)
            for a,b in zip(e[:-1],e[1:]): T.append(a+(b-a)*(g+1)/2); W.append((b-a)/2*w); pan.append((b-a)/2)
        t=np.array(T); s.t=t.ravel(); s.wt=np.array(W).ravel(); hp=np.array(pan)[:,None]
        def cum(F): # F at nodes -> integral from 0 at nodes, and at the panel ends
            F=F.reshape(-1,NG); inn=hp*(F@CI.T); tot=(hp*F*w).sum(1); st=np.concatenate([[0],np.cumsum(tot)]); return (st[:-1,None]+inn).ravel(),st
        s.nin=2*NP
        t=s.t; ins=t<=dl; sg=s.sig(t); z=s.z(t); x=np.where(ins,t*np.sqrt(1+s.ek*s.f(t)**2),(1-sg**2-eps*z**2)/(2*sg))
        Iq,Iqe=cum((1-sg)/(t*sg)); Inu,Inue=cum(x/(t*sg))
        s.C=tau2/(t2*np.exp(Iqe[s.nin])); s.CN=s.sd/np.exp(Inue[NP]); B=np.exp(-Iq)/s.C; N=s.CN*np.exp(Inu); r=t/B/s.lam
        s.schw=np.abs(N**2-(1-s.aoo/t))[t>t2].max(), np.abs(B-(1+m/(2*(t/B)))**2)[t>t2].max()
        IY,IYe=cum(-N*z/(t*sg)); Y=IY-IYe[s.nin]
        pi=np.where(ins,1/np.sqrt(s.k)+eps*z/t,s.Q/(np.sqrt(s.k)*t*t)); p=s.lam*pi/(4*np.pi*G)
        h=1e-5*dl; et=lambda u:np.sqrt(s.k)*s.f(u); vp=np.where(ins,2/np.sqrt(s.k)+2*eps*et(t)+eps*t*(et(t+h)-et(t-h))/(2*h),0)
        mm=s.lam*sg*B*B*vp/(4*np.pi*G*r); M=mm*z/x
        drdt=r/(t*sg); kk=4*np.pi*G/a0; slope=s.lam*z/t
        I3,_=cum(r**2*B**3*drdt); IZ,_=cum(r**2*B**3*Y*drdt); IX,_=cum(r**2*N*B**3*slope*tau/kk*drdt)
        s.F=dict(r=r,N=N,B=B,y=Y/N,Pr=-p/B,Qr=(mu0*I3-r*r*B*B*p)/(r*r*B**3),Zr=IZ/(r*r*N*B**3),Xr=IX/(r*r*N*B**3),M=M,m=mm,a=x/r,pp=(sg-1)/r,dy=-z/r-(Y/N)*x/r,drdt=drdt)
        s.rR=r[ins].max(); s.push_ends=(t2/np.exp(-Iqe[s.nin]))/(dl/np.exp(-Iqe[NP]))
        for a,b in (spoil or {}).items(): s.F[a]=s.F[a]*b
    def f(s,t): S=np.sqrt(4*(1+s.ek)+(4+3*s.ek)*t*t); return (4+3*t*t)/(4+4*t*t+t*S)
    def z(s,t): return np.where(t<=s.dl,np.sqrt(s.k)*t*s.f(t),np.maximum(s.Q/np.maximum(t,1e-300)-t,0)/(s.eps*np.sqrt(s.k)))
    def alpha(s,t):
        u=np.minimum(t,s.t2); Q=s.Q; F=lambda v:-Q*Q/v-2*Q*v+v**3/3
        return s.al0+(F(u)-F(s.dl))/s.ek
    def sig(s,t):
        ins=np.sqrt(1+t*t)-t*np.sqrt(1+s.ek*s.f(t)**2); tt=np.maximum(t,s.dl); return np.where(t<=s.dl,ins,np.sqrt(1-s.alpha(tt)/tt))
def test(b,kinds,seed,where,width,na=12,nph=24):
    rng=np.random.default_rng(seed); F=b.F; nT=len(b.t); cg,cw=leggauss(na); ph=2*np.pi*np.arange(nph)/nph
    ct,pp=np.meshgrid(cg,ph,indexing='ij'); st=np.sqrt(1-ct**2); u=np.stack([st*np.cos(pp),st*np.sin(pp),ct],-1).reshape(-1,3); wu=(np.repeat(cw[:,None],nph,1)*2*np.pi/nph).ravel()
    nU=len(u); ex=lambda a:np.repeat(a,nU); U=np.tile(u,(nT,1)); r=ex(F['r']); x=r[:,None]*U; W=ex(b.wt*F['drdt']*F['r']**2)*np.tile(wu,nT)
    n,B,y=ex(F['N']),ex(F['B']),ex(F['y']); X=B*B; a=ex(F['a'])[:,None]*U; p=ex(F['pp'])[:,None]*U; dy=ex(F['dy'])[:,None]*U
    K=len(r); g0=np.zeros((K,4,4),complex); g0[:,0,0]=-n*n
    for i in (1,2,3): g0[:,i,i]=X
    k0=np.zeros((K,4,4,4),complex)
    for c in range(3):
        k0[:,c+1,0,0]=-2*n*n*a[:,c]
        for i in (1,2,3): k0[:,c+1,i,i]=2*X*p[:,c]
    vec=lambda q:ex(F[q])[:,None]*U
    rs=b.rR; cen=where*rs*np.array([.48,.6,.64]); wd=width*rs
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
def worst(job):
    v,spoil,at=job; b=Ball(*v,spoil=spoil); b0=Ball(*v,spoil={'dy':0.}); o={}   # b0: the same ball with the slope of the push's potential taken away. For P and v the pieces cancel at every place; b0 gives their size
    for k in ALL:
        A,S=test(b,(k,),3,*at,*((16,32) if k=='g' else (10,20)))
        if k in 'Pv': S=test(b0,(k,),3,*at,10,20)[1]
        o[k]=abs(A)/S if S>0 else abs(A)
    return o
def main():
  global NP
  fine=True
  sets3=((.0741,.003,.035),(.3,.1,.1),(2.,.5,.1)); places=((0,.5),(.5,.5),(1.,.4))
  parts=(('rest mass','M'),('calm charge','m'),("clock's slope",'a'),("rods' slope",'pp'),('flux','Pr'),('first flow','Qr'),('second flow','Zr'),('third flow','Xr'),('potential','y'))
  with ProcessPoolExecutor(3) as pool: got=list(pool.map(worst,[(v,None,at) for v in sets3 for at in places]+[((.3,.1,.1),{q:1.01},(.5,.5)) for _,q in parts]))
  print("A. first change of the whole action, over the size of its pieces: the worst of three places")
  for i,v in enumerate(sets3):
    r=got[3*i:3*i+3]; m={k:max(q[k] for q in r) for k in ALL}; good=max(m.values())<1e-8; fine&=good
    print("  threshold %g, eps %g, depth %g:"%v,' '.join('%s %.0e'%q for q in m.items()),'' if good else 'NOT zero',flush=True)
  print("B. one part of the world one percent off: the largest first change (above 1e-4 is seen)")
  seen=0
  for (name,q),o in zip(parts,got[9:]):
    k=max(o,key=o.get); seen+=o[k]>1e-4; print('  %s: %.0e (field %s)'%(name,o[k],k),flush=True)
  print('  seen: %d of %d'%(seen,len(parts))); fine&=seen==len(parts)
  NP=8; rng=np.random.default_rng(5); bad=n=0; hi=1.
  sets=[(.0741,.003,.035),(.0741,.003,1e-3),(.0741,.003,1e-6),(.7,.5,.1),(.203,.003,.1),(.2001,1e-4,.1),(50.,.5,.1),(3.,.3,.01),(.52,.5,.01),(.501,.5,5e-4)]
  for _ in range(60):
      e=10**rng.uniform(-6,np.log10(.5)); d=10**rng.uniform(-6,-1); sets.append(((e+2*d)*10**rng.uniform(0,2),e,d))
  for D0,eps,dl in sets:
      G,a0=10**rng.uniform(-1,1,2); b=Ball(D0,eps,dl,G=G,a0=a0,mu0=rng.normal()); F=b.F; t=b.t; ins=t<=dl; sh=(t>dl)&(t<b.t2); far=t>b.t2; g0=a0*D0/(1-eps); q=1e-9
      pull=F['a']/F['B']; E=-(F['dy']+F['y']*F['a'])/F['B']; kp=4*np.pi*G*abs(F['Pr'])*F['B']/a0; M,m=F['M'][ins],F['m'][ins]
      c={'charge above zero':(m>0).all(),'rest mass no less':(M>=m*(1-q)).all(),'and little more':((1-dl)*M<=m*(1+q)).all(),'pull and push':(pull[ins]>=g0*(1-q)).all() and (E[ins]>=pull[ins]*(1-q)).all() and ((1-dl)**2*E[ins]<=g0*(1+q)).all(),
         'below the law of galaxies':(E/a0/(1+E/a0)<=D0*(1+q)).all(),'acts in the ball and the shell':(kp[ins|sh]>D0).all(),'and not beyond':(kp[far]<=D0*(1+q)).all(),"the push's rule":abs(np.maximum(kp-D0,0)/eps-E/a0).max()<1e-6*max(E.max()/a0,1),
         'size':abs(dl/b.lam-dl*(1-dl)*np.sqrt(1-eps)/(a0*D0))<1e-9*dl/b.lam,'edges':(b.t2/dl)**2<=(1+eps/((1-eps)*(1-dl)**2))*(1+q),'mass above zero':b.aoo>0,'Schwarzschild outside':max(b.schw)<1e-6}
      n+=1; bad+=sum(not v for v in c.values()); [print('  FAILS',k,(D0,eps,dl)) for k,v in c.items() if not v]
      s=M*F['r'][ins]; hi=max(hi,s.max()/s.min())
  print('C. %d balls, %d of %d claims fail; distance times rest mass varies within a ball by a factor of %.2f at the most'%(n,bad,n*len(c),hi)); fine&=bad==0
  print('D. eps 0.003, threshold 0.0741, H0 = 67.4 km/s/Mpc: area radius, mass, speed of a circling body at the edge (seen by an observer at rest there), pull at the edge')
  cc,GN,Mpc,Msun=299792458.,6.6743e-11,3.0856775814913673e22,1.98892e30
  for foot,a0 in A0.items():
      for d in (1e-6,.035):
          b=Ball(.0741,.003,d); R=d*(1-d)*np.sqrt(1-.003)*cc**2/(a0*.0741); X=np.sqrt(1+b.ek*b.f(d)**2); pull=a0*.0741*np.sqrt(b.k)*X   # at the edge
          print('  %s, depth %g: %.3g Mpc, %.2g Msun, %.0f km/s, %.2g m/s^2'%(foot,d,R/Mpc,b.aoo/2*cc**4/(a0*.0741*np.sqrt(b.k))/GN/Msun,np.sqrt(d*X/b.sig(np.array([d]))[0])*cc/1e3,pull))
  print('ALL AS CLAIMED' if fine else 'NOT ALL AS CLAIMED'); sys.exit(0 if fine else 1)
if __name__=='__main__': main()
