#!/usr/bin/env python3
"""LCC21 by numbers, apart from Lean. The world is written here from the formulas of LCC21_World1, 3 and 10, at the pace 1.
A. The whole action (Lean's `dens`, written out again from its definitions, with the first stretch of the push's rule) and the matter: the first change under every change of every field, all ten parts of the metric, y, nu, kap, mu, P, Q, Z, Xi, the helper, and the place of each kind of matter. Slopes of the action by complex steps, slopes along the height by differences. All must be zero. Taken as given here and tested in B: that the push is on the first stretch of its rule. Forces on the matter are taken along the height only (along the sheets nothing changes); the helper's equation is empty at rest.
B. The signs of the matter, how much calm charge there is, how fast the streams are, and that the push stays on the first stretch of its rule.
C. The price: the balance that LCC21_Flat proves for every flat-sheet world at rest, on this world; how much of its steepness is needed; Lambda from the energy equation as in LCC21_Below.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED; footings never pooled."""
import sys
import numpy as np
pi=np.pi
def world(G,a0,D0,eps,om,n):
    x=(np.arange(n)+.5)*2*pi/n; h=2*pi/n; c,s=np.cos(x),np.sin(x); q=np.maximum(1-4*c*c,0); B=np.maximum(4*c*c-1,0)
    w=om*s*q**4; w1=om*(c*q**4+32*c*s*s*q**3); w2=om*(-s*q**4+(96*c*c*s-32*s**3)*q**3+768*c*c*s**3*q**2)
    prim=lambda u: u-16*u**3/3+96*u**5/5-256*u**7/7+256*u**9/9
    H=om*(prim(.5)-prim(np.clip(c,-.5,.5))); N=1+H; ph=om*c; ph1=-om*s; b=np.exp(om**2/40*q**5)/N
    r0=1/(4+eps); et=eps*r0**2; qh=w*ph-w/N; qh1=w1*ph+w*ph1-w1/N+w*w/N**2
    E=(1-et*(1+2*w1)**2-N**2*ph**2)/N; E1=(-4*et*(1+2*w1)*w2-2*N*w*ph**2-2*N**2*ph*ph1-E*w)/N; l=np.sqrt(E)
    R=r0*(H+w*w); R1=r0*w*(1+2*w1); j=R1/(l*N); j1=r0*(w1*(1+2*w1)+2*w*w2)/(l*N)-j*(E1/(2*E)+w/N)
    F=s*s+B*B; T=s/np.sqrt(F); T1=c*B*(B+8*s*s)/(F*np.sqrt(F)); dl=2*r0*om; kf=dl*T+eps*j; J1=2*b*b*qh*kf+b*b*(dl*T1+eps*j1)
    L=dl/(a0*D0); U=L/(8*pi*G); m1=1/(8*pi*G*r0*L*L); kk=4*pi*G/a0
    py=(w*w*ph/N+w1*ph+w*ph1-w*ph*E1/(2*E)+qh**2-E*(2*dl*T*j+eps*j*j-w*w/N))/E
    rh=1-2*(qh1/E-qh*E1/(2*E*E))-3*qh**2/E-eps*j*j; sq=np.sqrt(N*N-b*b/4)
    Ms=2*U*l*N*py*sq; ms=2*U*l*N*py*(N+b*b*(1/N-ph)/4)/(r0*(1+2*w1)); M0=U*(l*b*b*rh-8*l*N*N*py); m0=U*(l*b*b/r0+2*J1)-4*ms
    I0=np.sum(l*b*b)*h; I1=np.sum(b*b*np.abs(R1))*h; Y0=np.sum(l*b*b*R)*h/I0; tau=kk*L*(r0+Y0)*I0/I1
    return dict(locals())
def dens_parts(par,g,k,y,dy,nu,dnu,kap,dkap,mu,dmu,P,Q,Z,Xi,sp,thr):
    # g (n,4,4), k (n,4,4,4) k[c][a][b]
    G,a0,eps,Lam=par
    gi=np.linalg.inv(g); vol=np.sqrt(-np.linalg.det(g))
    t=np.einsum('ncd,nadb->ncab',gi,k)+np.einsum('ncd,nbda->ncab',gi,k)-np.einsum('ncd,ndab->ncab',gi,k); Gm=t/2
    Lag=vol*(np.einsum('nab,ncad,ndbc->n',gi,Gm,Gm)-np.einsum('nab,ncab,ndcd->n',gi,Gm,Gm))
    lapse=1/np.sqrt(-gi[:,0,0]); clock=-(lapse[:,None]*gi[:,:,0])
    dinv=-np.einsum('nad,ncde,neb->ncab',gi,k,gi)
    Th=np.einsum('na,na->n',-(lapse[:,None]**3/2*dinv[:,:,0,0]),gi[:,:,0])-lapse*np.einsum('naa->n',dinv[:,:,:,0])+np.einsum('naab,nb->n',Gm,clock)
    slip=lapse[:,None]**3/2*dinv[:,:,0,0]
    h=g[:,1:,1:]; rt=np.sqrt(np.linalg.det(h))
    p2=np.einsum('nij,ni,nj->n',h,P,P)
    th=thr(mu); kk=4*pi*G/a0
    D=kk*np.sqrt(p2+0j)
    ex=np.where(D.real>th.real,D-th,0)          # range D <= th(1+eps)
    W=a0/kk*ex**2/(2*eps)
    ln=slip[:,1:]/lapse[:,None]
    s=sp/(rt*lapse)
    return (Lag-2*Lam*vol)/(16*pi*G)+vol*(np.einsum('ni,ni->n',P,dy+y[:,None]*ln)-W+y*nu+kap*mu+np.einsum('ni,ni->n',Q,dkap+kap[:,None]*ln)+np.einsum('ni,ni->n',Z,dnu)+np.einsum('ni,ni->n',Xi,dmu))+vol*(4*Th*s-6*s*s)/(16*pi*G)
def mat(M,m,g,y,kap,V):
    gi=np.linalg.inv(g); lapse=1/np.sqrt(-gi[:,0,0]); vv=np.einsum('nab,a,b->n',g,V,V)
    return M*np.sqrt(-vv)+m*(y+kap)*lapse

def action(G,a0,D0,eps,om,n,spoil=''):
    f=world(G,a0,D0,eps,om,n); g=lambda k:f[k]
    if spoil: f=dict(f); f.update(SPOIL[spoil](f))
    L,NN,l,b,E,w,h,tau,m1,U=(g(k) for k in ('L','N','l','b','E','w','h','tau','m1','U')); o=np.zeros(n)
    N=2*L*NN; Nx=2*L*w; X=L*L*E; Z=L*L*b*b; bx=b*g('qh'); Lam=-1/L**2*(1+f.get('dLam',0))
    met=np.zeros((n,4,4)); met[:,0,0]=-N*N; met[:,1,1]=X; met[:,2,2]=met[:,3,3]=Z
    k=np.zeros((n,4,4,4)); k[:,1,0,0]=-2*N*Nx; k[:,1,1,1]=L*L*g('E1'); k[:,1,2,2]=k[:,1,3,3]=2*L*L*b*bx
    v3=lambda c: np.stack([c,o,o],1)
    y=(g('Y0')-g('R'))/NN; yp=-g('R1')/NN-y*w/NN; ka=-(g('r0')+g('Y0'))/NN; kp=-ka*w/NN
    P=-g('kf')/(4*pi*G*L*L*l); V=NN*l*b*b
    cum=lambda F: np.cumsum(F)*h-F*h/2
    ze=cum(l*b*b*(g('Y0')-g('R')))/V; xi=cum(b*b*np.abs(g('R1'))*tau/(g('kk')*L)-l*b*b*(g('r0')+g('Y0')))/V
    thr=lambda m: D0*np.exp(tau*(m-m1)/D0)
    base=dict(g=met,k=k,y=y,dy=v3(yp),nu=m1+o,dnu=v3(o),kap=ka,dkap=v3(kp),mu=m1+o,dmu=v3(o),P=v3(P),Q=v3(P),Z=v3(ze),Xi=v3(xi),sp=o)
    par=(G,a0,eps,Lam); hh=1e-30
    def dd(key,idx):
        z={a:np.array(c,dtype=complex) for a,c in base.items()}; z[key][(slice(None),)+idx]+=1j*hh
        return dens_parts(par,thr=thr,**z).imag/hh
    kinds=[(g('M0'),g('m0'),(1.,0,0,0))]+[(g('Ms'),g('ms'),u) for u in ((1.,0,1,0),(1.,0,-1,0),(1.,0,0,1),(1.,0,0,-1))]
    def dmat(key,idx):
        r=0
        for M,m,u in kinds:
            z={'g':met.astype(complex),'y':y.astype(complex),'kap':ka.astype(complex)}; z[key][(slice(None),)+idx]+=1j*hh
            r=r+mat(M,m,z['g'],z['y'],z['kap'],np.array(u)).imag/hh
        return r
    ddx=lambda F:(8*(np.roll(F,-1)-np.roll(F,1))-(np.roll(F,-2)-np.roll(F,2)))/(12*h)
    out={}
    def put(name,r,scale): out[name]=np.abs(r).max()/np.abs(scale).max()
    size=[-met[:,0,0],met[:,1,1],met[:,2,2],met[:,3,3]]
    for a in range(4):
        for c in range(4):
            r1=dd('g',(a,c)); fl=dd('k',(1,a,c)); put(f'g{a}{c}',r1-ddx(fl)-dmat('g',(a,c)),np.abs(Lam)*N*np.sqrt(X)*Z/(16*pi*G)/np.sqrt(size[a]*size[c]))
    for nm,dn in (('y','dy'),('nu','dnu'),('kap','dkap'),('mu','dmu')):
        r1=dd(nm,()); r2=dmat(nm,()) if nm in ('y','kap') else 0; f1=ddx(dd(dn,(0,))); put(nm,r1-f1-r2,np.abs(r1)+np.abs(r2)+np.abs(f1))
    vol=N*np.sqrt(X)*Z
    for nm in 'P Q Z Xi'.split():
        for i in range(3): put(nm+str(i),dd(nm,(i,)),vol*(np.abs(w).max()*g('r0') if nm=='P' else 1))
    put('helper',dd('sp',()),1/(16*pi*G)*np.ones(n)*np.sqrt(-Lam))
    for i,(M,m,u) in enumerate(kinds):
        F=k[:,1]; z=mat(M,m,met+1j*hh*F,y+1j*hh*yp,ka+1j*hh*kp,np.array(u)).imag/hh; put(f'place{i}',z,g('M0')*np.abs(Nx).max())
    return max(out.items(),key=lambda t:t[1]),max(out[f'place{i}'] for i in range(5)),out
SPOIL={'streams taken away':lambda f:dict(Ms=0*f['Ms'],ms=0*f['ms']),'streams a tenth heavier':lambda f:dict(Ms=1.1*f['Ms']),'Lambda larger by depth^2':lambda f:dict(dLam=f['om']**2),'rest mass more by depth^2':lambda f:dict(M0=f['M0']*(1+f['om']**2)),
  'threshold 1 per cent less steep':lambda f:dict(tau=.99*f['tau']),'push at the edge 1 per cent stronger':lambda f:dict(kf=f['kf']+.01*f['eps']*f['j'])}
def signs(G,a0,D0,eps,om,n=20000):
    f=world(G,a0,D0,eps,om,n); M0,m0,Ms,ms,U,q=(f[k] for k in ('M0','m0','Ms','ms','U','q'))
    return dict(M0=M0.min()/U,m0=(m0*f['r0']).min()/U,Ms=(Ms/M0).max()/om**2,ms=(ms/m0).max()/om**2,only=(Ms[q>1e-3]>0).all() and (Ms[q==0]==0).all() and (ms[q==0]==0).all(),
        charge=(m0.sum()+4*ms.sum())/(M0.sum()+4*Ms.sum()),speed=(f['b']/(2*f['N'])).max(),run=4*Ms.sum()/M0.sum(),first=((np.abs(f['kf'])/f['dl']-1)/eps).max(),push=np.abs(f['j']).max()/f['dl'],share=(f['N'].max()-1)/om)
def price(G,a0,D0,eps,om,n=200000):
    f=world(G,a0,D0,eps,om,n); g=lambda k:f[k]
    L,NN,l,b,M0,Ms,j=(g(k) for k in ('L','N','l','b','M0','Ms','j')); j=np.abs(j); N=2*L*NN; X=L*L*g('E'); Z=L*L*b*b
    W=eps*j**2/(8*pi*G*L*L); H=(2*g('dl')*j+eps*j**2)/(8*pi*G*L*L); less=a0*j/(4*pi*G*L)      # what the push stores; its pull times its flux, less W; how W falls when the threshold rises
    ga=NN/g('sq'); root=L**3*l*b*b; rN=root*N; e1=np.sum(M0*N)+4*np.sum(Ms*N*(1.5*ga-.5/ga)); e0=np.sum(M0*N)+4*np.sum(Ms*N); hs,ws=np.sum(rN*H),np.sum(rN*W)
    steep=g('tau')*g('m1')/D0; bal=(e1+hs+ws)/(D0*np.sum(rN*less))/steep-1; least=(e0+hs+ws)/hs/steep
    phi=1/Z**2; a=2*g('qh')
    lam=(-np.sum(root*phi/X*3.5*a*a)-16*pi*G*(np.sum(root*phi*W)+np.sum(M0*phi)+4*np.sum(Ms*ga*phi)))/(2*np.sum(root*phi))
    return steep*om*om,bal,least,lam*L*L+1
if __name__=="__main__":
    ok=True; G,a0,D0=.7,1.3,.0741
    print("A. the whole action: the largest leftover of any of its equations, as a share of what should cancel, at 2000 and at 4000 heights (slopes by differences, so it must fall)")
    for eps,om in ((.003,1e-3),(.1,1e-3),(1.,1e-3),(1.,1e-4),(30.,1e-3)):
        r=[action(G,a0,D0,eps,om,n) for n in (2000,4000)]
        fine=(r[1][0][1]<1e-4 and r[1][0][1]<r[0][0][1]/3) or r[1][0][1]<1e-9; ok&=fine
        print(f"   eps {eps:<6g} depth {om:<7g} {r[0][0][1]:.1e} ({r[0][0][0]}), {r[1][0][1]:.1e} ({r[1][0][0]}); forces on the five kinds {r[1][1]:.0e}   {'zero' if fine else 'NOT ZERO'}",flush=True)
    print("   the same with one thing put wrong (eps 1, depth 0.001, 4000 heights): the leftover of the equation that feels it most, against that of the right world")
    good=action(G,a0,D0,1.,1e-3,4000)[2]
    for name in SPOIL:
        bad=action(G,a0,D0,1.,1e-3,4000,name)[2]; k=max(bad,key=lambda k:bad[k]/(good[k]+1e-15)); fine=bad[k]>20*good[k]; ok&=fine
        print(f"   {name}: {bad[k]:.1e} against {good[k]:.1e} ({k})   {'seen' if fine else 'NOT SEEN'}",flush=True)
    print("B. the matter: least rest mass and calm charge of the resting kind (1 = that of a box without slopes); the largest share of one stream in it")
    for eps in (1e-6,.003,1.,30.,1e4):
        for om in (1e-3,1e-5):
            s=signs(G,a0,D0,eps,om); fine=s['M0']>.7 and s['m0']>.7 and s['Ms']<58 and s['ms']<58 and s['only'] and s['first']<1 and abs(s['charge']-4-eps)<1e-3*(4+eps); ok&=bool(fine)
            print(f"   eps {eps:<6g} depth {om:<7g} rest mass {s['M0']:.3f}, charge {s['m0']:.3f}; streams {s['Ms']:.2f} and {s['ms']:.2f} times depth^2, in the layers only: {bool(s['only'])}; flux over its threshold {s['first']:.3f} eps (1 is the end of the first stretch)   {'as proved' if fine else 'NOT as proved'}")
            if om==1e-3: print(f"      calm charge/rest mass {s['charge']:.3f}; streams {s['run']:.2e} of the rest mass, at {s['speed']:.4f} of the speed of light; largest push {s['push']:.3f} a0 threshold; the clock's rate varies by {s['share']:.4f} of the depth")
    print("C. the price: steepness of the threshold (1 = in proportion); the balance of LCC21_Flat; the share of the steepness that `how` asks for at the least; Lambda from the energy equation against -1/L^2")
    for eps in (.003,.1,1.,4.,30.):
        for om in (1e-3,1e-5):
            st,bal,least,lam=price(G,a0,D0,eps,om); fine=abs(bal)<1e-9 and least<=1 and abs(lam)<1e-6; ok&=bool(fine)
            print(f"   eps {eps:<6g} depth {om:<7g} steepness {st:.1f}/depth^2; balance off by {abs(bal):.0e}; needed {100*least:.1f} per cent; Lambda off by {abs(lam):.0e}   {'holds' if fine else 'FAILS'}")
    print("ALL HOLD" if ok else "SOMETHING FAILS"); sys.exit(0 if ok else 1)
