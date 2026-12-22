"""BRC1 rows R3, R4a, R4b, R4c: two bodies, peaks that merge or are born. python3 -B brc1_pairs.py -> brc1_pairs.out"""
import sys
from brc1_fast import *
from mpmath import mp,mpf,quad,findroot
o=Out("brc1_pairs"); P=o.P; MEAN=(RB,RA-RB)
P("== R3. Pull between two bodies at low pulls over (2/3) sqrt(G a0) [(M+m)^1.5 - M^1.5 - m^1.5]/d (T2: sigma a0). G = a0 = 1, M = 1e-7, width 0.01")
w3=0.
for w in (1,2):
    for q in (1.,.1,.01):
        M=1e-7; sg=.01; T=Fast(w,1.,1.,L=1e-3,rmax=1e4,step=.1); mm=np.array([M,q*M]); v=np.array([sg,sg])**2; r=[]
        U=lambda d:T.value(mm,np.array([[0,0,0],[d,0,0.]]),v,np.zeros(2),False,breaks=d*(1+np.array([-4,-2,-1,0,1,2,4])*sg/d))[0]
        for d in (.3,1.,3.): e=2/3*np.sqrt(1 if w==1 else SIG)*((M+q*M)**1.5-M**1.5-(q*M)**1.5)/d; r.append((U(d/1.03)-U(d*1.03))/(2*np.log(1.03)*d)/e)
        w3=max(w3,np.abs(np.array(r)-1).max()); P(f"   T{w}, m/M {q:5.2f}, at d = 0.3, 1, 3: "+", ".join(f"{a:.4f}" for a in r))
o.row("R3",w3<.02,f"within {100*w3:.1f} per cent of the formula (line 2). The scaling argument makes it exact for points, at every distance, the merger of the peaks at 0.87 d included")

P("\n== R4a. Two galaxies from 300 kpc to 0.5 kpc: A 5e10 + 5e10 (3 kpc wide), B 5e10 + 5e9 (3 and 1.5 kpc); bare, or each with a cold halo 20 times (A) and 20, 40 times (B) as heavy in three lumps")
def pair(kind,halo):
    m=[5e10,5e10 if kind=="A" else 5e9]; v=[9.,9. if kind=="A" else 2.25]; k=[0,0]; own=[0,1]
    if halo:
        for i,(M,R) in enumerate(((1e12,1.),(1e12,1.)) if kind=="A" else ((1e12,1.),(2e11,.55))):
            for f,s in ((.1,15.),(.3,45.),(.6,110.)): m.append(f*M); v.append((s*R)**2); k.append(1); own.append(i)
    return np.array(m),np.array(v),np.array(k),np.array(own)
def forces(ts,m,v,k,own,d,h=2e-3):
    """added and Newton's pull of body 2 toward body 1 by the slope of the energy (balanced, so an equal pair gives no trouble)"""
    r=[]
    for D in (d*(1-h),d*(1+h)): x=np.zeros((len(m),3)); x[own==1,0]=D; r.append([t.value(m,x,v,k,False)[0] for t in ts]+[-newtonU(m,x,v,Gk)[0]])
    r=np.array(r); return (r[0]-r[1])/(2*h*d),r.mean(0)
okA=True
for f in FOOT:
    a0=AK[f]
    for kind in "AB":
        for halo in (0,1):
            m,v,k,own=pair(kind,halo); ts=(Fast(1,Gk,a0,mean=MEAN,rmax=1000.),Fast(2,Gk,a0,mean=MEAN,rmax=4000.)); ds=np.geomspace(300,.5,26); R=np.array([forces(ts,m,v,k,own,d)[0] for d in ds]); mo=m[own==1].sum(); lone=2/3*np.sqrt(Gk*a0)*((m[0]+m[1])**1.5-m[0]**1.5-m[1]**1.5)/ds
            sh=[2,5,8,11,14,16,18,20,22,25]; P(f"   {f}, {kind}, {'with halos' if halo else 'bare'}: d = "+", ".join(f"{ds[i]:.3g}" for i in sh)+" kpc"); P("      T1 over Newton "+", ".join(f"{R[i,0]/R[i,2]:+.3f}" for i in sh)+" ; T2 over Newton "+", ".join(f"{R[i,1]/R[i,2]:+.3f}" for i in sh))
            tot=R.sum(1); okA&=bool(np.isfinite(R).all()); P(f"      whole pull always inward: {bool((tot>0).all())} ; largest T1 over the point formula {(R[:,0]/lone).max():.2f}, largest push outward by T1 {min(0,(R[:,0]/R[:,2]).min()):+.3f} of Newton")
a0=AK["canonical"]
for kind in "AB":
    m,v,k,own=pair(kind,0); T=Fast(1,Gk,a0,rmax=1000.,step=.08); n=lambda d:(lambda i:int((i[:,0]<=L0*1.001).sum()))(T.value(m,np.array([[0,0,0],[d,0,0.]]),v,k,False)[2]); lo,hi=1.,12.
    while hi-lo>1e-9: md=(lo+hi)/2; lo,hi=(lo,md) if n(md)>1 else (md,hi)
    g=lambda d:(T.value(m,np.array([[0,0,0],[d-1e-6*d,0,0.]]),v,k,False)[0]-T.value(m,np.array([[0,0,0],[d+1e-6*d,0,0.]]),v,k,False)[0])/2e-6/d
    e=10.**np.arange(-1,-5.1,-1); F0=(g(hi*(1+3e-6))+g(hi*(1-3e-6)))/2; up=[(g(hi*(1+z))/F0-1) for z in e]; dn=[(g(hi*(1-z))/F0-1) for z in e]; s1=np.polyfit(np.log(e[1:]),np.log(np.abs(up[1:])+1e-12),1)[0]; okA&=abs(up[-1])<.05 and abs(dn[-1])<.05
    P(f"   {kind} bare: the second centre is gone at every blur below d = {hi:.5f} kpc. Added pull at distances 1e-1 .. 1e-5 (relative) outside that place, over the pull there, minus 1: "+", ".join(f"{z:+.1e}" for z in up)+" ; inside: "+", ".join(f"{z:+.1e}" for z in dn)+f" ; closes as about the {s1:.2f} power")
o.row("R4a",okA,"the pull between the bodies is finite at every distance and runs on without a jump, so its push over a short stretch goes to zero with the stretch: no kick")

P("\n== R4b (i). The exactly balanced pair. h = imbalance of the masses; A(q) = the |h| term of the root's scaling form for power q of the determinant")
mp.dps=20
def A(q,L=mpf(10)**4):
    mu=lambda x:x*x-1/x; D=lambda x:(2*x*x+1/x)**q; J=lambda x:2*x+1/x**2; xa=findroot(lambda x:mu(x)-L,L**.5); xb=findroot(lambda x:mu(x)+L,1/L); main=quad(lambda x:D(x)*J(x),[xb,1/L**.5,mpf(.3),1,3,10,xa]); xf=-(mpf(1)/2)**(mpf(1)/3); xm=findroot(lambda x:mu(x)-L,-L**.5); return float((main+quad(lambda y:-D(y)*J(y),[xm,-10,-3,-1,xf])-(2*mpf(2)**q+1)*L**(1+q)/(1+q)).real)
AQ={q:A(mpf(q)) for q in (.25,.5,.75,1.)}; P("   A(1/4), A(1/2), A(3/4), A(1) = "+", ".join(f"{a:.6f}" for a in AQ.values())+"  -> T has a term A |h|^((2/3)(1+q)): a step of the pull at q = 1/2 if A were not zero. It is zero there")
d=30.; xe=np.array([[-d/2,0,0],[d/2,0,0.]]); ve=np.array([9.,9.])
for q in (.25,.5,1.):
    T=Fast(1,Gk,a0,rmax=1000.,step=.08,q=q); f=lambda h,b=():T.value(np.array([5e10*(1+h),5e10*(1-h)]),xe,ve,np.zeros(2),False,breaks=b); z=f(0.); rs=z[2][0,1]; br=np.concatenate([rs*(1+s*10**np.arange(-7,-.9,.5)) for s in (1,-1)]); hs=np.array([.03,.01,3e-3,1e-3,3e-4]); t=np.array([f(h,br)[0]-z[0] for h in hs])/z[0]; p=np.polyfit(np.log(hs),np.log(np.abs(t)),1)[0]; P(f"   power {q}: (T(h) - T(0))/T at h = 0.03 .. 3e-4: "+", ".join(f"{a:+.2e}" for a in t)+f" -> goes as h^{p:.2f}, pull on a third body as h^{p-1:+.2f}")
    if q==.5: pi=p
P("\n== R4b (ii). A peak that lives only between two blur sizes: galaxy 5e10, faint wide companion 3e9 (8 kpc wide), thin bridge of matter between them; the companion moves out")
def tail(D,lam=1e9,l=15.):
    t=np.arange(3.,66.,2.4); mb=1.6*lam*np.exp(-t/l); m=np.concatenate([[5e10,3e9],mb]); x=np.zeros((len(m),3)); x[1,0]=D; x[2:,0]=t; return m,x,np.concatenate([[9.,64.],np.full(len(t),4.)]),np.zeros(len(m))
T=Fast(1,Gk,a0,mean=MEAN,rmax=300.,step=.12)
def born(D,TT=T,force=False):
    m,x,v,k=tail(D); r=TT.value(m,x,v,k,force); i=[z for z in r[2] if z[2]==1 and z[3]==1]; return r,(i[0] if i else None)
Ds=np.arange(34.,58.,2.); st=[born(D)[1] for D in Ds]
for D,z in zip(Ds,st): P(f"   companion at {D:.0f} kpc: "+("no peak of its own at any blur" if z is None else f"a peak of its own for balls from {z[0]:.2f} to {z[1]:.2f} kpc, largest D {z[4]:.2f}"))
i=next(j for j in range(1,len(Ds)) if st[j] is not None and st[j-1] is None); lo,hi=Ds[i-1],Ds[i]; rc=None
for step in range(60):
    md=(lo+hi)/2; TT=T if rc is None else Fast(1,Gk,a0,mean=MEAN,rmax=300.,step=.12)
    m,x,v,k=tail(md); r=T.value(m,x,v,k,False,breaks=() if rc is None else rc*(1+np.linspace(-.02,.02,9))); z=[q for q in r[2] if q[2]==1 and q[3]==1]
    if z: hi=md; rc=(z[0][0]+z[0][1])/2
    else: lo=md
    if hi-lo<1e-10*hi: break
P(f"   it is born at {hi:.8f} kpc, in balls of {rc:.3f} kpc")
def tb(D): m,x,v,k=tail(D); z=[q for q in T.value(m,x,v,k,False,breaks=rc*(1+np.linspace(-.02,.02,9)))[2] if q[2]==1 and q[3]==1]; return (z[0][5],z[0][1]-z[0][0]) if z else (0.,0.)
es=10.**np.arange(-2,-7.1,-1); tv=[tb(hi+e) for e in es]; t=np.array([a for a,_ in tv]); wd=np.array([b for _,b in tv]); g=t>0; pT=np.polyfit(np.log(es[g][1:]),np.log(t[g][1:]),1)[0]; pw=np.polyfit(np.log(es[g][1:]),np.log(wd[g][1:]),1)[0]
Fn=Gk*5e10*3e9/hi**2; P("   distance past that place, kpc | width of the stretch | its energy | its pull over Newton's between the two: "+" ; ".join(f"{e:.0e} | {b:.2e} | {a:.2e} | {.75*a/e/Fn:.2e}" for e,a,b in zip(es,t,wd)))
P(f"   energy goes as distance^{pT:.3f} (hand 3/4), so the force as distance^{pT-1:.3f}: infinite for an instant; its impulse over a stretch e goes as e^{pT:.2f}, to zero")
o.row("R4b",pT-1>-1 and pi-1>-1,f"both can be integrated: no kick. Balanced pair: force goes as h^{pi-1:+.2f}, to zero, so the step expected by hand is not there; peak being born: distance^{pT-1:.2f}")
o.row("R4c",not(pT-1<0),"a peak that is just being born gives an infinite force for an instant (without a kick)")
o.end()
