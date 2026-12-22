"""BRC1 rows R5a, R5b, R5d, R5e: a galaxy off centre in its own halo; cold matter near one, two and many galaxies. python3 -B brc1_halo.py -> brc1_halo.out
Off centre, exact for a galaxy whose blurred peak keeps its place in it and any halo in shells:
   pull back = Int dr (G/r^2)(-dC/d offset)[Mb - D open],  Newton's = the same with Mb alone;  open = ordinary mass of the ball for which H > GC/r^2."""
import sys
from brc1_fast import *
sys.path.insert(0,os.path.join(HERE,"..","..","BLW_window_law","BLW6_with_cold")); import blw6_lib as L6
o=Out("brc1_halo"); P=o.P; MEAN=(RB,RA-RB); T1=tab1()
def disc(M): a=2.*(M/1e10)**.3; R=np.geomspace(.01*a,12*a,300); e=np.geomspace(R[0]*.99,R[-1]*1.01,301); f=lambda x:1-(1+x/a)*np.exp(-x/a); m=M*np.diff(f(e)); return a,R,m*M/m.sum(),.15*a
def centre(M,r):
    """Mb(r), D(r) of an exponential disc from its middle"""
    a,R,m,h=disc(M); s=r*r/3; e=np.exp(-R[None]**2/2/s[:,None]); S=np.maximum((m*e).sum(1),1e-300); A=1-(m*e*R*R).sum(1)/S/2/s; Z=s/(s+h*h); rho=S*Z**.5*(2*np.pi*s)**-1.5; f=rho/(rho+XB*RB); return np.interp(np.log(r),np.log(R),np.cumsum(m)-m/2,left=0,right=M),(np.maximum(A,0)**2*Z)**Q*f**(3*Q),a
def Coff(r,off,rs,cm):
    if off<=0: return np.interp(np.log(r),np.log(rs),np.cumsum(cm)-cm/2,left=0,right=cm.sum())
    w=np.clip((r[:,None]**2-(rs[None]-off)**2)/(4*rs[None]*off),0,1); w=np.where(r[:,None]>=rs[None]+off,1.,w); w=np.where((rs[None]+off>r[:,None])&(np.abs(rs[None]-off)>=r[:,None]),0.,w); return (w*cm).sum(1)
def opened(Mb,C,r,a0): u=a0*r*r/Gk; return u*T1.open_(Mb/u,C/u)[1]
P("== R5a, R5b. Galaxy off centre in its own counted halo; rigid; pull back over Newton's (offsets in units of R200)")
offs=(.003,.01,.03,.1,.3); low=9.; r=np.exp(np.arange(np.log(.03),np.log(3000.),.02)); dl=.02; cold_ok=True
for f in FOOT:
    a0=AK[f]
    for lg in (8.,9.,10.,10.78,11.):
        M=10**lg; M2=float(L6.m200(M)); c_,R2=L6.par(M2,0.); e=np.geomspace(1e-4*R2,R2,801); cm=np.diff(L6.coldin(M2,e,0.)); rs=np.sqrt(e[1:]*e[:-1]); Mb,D,a=centre(M,r); row=[]; ab=[]
        for q in offs:
            d=q*R2; Cp,Cm=Coff(r,d*1.02,rs,cm),Coff(r,d*.98,rs,cm); dC=-(Cp-Cm)/(.04*d); C=Coff(r,d,rs,cm)-4*np.pi/3*r**3*(RA-RB); op=opened(Mb,C,r,a0); w=Gk/r**2*dC*r*dl; F=(w*(Mb-D*op)).sum(); N=(w*Mb).sum(); row.append(F/N); ab.append(N/M)
        C0=Coff(r,0,rs,cm); op=opened(Mb,C0,r,a0); net=(C0+Mb-D*op)/C0; j=(r>.3)&(r<R2); cold_ok&=bool((D*op<=Mb*(1+1e-12)).all()); low=min(low,min(row))
        P(f"   {f}, {M:.0e} Msun (halo {M2:.1e}, R200 {R2:.0f} kpc): "+", ".join(f"{q:g}: {z:.3f}" for q,z in zip(offs,row))+f" ; law open for {100*np.interp(np.log(2*a),np.log(r),op/np.maximum(Mb,1)):.0f} per cent of the ordinary matter inside 2 scale lengths; pull on cold matter there over its own halo's {np.interp(np.log(2*a),np.log(r),net):.2f} (Newton {np.interp(np.log(2*a),np.log(r),(C0+Mb)/C0):.2f})")
o.row("R5a",low>0,"pulled back at every offset. Exact: a halo that thins outward loses mass from the ball when the ball moves off (dC/d offset <= 0), and Mb - D open >= 0")
o.row("R5b",low>=.2,f"weakest {low:.3f} of Newton's (line 0.2)")
P("   second route, lumps: galaxy 5e10 (3 kpc), halo in three lumps 1e12, offset 10 kpc, canonical")
m=np.array([5e10,1e11,3e11,6e11]); v=np.array([9.,225.,2025.,12100.]); k=np.array([0,1,1,1]); a0=AK["canonical"]; T=Fast(1,Gk,a0,rmax=1000.); Tf=Fast(2,Gk,a0,mean=MEAN,rmax=4000.); x=np.zeros((4,3)); x[0,0]=10.; F1=T.value(m,x,v,k)[1][0,0]; F2=Tf.value(m,x,v,k)[1][0,0]; FN=newtonU(m,x,v,Gk)[1][0,0]
Mb=m[0]*ballf(r,0*r,9.+0*r)[0]; D=(r*r/3/(r*r/3+9.))**1.5; C=sum(q*ballf(r,10+0*r,w+0*r)[0] for q,w in zip(m[1:],v[1:])); dC=-sum(q*ballf(r,10+0*r,w+0*r)[1] for q,w in zip(m[1:],v[1:])); op=opened(Mb,C,r,a0); w=Gk/r**2*dC*r*dl; one=(w*(Mb-D*op)).sum()/(w*Mb).sum(); two=(F1+FN)/FN
o.ck("off_centre_two_ways",abs(one/two-1)<5e-3,f"pull back over Newton's: one-dimensional sum {one:.5f}, lumps {two:.5f}; T2 adds {F2/FN:+.4f} of Newton's")
P("\n== R5d. Cold matter near one galaxy")
o.row("R5d",cold_ok,"D times the open mass is never above Mb, so the push never beats the galaxy's own Newtonian pull: net pull >= G C/r^2 everywhere")
P("\n== R5e. Cold specks near two and more galaxies: push of T1 along the galaxies' own Newtonian pull, over that pull (above 1 = driven outward by the galaxies' ordinary matter)")
def field(mg,xg,vg,kg,pts,a0,G=Gk,w=1.):
    n=len(mg); m=np.concatenate([mg,np.full(len(pts),1.)]); x=np.concatenate([xg,pts]); v=np.concatenate([vg,np.full(len(pts),w*w)]); k=np.concatenate([kg,np.ones(len(pts))]); F=Fast(1,G,a0,mean=(RB,0.),rmax=800.).value(m,x,v,k)[1][n:]
    d=pts[:,None]-xg[None]; q=np.sqrt((d*d).sum(-1)); s=np.sqrt(2*(w*w+vg[None])); u=q/s; g=-G*mg*(erf(u)/q**2-2/np.sqrt(np.pi)*np.exp(-u*u)/s/q); N=(g[...,None]*d/q[...,None]); No=N[:,kg==0].sum(1); Nc=N[:,kg==1].sum(1); n2=(No*No).sum(1); return -(F*No).sum(1)/n2,((F+No+Nc)*(No+Nc)).sum(1)/((No+Nc)**2).sum(1)
rng=np.random.default_rng(5); worst=0; tw={0:9.,1:9.}; wh=0
for f in FOOT:
    a0=AK[f]
    for nm,M2_ in (("equal",5e10),("10 to 1",5e9)):
        for halo in (0,1):
            d=40.; mg=[5e10,M2_]; xg=[[-d/2,0,0],[d/2,0,0]]; vg=[9.,9. if M2_>1e10 else 2.25]; kg=[0,0]
            if halo:
                for i,(H,R) in enumerate(((1e12,1.),(1e12 if M2_>1e10 else 2e11,1. if M2_>1e10 else .55))):
                    for q,s in ((.1,15.),(.3,45.),(.6,110.)): mg.append(q*H); xg.append(xg[i]); vg.append((s*R)**2); kg.append(1)
            y=np.linspace(4,60,29); z=np.linspace(-60,60,25); A=np.stack([0*y,y,0*y],1); g2=np.array([[a,b,0.] for a in z for b in (2.,8.,16.,24.,32.,40.)]); r1,t1=field(np.array(mg),np.array(xg),np.array(vg),np.array(kg),A,a0); r2,t2=field(np.array(mg),np.array(xg),np.array(vg),np.array(kg),g2,a0); j=r1.argmax(); i=r2.argmax(); worst=max(worst,r1.max(),r2.max()); wh=max(wh,halo*max(r1.max(),r2.max())); tw[halo]=min(tw[halo],t1.min(),t2.min())
            P(f"   {f}, {nm}, 40 kpc apart, {'with halos' if halo else 'bare'}: midplane largest {r1.max():.2f} at {y[j]:.0f} kpc from the middle ({y[j]/d:.2f} d), above 1 from {y[r1>1].min() if (r1>1).any() else 0:.0f} to {y[r1>1].max() if (r1>1).any() else 0:.0f} kpc; in the plane {r2.max():.2f}, above 1 at {100*(r2>1).mean():.0f} per cent of places; whole pull, halos in, least {min(t1.min(),t2.min()):+.2f} of Newton's")
    for N,Rg,halo in ((10,150.,0),(30,300.,0),(10,150.,1)):
        xg=rng.normal(size=(N,3)); xg*=(Rg*rng.uniform(size=N)**(1/3)/np.sqrt((xg**2).sum(1)))[:,None]; mg=10**rng.uniform(9.5,11,N); vg=np.full(N,9.); kg=np.zeros(N)
        if halo: xg=np.concatenate([xg]*3); vg=np.concatenate([vg,np.full(N,20.**2),np.full(N,70.**2)]); kg=np.repeat([0,1,1],N); mg=np.concatenate([mg,4*mg,16*mg])
        pts=rng.normal(size=(150,3)); pts*=(1.3*Rg*rng.uniform(size=150)**(1/3)/np.sqrt((pts**2).sum(1)))[:,None]; r1,t1=field(mg,xg,vg,kg,pts,a0,w=3.); worst=max(worst,r1.max()); tw[halo]=min(tw[halo],t1.min()); P(f"   {f}, {N} {'galaxies with halos' if halo else 'bare galaxies'} in {Rg:.0f} kpc, 150 places: push over pull median {np.median(r1):.2f}, largest {r1.max():.2f}, above 1 at {100*(r1>1).mean():.0f} per cent; whole pull least {t1.min():+.2f} of Newton's")
o.row("R5e",worst<=1,f"largest push over the ordinary matter's own pull {worst:.2f}: two balls count the same mass (pairs with halos {wh:.2f}). Whole pull with everything in, least: bare {tw[0]:+.2f}, with halos {tw[1]:+.2f} of Newton's")
o.end()
