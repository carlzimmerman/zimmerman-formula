"""checks and sizes for the wider members (e1_aniso.py). Run: python3 e1_aniso2.py check | sizes"""
import sys; from e1_aniso import *
np.seterr(all="ignore")
def energy(g,PN,a0,c):
    s=PN/a0; A=faces(g,s); a=[np.maximum(np.hypot(*f),1e-12) for f in A]; n=[(f[0]/x,f[1]/x) for f,x in zip(A,a)]; b=[bf[0](x) for x in a]; tau=1.; P,i,e,chi=extra_c(g,PN,a0,c,ret=True)
    u=[(x[0]-q*f[0],x[1]-q*f[1]) for x,q,f in zip(faces(g,chi),b,A)]; w=[k[0]*v[0]+k[1]*v[1] for k,v in zip(n,u)]
    er=2*np.pi*g.rf[1:,None]**3*g.dc*g.dx*u[0][0]*(u[0][0]+c*w[0]*n[0][0]); et=2*np.pi*np.sin(g.tf[1:-1])*g.ar[:,None]*g.rc[:,None]**2*g.dtc*u[1][1]*(u[1][1]+c*w[1]*n[1][1]); return a0**2*(er.sum()+et.sum())/(8*np.pi*S.G),P
def vir(g,m,P,M): (fr,_),_=faces(g,P); c=np.zeros((g.nr+1,g.nt)); c[1:]=fr; return (m*(c[1:]+c[:-1])/2*g.rc[:,None]).sum()/m.sum()/np.sqrt(S.G*M*A0)
def Tm(c,sK): s=np.linspace(0,1,4001); return (1+sK/16*s*(1-s)*(1+c)/(1+c*s)/(1-s/2)).min()
if sys.argv[1]=="check":
  for nr,nt in ((200,64),(400,128)):
    y=.1; M=y*A0*Rd**2/S.G; g,m=I.disc("exp",Rd,.2*Rd,M,nr,nt)
    for c in (0.,30.):
        E0,P=energy(g,g.newton(m),A0,c); print(f"grid {nr}x{nt} c {c}: virial of the extra term per unit K {vir(g,m,P,M):+.1e}")
        for nm,rho in (("ring",lambda R,z:np.exp(-(R/Rd-2)**2/.5-(z/Rd/.3)**2)),("blob",lambda R,z:np.exp(-(R/Rd)**2/.5-(z/Rd/.3)**2))):
            d=g.mass(rho); d*=m.sum()/d.sum(); e=2e-3; q=(energy(g,g.newton(m+e*d),A0,c)[0]-energy(g,g.newton(m-e*d),A0,c)[0])/2/e; print(f"   {nm}: dE/dM over sum phi dM = {q/(P*d).sum():.4f}",flush=True)
        m1,_=None,None; g2,mk=I.disc("kuz",Rd,.02*Rd,M,nr,nt) if nr==200 else (None,None)
        if g2: P=extra_c(g2,g2.newton(mk),A0,c)[0]; R=RR*Rd; print("   near-Kuzmin disc, 1000 d ln V per unit K:"," ".join(f"{500*v:+.2f}" for v in g2.gplane(P,R)/g2.gplane(g2.qumond(mk,A0),R)))
else:
  print("columns R/Rd "+" ".join(f"{q:.2f}" for q in RR)+" | lowest response over the law's, <V^2>/sqrt(GMa0)")
  for hz in (.1,.2,.3):
    for y in (.03,1.):
        M=y*A0*Rd**2/S.G; g,m=I.disc("exp",Rd,hz*Rd,M); PN=g.newton(m); R=RR*Rd; gN=g.gplane(PN,R); rd=S.nu_s(gN/A0)*gN; q=g.qumond(m,A0); Q=g.gplane(q,R)/rd
        for c in (8.,30.,100.):
            P,i,e=extra_c(g,PN,A0,c); G=g.gplane(P,R)/rd
            for sK in (-8,-12,-16): print(f"hz {hz} y0 {y:<5g} c {c:4.0f} sK {sK:4d} "+" ".join(f"{x:+.3f}" for x in .5*np.log(np.maximum(Q+sK*G,1e-9)))+f" | {Tm(c,sK):.2f} {vir(g,m,q+sK*P,M):.3f}",flush=True)
