"""checks the contact formula: a ring ripple (wavelength lam at R = 2 Rd) in the y0 = .3 disc; extra potential of term F in the plane against -2 pi G rho1 F_nn (n radial). Full non-linear solve, no linearisation."""
import numpy as np, e2_lib as L, sho23_solver as S
Rd=3.; y0=.3; M=y0*L.A0*Rd**2/S.G; h=.1
for lam in (.6,.3,.15):
    g=S.Grid(1.2,60.,int(np.log(50)/(lam*Rd/6/12)),64); o=L.Op(g); W=lambda R:np.exp(-((R-6)/1.5)**2); m0=g.mass(lambda R,z:M/(4*np.pi*Rd**3*h)*np.exp(-R/Rd-z/h/Rd)); e=.02
    m1=g.mass(lambda R,z:M/(4*np.pi*Rd**3*h)*np.exp(-R/Rd-z/h/Rd)*(1+e*W(R)*np.cos(2*np.pi*(R-6)/lam/Rd)))
    for nm in ("m","D","B"):
        F=L.pure("deep",nm); g.newton(m0); X=[g.lu.solve(o.source(g.newton(q),F,L.A0)).reshape(q.shape) for q in (m1,m0)]; d=(X[0]-X[1])[:,-1]; r1=((m1-m0)/o.vol.clip(1e-30))[:,-1]; G,t=o.comps(g.newton(m0)); fn=L.Fnn(F,[x[:,-1]/L.A0 for x in G],[x[:,-1] for x in t],(1,0,0))*L.A0**2
        p=-2*np.pi*S.G*r1*fn; k=(g.rc>4.5)&(g.rc<7.5); hp=np.cos(2*np.pi*(g.rc-6)/lam/Rd)[k]; A=np.c_[hp,np.ones(k.sum()),g.rc[k]-6,(g.rc[k]-6)**2,(g.rc[k]-6)**3]*np.c_[W(g.rc)[k],np.ones((k.sum(),4))]
        a,b=[np.linalg.lstsq(A,q[k],rcond=None)[0][0] for q in (d,p)]; print(f"lambda {lam:.2f} Rd, 2 pi h/lambda {2*np.pi*h/lam:.1f}, {nm}: potential amplitude solved {a:+.3f}, formula {b:+.3f} (km/s)^2")
