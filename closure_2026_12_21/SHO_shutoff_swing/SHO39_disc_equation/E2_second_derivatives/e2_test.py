"""step 3: sphere (no change), near-Kuzmin disc (no change outside the layer), grid check, exact-variation check"""
import numpy as np, e2_lib as L, sho23_solver as S
RR=np.array([.5,1,1.5,2,3,4,5]); Rd=3.; M=.3*L.A0*Rd**2/S.G
def run(rho,nr,nt,f,R=RR*Rd):
    g=S.Grid(.01*Rd,400*Rd,nr,nt); m=g.mass(rho); o=L.Op(g); PN,P,X=L.solve(g,o,m,L.A0,f); return g,o,m,PN,P,X,g.gplane(X,R)/g.gplane(P,R)/2
kz=lambda b:(lambda R,z,a=Rd:b*b*M/4/np.pi*(a*R*R+(a+3*np.sqrt(z*z+b*b))*(a+np.sqrt(z*z+b*b))**2)/(R*R+(a+np.sqrt(z*z+b*b))**2)**2.5/(z*z+b*b)**1.5)
ex=lambda h:(lambda R,z:M/(4*np.pi*Rd**2*h)*np.exp(-R/Rd-z/h)); pl=lambda R,z:3*M/(4*np.pi*Rd**3)*(1+(R*R+z*z)/Rd**2)**-2.5
p=lambda a:" ".join(f"{q:+.4f}" for q in a)
g,o,m,PN,P,X,_=run(ex(.3),160,48,L.pure("deep","m")); G,t=o.comps(PN); tr=t[0]+t[1]+t[2]; rho=4*np.pi*S.G*m/o.vol.clip(1e-30); i=np.argmin(abs(g.rc-2*Rd)); print("trace of t / 4 pi G rho at 2 Rd, from the plane up:",np.round((tr/rho)[i,::-1][:10],3))
f=L.pure("deep","m"); E=lambda Q:(o.vol*f([x/L.A0 for x in o.comps(Q)[0]],o.comps(Q)[1]).real*L.A0**2/2).sum(); d=PN*np.random.default_rng(1).normal(size=PN.shape)
for q in (1e-8,1e-9,1e-10): print("variation check, step",q,": dE numeric / (-source.d) =",(E(PN+q*d)-E(PN-q*d))/2/q/-(o.source(PN,f,L.A0)*d.ravel()).sum())
print("d ln V in the plane per unit strength at R/Rd",RR)
for n in ("m","D","B","m sat.003","D k"):
    f=L.pure("deep",n)
    for nm,rh in (("sphere",pl),("Kuzmin b=.1",kz(.3)),("Kuzmin b=.05",kz(.15)),("Kuzmin b=.025",kz(.075)),("exp h=.1",ex(.3)),("exp h=.05",ex(.15)),("exp h=.025",ex(.075))):
        print(f"{n:10s}{nm:14s} 160x48 {p(run(rh,160,48,f)[-1])} | 320x96 {p(run(rh,320,96,f)[-1])}",flush=True)
