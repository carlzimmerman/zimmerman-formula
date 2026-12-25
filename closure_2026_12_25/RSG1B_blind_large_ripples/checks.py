# (a) the equations from the reduced action by computer algebra; (b) sizes of what is left out, SI numbers
import sympy as sp, math
t,z,c,F=sp.symbols('t z c F'); T=sp.Function('T')(t,z); y=sp.Function('y')(t,z); Q=sp.Function('Q')
N=T.diff(t); th=T.diff(z,2)
# L = N [ Q(y_z) - c theta^2/2 ],  N = T_t, theta = T_zz (T = lab time of slice t at z), P = Q'
Qy=Q(y.diff(z))
e=Qy-c*th**2/2
EL_T=-e.diff(t)-(c*N*th).diff(z,2)              # -d_t(dL/dT_t) + d_zz(dL/dT_zz), dL/dT_zz = -c N theta
claim=-Qy.diff(t)-c*(N*th.diff(z,2)+2*N.diff(z)*th.diff(z))
print("clock equation = -(Q_t + (c/N) d_z(N^2 theta_z)) :", sp.simplify(sp.expand((EL_T-claim).doit()))==0)
# the same from Einstein's equations: zeta_t = -lam N theta/2 (momentum), -zeta_zz/(4 pi G) - lam theta^2/(16 pi G) + Q = const (lapse)
lam,G0=sp.symbols('lam G'); cc=lam/(8*sp.pi*G0)
zt=-lam*N*th/2
ham_t=-zt.diff(z,2)/(4*sp.pi*G0)-(lam*th**2/(16*sp.pi*G0)).diff(t)+Qy.diff(t)
print("same from the lapse and momentum equations of the metric :", sp.simplify(sp.expand((ham_t+claim.subs(c,cc)).doit()))==0)
G=6.674e-11;cl=2.99792458e8;kpc=3.0856776e19;lam=1e-3;D0=.08/1.08;eps=.003;x=.3
D=x/(1+x)+eps*x;K=1/(1+x)**2+eps;Msun=1.989e30
for nm,a0 in (("canonical",9.3603e-11),("alt",1.1312e-10)):
  a=a0/cl**2; r=math.sqrt(G*5.41e11*Msun/(D*a0))
  print(f"\n{nm}: radius where 5.41e11 Msun of calm charge gives x=0.3: {r/kpc:.0f} kpc")
  for L in (0.1,1,10):
    k=2*math.pi/(L*kpc); g=math.sqrt(lam*k**4*K/(2*D*D*a*a)) # 1/m
    rho=3*D*a0/(4*math.pi*G*r) # kg/m3 (even ball)
    kT2=(k/g)**2; en=a0*a0/(4*math.pi*G)*D*x  # J/m3, push energy
    print(f" wavelength {L:5} kpc: e-fold {1/g/cl/86400:.3g} d; flux not constant 3/(k r) {3/(k*r):.1e}; (kT)^2 (K_ij^2, tilt, drift, shape of slices) {kT2:.1e};"
          f" metric's answer lam(kT)^2 {lam*kT2:.1e}; weight and stress of push (a0/kc^2)^2 {(a/k)**2:.1e}; rest mass moved: rho c^2 (kT)^2/(push energy) {rho*cl**2*kT2/en:.1e}")
