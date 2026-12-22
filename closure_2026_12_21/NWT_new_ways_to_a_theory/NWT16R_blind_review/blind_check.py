"""Blind review of NWT16, own route. Written before opening any result file of that lane.
5.41 and mu_K are inputs from the record; nothing here derives them. The two a0 footings do not enter (printed at the end)."""
import sympy as sp, numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
print("== 1 exact statements")
t=sp.symbols('t'); M,NB,S,g=sp.symbols('M N_B S gamma',positive=True)
a=sp.Function('a')(t); tau=sp.Function('tau')(t); N=sp.Function('N')(t); Ef=sp.Function('E'); rf=sp.Function('rho_pl')
s=S/a**3
Lm=N*a**3*(M*(sp.diff(tau,t)/N-1)**2/2-rf(s))+Ef(s)*NB*sp.diff(tau,t)
Q=sp.symbols('Q')
rho=sp.simplify((-sp.diff(Lm,N)/a**3).subs(sp.diff(tau,t),Q*N))
print("total rho from the lapse:",sp.factor(sp.simplify(rho-rf(s))),"+ rho_pl(s)   (no eps term)")
print("conserved p:",sp.simplify(sp.diff(Lm,sp.diff(tau,t)).subs(sp.diff(tau,t),Q*N)))
# clock energy per comoving volume against -Q d(eps) N_B, and the plasma's own first law with S fixed
A,n=sp.symbols('A n',positive=True)
rc=n+n**2/(2*M); Pc=n**2/(2*M)
dA,de=sp.symbols('dA de'); dn=-de*NB/A**3-3*n*dA/A
print("d(rho_c a^3)+P_c d(a^3)+Q N_B d eps =",sp.simplify(sp.diff(rc,n)*dn*A**3+3*A**2*(rc+Pc)*dA+(1+n/M)*NB*de))
print("plasma entropy S is a constant of the motion for any eps(s): the ramp is paid by the pressure term -s eps'(s) n_B Q, not by heat")
print("== 2 sound speed squared P_Q/(Q P_QQ) =",sp.simplify(M*(Q-1)/(Q*M)),": negative for 0<Q<1")
print("== 3 numbers")
wb,wc=0.02237,0.02237*5.41; wr=2.47e-5*(1+.2271*3.044); T0=2.3487e-4
for mu in (8.887e6,2.512e4):
    WM=2/3*(mu*2997.92458)**2
    zx=(WM/wc)**(1/3); zd=(WM/(.01*wc))**(1/3)
    eta=1/zd*2997.92458/np.sqrt(wr)
    f=lambda T:(wc*(T/T0)**3+wc**2*(T/T0)**6/(2*WM))/(wr*(T/T0)**4)-.067
    Ts=brentq(f,1e2,1e7)
    print(f"mu_K {mu:.3e}: M/rho(h=1) {WM:.3e}; n=M at 1+z {zx:.3e} (T {zx*T0/1e3:.3g} keV); drag must end above 1+z {zd:.3e} (T {zd*T0/1e3:.3g} keV)")
    print(f"   |rho|=M/2 over radiation at that z {WM/2/(wr*zd**4):.2e}; k eta=1 there at k={1/eta:.3g}/Mpc")
    print(f"   full amount in place stays under 0.067 of radiation only below T = {Ts/1e3:.4g} keV (no e+e- factor)")
print("== 4 instability while n<0")
I=quad(lambda u:2/np.sqrt((1+u*u)**3-1)*u,0,np.inf)[0]
print(f"free, after the drag stops at eta_d: growth exponent = {I:.4f} k eta_d")
# with the drag on: M d'' + gamma d' - (M/Q)(k/a)^2 d=0, Q=3HM/gamma  -> d ln d/dN=(k/aH)^2/3
def run(G,y0=1e-2,y1=6.): # radiation era, y=k eta, H=1/(a eta); G=gamma/(M H)
    def r(N,v):
        y=y0*np.exp(N); q=3/G; return [v[1],-(G+1)*v[1]+y*y/q*v[0]] # d/dN, 3H absorbed below
    s=solve_ivp(r,(0,np.log(y1/y0)),[1,0],method='LSODA',rtol=1e-8); return np.log(s.y[0,-1])
for G in (1e3,1e4,1e5): print(f"gamma/(MH)={G:.0e}: ln growth to k eta=6 {run(G):.3f}; (k eta)^2/6 = {36/6:.3f}")
print("== 5 energy per baryon, heat reading (irreversible) and horizon scale at the ramp")
eta10=6.1e-10
for z in (1e5,1e6,2e6,1e7,7.3e7):
    print(f"1+z {z:.1e}: T {z*T0:.3g} eV; 5.07 GeV per baryon / photon energy {5.07e9*eta10/(2.701*z*T0):.2e}; k_H = {z*np.sqrt(wr)/2997.92:.3g}/Mpc")
print("== 6 matter today hotter than the ramp (T in keV): Sun centre 1.35, fusion plasma 10-20, burning white dwarf ~5e2, supernova core ~3e4, heavy ions ~1.5e5")
print("   step in potential energy 5.07 GeV per baryon against binding of a neutron star ~0.1-0.2 GeV per baryon")
print("footings 9.3603e-11 and 1.1312e-10: a0 appears in none of the above; same word on each, not pooled")
