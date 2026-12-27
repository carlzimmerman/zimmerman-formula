# Full linear response of metric+khronon in unitary gauge T=t (c=1), xi=1, lambda=1+d.
# exact in d, eta and frequency w. Two bodies a,b exchanging; mu general.
import sympy as sp
t,x,e=sp.symbols('t x epsilon',real=True); d,et,G,k=sp.symbols('delta eta G k',positive=True)
al,B,ze=[sp.Function(n)(t,x) for n in ('alpha','B','zeta')]
lam=1+d
# --- quadratic action from ADM, plane symmetric (fields depend on t,x)
N=1+e*al; A=1+2*e*ze      # h_ij=A delta_ij, N_x=e B_x
Nx=e*sp.diff(B,x); Gam=sp.diff(A,x)/(2*A)       # Gamma^x_xx=Gam, Gamma^x_yy=-Gam, Gamma^y_xy=Gam
Kxx=(sp.diff(A,t)-2*(sp.diff(Nx,x)-Gam*Nx))/(2*N); Kyy=(sp.diff(A,t)-2*(Gam*Nx))/(2*N)
KK=(Kxx**2+2*Kyy**2)/A**2; TrK=(Kxx+2*Kyy)/A
om=sp.log(A)/2; R3=-(4*sp.diff(om,x,2)+2*sp.diff(om,x)**2)/A
aa=sp.diff(sp.log(N),x)**2/A
L=N*A**sp.Rational(3,2)*(KK-lam*TrK**2+R3+et*aa)
L2=sp.expand(sp.simplify(sp.diff(L,e,2).subs(e,0)/2).doit())
paper=lambda: None
w=sp.symbols('omega',real=True)
# Hermitian form in Fourier: EL equations linear -> matrix
from sympy.calculus.euler import euler_equations
fs=[al,B,ze]; E=[q.lhs for q in euler_equations(L2,fs,[t,x])]
amp=sp.symbols('A0:3'); wave=sp.exp(sp.I*(k*x-w*t))
M=sp.zeros(3,3)
for i,eq in enumerate(E):
    ex=sp.expand(sp.simplify(eq.subs(dict(zip(fs,[amp[j]*wave for j in range(3)]))).doit()/wave))
    for j in range(3): M[i,j]=sp.simplify(sp.diff(ex,amp[j]))/(16*sp.pi*G)
print('16 pi G * EL matrix (alpha,B,zeta):',sp.simplify(16*sp.pi*G*M))
det=sp.factor(sp.det(M*16*sp.pi*G)); print('det:',det,' -> c_s^2 =',sp.simplify(sp.solve(det,w**2)[0]/k**2) if det.has(w) else None)
# matter: L_m=-m[(1-mu)N + mu sqrt(N^2-h(v+N)(v+N))] ; linear sources (Fourier e^{i(kx-wt)}):
#  alpha: -rho(1+ mu v^2/2) ; zeta: +mu rho v^2 ; B: mu rho v.dB -> -mu div(rho v) = -i k mu rho v_k
mu,ra,rb,va,vb,Sa,Sb=sp.symbols('mu rho_a rho_b v_a v_b S_a S_b',real=True)  # va=k-component, S=v^2
J=lambda r,v,S: sp.Matrix([-r*(1+mu*S/2),-sp.I*k*mu*r*v,mu*r*S])
# source b oscillates with w=k v_b ; pair energy L_ab = -(1/2)*2 * Ja^dagger M^-1 Jb  (EL: M f + J =0, L on shell = J f/2 per body pair -> Ja^* f_b)
f_b=-(M.inv()*J(rb,vb,Sb)).subs(w,k*vb)
Lab=sp.expand(sp.simplify((J(ra,va,Sa).H*f_b)[0]))
Lab=sp.expand(sp.simplify(sp.series(sp.together(Lab),vb,0,3).removeO()))
# keep to second order in velocities; S ~ v^2
la=sp.symbols('l'); tr=sp.simplify(Lab.subs({va:la*va,vb:la*vb,Sa:la**2*Sa,Sb:la**2*Sb},simultaneous=True))
tr=sp.series(tr,la,0,3).removeO().subs(la,1); tr=sp.expand(tr).subs(vb**2,va*vb)       # D_b^2 ~ D_a D_b up to total derivatives
base=4*sp.pi*G*ra*rb/k**2
c0=sp.simplify(tr.subs({va:0,vb:0,Sa:0,Sb:0})/base); print('static: G_N/G =',c0)
cS=sp.simplify(sp.diff(tr,Sa)/base); cL=sp.simplify(sp.diff(tr,va,vb)/base)
print('coef v_a^2 :',cS,'; coef of k_a k_b (scalar) :',sp.factor(cL))
# vector sector: (1/16piG) k^2 N_T^2/2 + mu rho v_T.N_T + matter quadratic ignored -> pair
vecc=-16*sp.pi*G*mu**2*ra*rb/k**2/base   # * (va.vb - vak vbk)
print('vector coef v_a.v_b:',vecc)
# total: 4piG/k^2[c0 + cS(va2+vb2) + vecc va.vb + (cL-vecc) vak vbk];  4piG vakvbk/k^2(unit) <-> (G/2r)[va.vb-(n va)(n vb)]
Q=sp.simplify(cL-vecc)
# Lorentz-invariant (GR) form with G_N: G_N[1 + 3/2(va2+vb2) -4 va.vb + 1/2(va.vb-nn)] ; PPN: -a1/4*2/... per pair L=-(a1/2)va.vb+(a2/2)[..]
m1={mu:1}
a1=sp.simplify(-2*(vecc.subs(m1)+4*c0+ -2*(cS.subs(m1)-sp.Rational(3,2)*c0)*-1)/c0) if False else None
A_iso=cS.subs(m1)-sp.Rational(3,2)*c0          # must vanish (else reorganise)
print('mu=1: v_a^2 leftover',sp.simplify(A_iso))
a1=sp.simplify(-2*(vecc.subs(m1)+4*c0)/c0); a2=sp.simplify(2*(Q.subs(m1)/2-c0/2)/c0)
print('mu=1: alpha1 =',sp.series(sp.factor(a1),et,0,3)); print('mu=1: alpha2 =',sp.factor(a2)); 
z=sp.symbols('z'); print('  small d,eta ~ z :',sp.simplify(sp.series(a2.subs({d:z*d,et:z*et},simultaneous=True),z,0,2).removeO()))
print('mu general: coefficient of (1/2)[v.v-(n.v)(n.v)]/r :',sp.factor(sp.simplify(Q)))
lead=sp.simplify(sp.limit(sp.simplify(Q.subs(et,sp.symbols("p")*d)*d),d,0)); print('  d*Q as d->0 (eta=p d):',sp.factor(lead),' expected 2(1-mu)^2')
# exact frequency dependence of the B-B exchange with (1-mu) coupling: denominators
MB=sp.factor(sp.simplify(M.inv()[1,1])); print('M^-1[B,B]=',MB)
