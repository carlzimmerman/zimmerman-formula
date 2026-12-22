"""a_frw.py : reviewer A, blind. Scalar perturbations on the expanding universe, slices of uniform p, own algebra.
Units 16 pi G = c = 1, k physical. Fields without time derivative: alpha (lapse), Psi, eta, phi. Sources: D_b, D_c,
D_r (number per comoving volume). S = law slope (W''/2) times filter^2, V = T_ee/2 = xi K0^2 (K/K0)^n."""
import sympy as sp, numpy as np
k,S,V,rb,rc,rr = sp.symbols('k S V rho_b rho_c rho_r', positive=True)
al,Ps,et,ph,Db,Dc,Dr = sp.symbols('alpha Psi eta phi D_b D_c D_r', real=True)
x = sp.symbols('x')
rho = rb+rc+rr; Pp = rr/3
grad = -4*k**2*al*Ps + 2*k**2*Ps**2 + 4*k**2*al*et - 2*k**2*et**2 - 4*k**2*et*ph + 2*S*k**2*ph**2
N = 1+x*al; J = sp.exp(-3*x*Ps)                         # sqrt h / a^3
loc = -N*J*(-rho + V*(x*et)**2) - (rho+Pp)*J            # T + 2 Lambda = -rho;  -(2/3) q' sqrt h with q' = (3/2)(rho+P)
loc += -N*rb*(1+x*Db) - N*sp.exp(-x*et)*rc*(1+x*Dc) - N*rr*(1+x*Dr)**sp.Rational(4,3)*sp.exp(x*Ps)
t1 = sp.expand(sp.diff(loc,x).subs(x,0)); t2 = sp.expand(sp.diff(loc,x,2).subs(x,0)/2)
print("linear terms left:", sp.collect(t1,(al,Ps,et)))
q2 = t2 + grad
fl = (al,Ps,et,ph); eqs = [sp.diff(q2, f) for f in fl]
M = sp.Matrix(4,4,lambda i,j: sp.diff(eqs[i],fl[j])); src = -sp.Matrix([e.subs({f:0 for f in fl}) for e in eqs])
det = sp.expand(M.det())
e = 3*(rho+Pp)/(4*k**2); c = rc/(4*k**2); r = rr/k**2; v = V/(2*k**2)
R = 1/S + v + (1+c) - (1+c)**2*(1-r)/(1+e)**2
print("det / [S k^8 (1+e)^2 R] =", sp.simplify(det/(S*k**8*(1+e)**2*R)))
sol = M.LUsolve(src)
print("eta R (dust only, k large) ->", sp.limit(sp.simplify(sol[2]*R*k**2).subs(rr,0), k, sp.oo), "/k^2")
f = sp.lambdify((k,S,V,rb,rc,rr), R, 'numpy')
Om=0.315; Or=9.2e-5; fb=1/6.41; kau=4.848e-3; H0pc=1/4283e6
kr = np.geomspace(1e-3,1,40)
for foot,xi,n in (("canonical",1.29e4,8),("alt",1.17e4,8),("canonical n 10",1.05e4,10),("alt n 10",9.5e3,10)):
  best=(9e99,)
  for z in np.concatenate([np.linspace(0,10,21), np.geomspace(11,1100,30)]):
    E=np.sqrt(Om*(1+z)**3+Or*(1+z)**4+1-Om-Or); m=6*Om*(1+z)**3
    K,SS=np.meshgrid(np.geomspace(1e-3*E,1/(H0pc*kau),120), np.concatenate([np.geomspace(2e-3,1e3,25)*y for y in (1,1e-2,1e-6,1e-30)]))
    val=f(K,SS,9*xi*E**n,m*fb,m*(1-fb),6*Or*(1+z)**4); i=np.unravel_index(val.argmin(),val.shape)
    if val[i]<best[0]: best=(val[i],z,K[i],SS[i])
    if z in (0.,): print("   ",foot,"z=0: smallest R - 1/S over k: %.3g (always > 0)"%((val-1/SS).min()))
  print(foot,"smallest R over the scan %.4g at z %.3g, k/H0 %.3g, S %.3g"%best)
