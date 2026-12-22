"""a_frw2.py : reviewer A, open part. a_frw.py left out the uniform eta that the cold density drives (V eta0 = rho_c/2: eta0 is tiny,
V eta0 is not). Put in here, with radiation, and compared with the lane's closed form 'red'."""
import sympy as sp, numpy as np
k,S,V,rb,rc,rr = sp.symbols('k S V rho_b rho_c rho_r', positive=True)
al,Ps,et,ph,Db,Dc,Dr,x = sp.symbols('alpha Psi eta phi D_b D_c D_r x', real=True)
rho = rb+rc+rr; Pp = rr/3
grad = -4*k**2*al*Ps + 2*k**2*Ps**2 + 4*k**2*al*et - 2*k**2*et**2 - 4*k**2*et*ph + 2*S*k**2*ph**2
N = 1+x*al; J = sp.exp(-3*x*Ps); Ve = rc*et*x + V*(x*et)**2        # V(eta0+eta)^2 = V eta0^2 + rho_c eta + V eta^2 (eta0 -> 0 at fixed V eta0)
loc = -N*J*(-rho + Ve) - (rho+Pp)*J - N*rb*(1+x*Db) - N*sp.exp(-x*et)*rc*(1+x*Dc) - N*rr*(1+x*Dr)**sp.Rational(4,3)*sp.exp(x*Ps)
print("linear terms left:", sp.collect(sp.expand(sp.diff(loc,x).subs(x,0)),(al,Ps,et)))
q2 = sp.expand(sp.diff(loc,x,2).subs(x,0)/2) + grad; fl = (al,Ps,et,ph)
M = sp.Matrix(4,4,lambda i,j: sp.diff(q2,fl[i],fl[j]))
e = 3*(rho+Pp)/(4*k**2); r = rr/k**2; c = rc/(4*k**2); v = V/(2*k**2)
R = 1/S + v + 1 + c - (1-r)/(1+e)**2 - 6*c/(1+e)
print("det / [256 S k^8 (1+e)^2 R] =", sp.simplify(M.det()/(256*S*k**8*(1+e)**2*R)))
T = 2*V; e0 = 3*(rb+rc)/(4*k**2); red = -T - rc + 6*rc/(1+e0) - 3*(rb+rc)*(2+e0)/(1+e0)**2 - 4*k**2/S
print("lane's red + 4 k^2 R, no radiation:", sp.simplify(red + 4*k**2*R.subs(rr,0)))
f = sp.lambdify((k,S,V,rb,rc,rr), R - 1/S - v, 'numpy')
Om=0.315; Or=9.2e-5; fb=1/6.41
w=9e9
for z in np.concatenate([np.linspace(0,10,21), np.geomspace(11,1e5,60)]):
    m=6*Om*(1+z)**3; E=np.sqrt(Om*(1+z)**3+Or*(1+z)**4+1-Om-Or); kk=np.geomspace(1e-4*E,1e5*E,400); q=f(kk,1.,1.,m*fb,m*(1-fb),6*Or*(1+z)**4)*kk**2/E**2
    if q.min()<w: w,wz,wk=q.min(),z,kk[q.argmin()]/E
print("smallest (R - 1/S - V/2k^2) k^2/H^2 with radiation, z 0 to 1e5: %.3g at z %.3g, k/H %.3g (positive wanted)"%(w,wz,wk))
