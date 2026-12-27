import sympy as sp, numpy as np
from scipy.integrate import solve_ivp, quad
# (5) body rest frame, static weak metric N=1+Phi, spatial factor A=1-Phi. K=0 slicing T=t+pi: d_i(N^2 A d_i pi)=0, pi->v z.
# speed of the frame past the matter in a local orthonormal frame: w=(N/A) grad pi  (v=1)
def metric(eps):
    Ph=lambda r: np.where(r<1,-eps*(3-r*r)/2,-eps/np.maximum(r,1e-9)); 
    c=lambda r: (1+Ph(r))**2*(1-Ph(r))
    dc=lambda r: (c(r*(1+1e-6))-c(r*(1-1e-6)))/(2e-6*r)
    rhs=lambda r,y:[y[1],-(2/r+dc(r)/c(r))*y[1]+2*y[0]/r**2]
    r0,R=1e-3,1e5
    s1=solve_ivp(rhs,(r0,1),[r0,1],rtol=1e-11,atol=1e-14,dense_output=True); y=s1.y[:,-1]
    s2=solve_ivp(rhs,(1,R),y,rtol=1e-11,atol=1e-14); norm=s2.y[1,-1]
    fac=lambda r:(1+Ph(r))/(1-Ph(r))
    w0=fac(r0)*s1.y[1,0]/norm
    # mass average of w_z = <fac*(f'+2f/r)/3>
    wm=quad(lambda r:3*r*r*fac(r)*(s1.sol(r)[1]+2*s1.sol(r)[0]/r)/3,r0,1)[0]/(1-r0**3)/norm
    return (1-w0)/eps,(1-wm)/eps
for eps in (1e-2,1e-3,1e-4): print('metric only, eta->0: eps=%g  centre %.4f (5/2)  mass mean %.4f (2)'%((eps,)+metric(eps)))
# eta part = matter problem with (1-mu)->eta/2 : centre slope of ball solution / q
s=np.sqrt(6*1e-3); H=6+s*s+s*s/(s/np.tanh(s)-1); C=3*s*s/(2*H); i1=(s*np.cosh(s)-np.sinh(s))/s**2
print('centre U/v /q weak:',((1-6/H)+(-2*C/i1)/(3*s))/1e-3)
# (4) rotation
x,y,z,W=sp.symbols('x y z Omega'); rho=sp.Function('rho')(sp.sqrt(x**2+y**2),z); m=sp.Function('m')(sp.sqrt(x**2+y**2),z)
print('div[(1-mu)rho Omega x r] =',sp.simplify(sp.diff(m*rho*(-W*y),x)+sp.diff(m*rho*(W*x),y)))
# (6),(7)
f=lambda q:(lambda s:9/(6+s*s+s*s/(s/np.tanh(s)-1)))(np.sqrt(6*q))
print('uniform q=1: F=',f(1.),' q=21.2:',f(21.2))
G,c,pc,Ms=6.674e-11,2.998e8,3.0857e16,1.989e30
print('screening length of a medium 0.1 Msun/pc^3, 1-mu=1, delta=1e-7 [kpc]:',np.sqrt(1e-7*c**2/(8*np.pi*G*0.1*Ms/pc**3))/pc/1e3)
print('omega R/c for the Sun at Jupiter period:',2*np.pi/(11.86*3.156e7)*6.957e8/c)
print('coef of pair term over G m m/r at 230 km/s :',(230e3/c)**2/1e-7)
# FE for Sun at various 1-mu
import runpy,io,contextlib,warnings; warnings.filterwarnings('ignore')
with contextlib.redirect_stdout(io.StringIO()): M=runpy.run_path(__file__.replace('e_final','b_numeric'))
for om in (1,.3,.1,.01,1e-3): print('Sun 1-mu=%g F=%.5f'%(om,M['fem'](21.2*om,M['sig'],400)))
