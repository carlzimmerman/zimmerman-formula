# linear growth when the window law reads baryons in windows (mean included) and pulls baryons only; and the reach of a contrast threshold
import numpy as np, math
from scipy.integrate import solve_ivp
from scipy.special import spherical_jn
G=6.6743e-11; Mpc=3.0857e22; H0=67.4e3/Mpc; Om,Ob,OL,Or=.315,.0493,.685,9.2e-5; rc=3*H0**2/(8*math.pi*G); rb0=Ob*rc; Ms=1.98847e30
def H(u): u=np.maximum(u,1e-30); q=np.sqrt(u+16); s=np.sqrt(u); return .5+q/(2*s)-4/(s*q)-16/(s*q**3)
lu=np.linspace(-14,10,4000); uH=10**lu*H(10**lu); c=np.gradient(uH,10**lu)
C=lambda u:np.interp(np.log10(u),lu,c)
q=np.exp(np.linspace(math.log(1e-3),math.log(300),4000)); wq=spherical_jn(1,q)**2; wq/=wq.sum()     # dlnq weights
def boost(k,a,a0):           # k comoving 1/Mpc
    R=q/k*a*Mpc; return (wq*C(4*math.pi/3*G*rb0*a**-3*R/a0)).sum()
E=lambda a:math.sqrt(Or*a**-4+Om*a**-3+OL); fb=Ob/Om
def grow(k,a0,on=True,ai=1/1090.,af=1.):
    la=np.linspace(math.log(ai),0,120); B=np.array([boost(k,math.exp(x),a0) if on else 1. for x in la])
    def rhs(x,y):
        a=math.exp(x); e=E(a); dl=(-4*Or*a**-4-3*Om*a**-3)/(2*e*e); f=1.5*Om*a**-3/e**2; b=np.interp(x,la,B); s=fb*y[0]+(1-fb)*y[2]
        return [y[1],-(2+dl)*y[1]+f*(s+(b-1)*fb*y[0]),y[3],-(2+dl)*y[3]+f*s]
    s=solve_ivp(rhs,(math.log(ai),math.log(af)),[1e-3*1e-3,0,1e-3,1e-3],rtol=1e-6,atol=1e-12); return s.y[:,-1]
for n,a0 in (("canonical",9.3603e-11),("alt",1.1312e-10)):
    for k in (.05,.2,1.):
        y=grow(k,a0); s=grow(k,a0,False); print(n,"k",k,"boost today %.1f, z3 %.1f, z10 %.1f"%(boost(k,1,a0),boost(k,.25,a0),boost(k,1/11,a0)),"matter growth x%.1f  baryons x%.1f"%((fb*y[0]+(1-fb)*y[2])/(fb*s[0]+(1-fb)*s[2]),y[0]/s[0]))
print("window radius where a lone mass falls to contrast D over the mean baryon density, Mpc")
for M in (1e10,1e11,3e11):
    for z in (0,.27,2): print("%.0e z %.2f"%(M,z),{D:round((3*M*Ms/(4*math.pi*rb0*(1+z)**3*D))**(1/3)/Mpc,2) for D in (3,5.55,20,50,200)})
