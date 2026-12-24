import os; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.integrate import quad
pi=np.pi; k=lambda s:np.sqrt(4*pi/s)
n=quad(lambda q:q*q*np.exp(-pi*q*q),0,20)[0]/(2*pi**2)
r=quad(lambda q:q**3*np.exp(-pi*q*q),0,20)[0]/(2*pi**2)
print("caught states, units (g v): number %.7f = 1/(2pi)^3 = %.7f ; energy of their motion %.7f = 1/(4 pi^4) = %.7f"%(n,1/(2*pi)**3,r,1/(4*pi**4)))
def run(g,H,N,steps_per):
    # x''+3H x' = -g n0 a^-3 sign(x), v=1, start at x=0
    F=g*g**1.5/(2*pi)**3; x,p,t,a=0.,1.,0.,1.; amps=[]; T=1/F
    while np.log(a)<N:
        dt=T*a/steps_per if H>0 else T/steps_per
        # p is comoving momentum a^3 x'
        s=np.sign(x) if x else 1.
        p0=p; p-=F*s*dt/2; am=a*np.exp(H*dt/2); x+=p/am**3*dt; a*=np.exp(H*dt)
        s=np.sign(x) if x else 1.
        p-=F*s*dt/2; t+=dt
        if p0*p<=0 and p0!=0: amps.append((a,abs(x)))
        if H==0 and amps: break
    return F,amps
for g in (.5,1.):
    F,a=run(g,0,1,4000); print("first turning point, g=%.1f: run %.3f, 4 pi^3/g^2.5 = %.3f"%(g,a[0][1],4*pi**3/g**2.5))
F,a=run(1.,0.0002*1/(4*pi**3)*20,1.2,400)
a=np.array(a); m=len(a); q=np.polyfit(np.log(a[5:,0]),np.log(a[5:,1]),1)[0]
print("slow expansion, %d turns: swing falls as a^%.3f (constancy of the action integral says a^-1)"%(m,q))
print("then rho(phi and caught states) ~ a^-3 x a^-1 = a^-4: it thins like light, the height V0 does not")
print("numbers for the push, with v^2/2 = V0 taken by hand (canonical / alt):")
for nm,s in (("energy at the first turning point (all of v^2/2)",1.),("n sqrt(g v), g=1",(2*pi)**3/2),("energy of their motion at rest point, g=1",2*pi**4)):
    print("  %-52s s=%.2f kappa=%.3f / %.3f"%(nm,s,k(s),k(s)/1.21))
print("the last two go as kappa ~ g; kappa=1/2 needs g = %.3f and %.3f"%(.5/k((2*pi)**3/2),.5/k(2*pi**4)))
rho4=2.24e-3; M=2.435e27; v=np.sqrt(2)*rho4**2
for e in (1.,1e-3): print("slope of V equal to %g V0/M: caught states hold it for %.1f e-folds (g=1)"%(e,np.log(v**1.5/(2*pi)**3/(e*rho4**4/M))/3))
print("sign of the force: E(n)=min over phi of [m^2 (phi-p0)^2/2 + g phi n], m=g=1, p0=1")
f=np.linspace(0,1,200001)
for n in (0.,.2,.4,.6): print("  n=%.1f E=%.4f  E/n=%s"%(n,(.5*(f-1)**2+f*n).min(),"-" if n==0 else "%.4f"%((.5*(f-1)**2+f*n).min()/n)))
print("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
