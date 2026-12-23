"""BREAKER on BEAT, SI: largest k with the swinging field joined to its own outgoing wave outside the halo, against BEAT's 'field zero at the edge'.
r^2 g^2/(a0+g) = G Mb + k^2 int A r^2 dr; A = phi - phi(R) + A(R). BEAT: A(R)=0. Here: outside A = -C cos(kr)/r (in-phase part of the outgoing wave), slope g(R): A(R) = -g R cos/(cos + kR sin)."""
import numpy as np
from scipy.optimize import brentq
G=6.6743e-11;MS=1.98847e30;KPC=3.0856776e19;C=2.99792458e8
def miss(Mb,a0,k,R,join,n=1500):
    r=np.geomspace(1,R,n)*KPC;kk=k/1e3/KPC;f=lambda s:(s/r**2)/2+np.sqrt((s/r**2)**2/4+s/r**2*a0);s0=np.full(n,G*Mb*MS);g0=f(s0);g=g0;x=kk*r[-1]
    cum=lambda y:np.r_[0,np.cumsum((y[1:]+y[:-1])/2*np.diff(r))]
    for i in range(400):
        p=cum(g);A=p-p[-1]-(g[-1]*r[-1]*np.cos(x)/(np.cos(x)+x*np.sin(x)) if join else 0);s=s0+kk**2*cum(A*r*r)
        if (s<=0).any():return 1.
        gn=.5*g+.5*f(s)
        if abs(gn/g-1).max()<1e-10:break
        g=gn
    return abs(g/g0-1).max()
for f,a in (("canonical",9.3603e-11),("alt",1.1312e-10)):
    for R in (30.,50.,60.,100.):
        for j in (0,1):print(f"{f} end {R:.0f} kpc, "+("joined to the wave outside" if j else "BEAT's edge            ")+": largest k for 5 per cent "+" ".join(f"{brentq(lambda k:.05-miss(m,a,k,R,j),.05,25,xtol=1e-3):.2f}" for m in (1e10,6e10,2e11))+" | 20 per cent "+" ".join(f"{brentq(lambda k:.2-miss(m,a,k,R,j),.05,38,xtol=1e-3):.2f}" for m in (1e10,6e10,2e11)),flush=True)
print("turns in 10 Gyr, k 3.58, difference in depth (500 km/s)^2:",3.58/1e3/KPC*(5e5/C)**2*C*10*3.15576e16/2/np.pi)
print("comoving q that swings freely (K<k=3.58) below redshift k/q-1: q 0.1 ->",3.58/.1-1,"; 1 ->",2.58,"; 5 -> never")
