# Q4 (and Q2 kick) blind
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
h=.674;Om=.315;s8=.81;Ob=Om/6.41;Mpc=3.0857e22;H0=h*1e5/Mpc;T=2.7255/2.7
Or=4.15e-5/h**2;OL=1-Om-Or
def T_eh(k): # k in h/Mpc, no-wiggle Eisenstein-Hu 98
    om=Om*h*h;ob=Ob*h*h
    s=44.5*np.log(9.83/om)/np.sqrt(1+10*ob**.75)
    a=1-.328*np.log(431*om)*Ob/Om+.38*np.log(22.3*om)*(Ob/Om)**2
    G=Om*h*(a+(1-a)/(1+(.43*k*h*s)**4)); q=k*T*T/G
    L=np.log(2*np.e+1.8*q);C=14.2+731/(1+62.5*q);return L/(L+C*q*q)
k=np.logspace(-5,3,20001);P=k**.965*T_eh(k)**2;lk=np.log(k)
W=lambda x:3*(np.sin(x)-x*np.cos(x))/x**3
I=lambda f:np.trapz(f,lk)
P*=s8**2/I(k**3*P*W(8*k)**2/2/np.pi**2)
sd=np.sqrt(I(k*P/2/np.pi**2));print("rms |displacement| today %.2f Mpc/h (3D)"%sd)
Ez=lambda a:np.sqrt(Om/a**3+Or/a**4+OL)
D0=lambda a:Ez(a)*quad(lambda x:1/(x*np.sqrt(Om/x**3+OL))**3 if x>0 else 0,0,a)[0]*np.sqrt(Om/a**3+OL)/Ez(a)
def D(a): # LCDM growth times a Meszaros factor for radiation
    aeq=Or/Om; return D0(a)/D0(1)*(1+2/3*aeq/a)/(1+2/3*aeq)
fc=5.41/6.41;frho=1.5*Om*H0**2
p=lambda E:E*E/(1+E)-E+np.log1p(E)
Ee=[brentq(lambda x:p(x)-b,1e-6,9) for b in(7.834e-4,1e-2)]
print("end pull E/a0",Ee," as flux E/(1+E):",[x/(1+x) for x in Ee])
for nm,a0 in(("canonical",9.3603e-11),("alt",1.1312e-10)):
    print(nm)
    for z in(0,1,2,3,5,10,20,50,100,300,1100):
        a=1/(1+z);y=frho*fc*(1+z)**2*D(a)*sd*Mpc/h/a0
        kk=7.834e-4*a0**2/(frho*fc*(1+z)**3)
        print("  z %5d pull/a0 %.4f  /end %.2f (b=1e-2: %.2f) | kick xi: sqrt %.4g km/s, sqrt(2xi) %.4g km/s; in halo 200x: %.4g"%(z,y,y/Ee[0],y/Ee[1],kk**.5/1e3,(2*kk)**.5/1e3,(kk/200)**.5/1e3))
    f=lambda z,L:frho*fc*(1+z)**2*D(1/(1+z))*sd*Mpc/h/a0-L
    print("  crosses end pull at z=%.2f, (1e-2) z=%.2f, a0 at z=%.1f"%(brentq(f,0,1100,args=(Ee[0],)),brentq(f,0,1100,args=(Ee[1],)),brentq(f,0,1100,args=(1.,))))
