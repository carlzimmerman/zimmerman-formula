# Q3 blind (a): sharp problem in the plane, linear pull law, two equal line charges: EXACT by conformal map.
# joined zone: f'(z)=2R(1-t^2)/(1-t z^2)^2, t in (0,1), R = radius of one zone. D/(2R) = [t+(1-t^2)atanh t]/sqrt t
import numpy as np
from scipy.optimize import minimize_scalar,brentq
d=lambda t:(t+(1-t*t)*np.arctanh(t))/np.sqrt(t)
m=minimize_scalar(lambda t:-d(t),bounds=(.3,.95),method='bounded');tm=m.x;print("joined exists up to D/(R1+R2)=%.5f at t=%.4f"%(d(tm),tm))
neck=lambda t:2*(1-t*t)*(1/(2*(1+t))+np.arctan(np.sqrt(t))/(2*np.sqrt(t)))  # f(i)/i over R
# force: regular part of u' at source. u=Re W, W=(Q/2pi)log..., expand by finite difference; Q/2pi=E R, set E=R=1
def F(t):
    c=np.sqrt(t); fp=lambda z:2*(1-t*t)/(1-t*z*z)**2
    fpp=2*(1-t*t)*2*2*t*c/(1-t*c*c)**3; f1=fp(c)
    # W=log(z-c)+r(z), r=log(z+c)-log(1-cz)-log(1+cz); log(f(z)-f(c))=log(z-c)+log f1+ (fpp/2f1)(z-c)
    rp=1/(2*c)+c/(1-c*c)-c/(1+c*c)
    return (rp-fpp/(2*f1))/f1   # regular du/dx at right source
ts=np.linspace(1-1e-7,.05,400001);D=2*d(ts);f=np.array(F(ts))
# J (per 4 pi J -> units 2pi E^2R^2...) : dJ/dD = 2 pi * ureg'(source); start at touching where neck=0 and J=2 J1
J=np.concatenate([[0],np.cumsum(.5*(f[1:]+f[:-1])*np.diff(D))])
i=np.argmax(D);st=np.arange(len(ts))>i
j=np.where((J[1:]*J[:-1]<0)&st[1:])[0]
print("equal J at D/(R1+R2)=",D[j]/2," J diff at touching (joined stable):",np.interp(-1,-D[i:]/2,J[i:]),"x 2 pi E^2 R^2; at largest D:",J[i])
for x in (tm,.05): print("neck half width/R at t=%.3f: %.4f"%(x,neck(x)))
k=i+np.argmin(abs(D[i:]/2-1));print("stable neck at touching distance %.4f R"%neck(ts[k]))
