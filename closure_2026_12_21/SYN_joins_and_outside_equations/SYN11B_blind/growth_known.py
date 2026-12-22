"""Why the all-mass control is missed: which web field gives 4.76 / 5.40, and the self-consistent web field."""
from growth import *
from scipy.optimize import brentq
_,m0=grow(.05,1e-10,0,2,law=False)
for f,a0 in A0.items():
    w={'canonical':4.76,'alt':5.40}[f]
    fc=brentq(lambda q:grow(.05,a0,0,8,mode='all',fac=np.exp(q))[1][1]/m0[1]-w,-1,5)
    print(f,'standard-growth field x',round(float(np.exp(fc)),2),'gives',w,'| self-consistent field gives z=2',round(selfc(a0),2),
      '| growth only from a=1/100, 1/30:',[round(grow(.05,a0,0,8,mode='all',a_i=x)[1][1]/grow(.05,a0,0,8,law=False,a_i=x)[1][1],2) for x in (1/100,1/30)])
