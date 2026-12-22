# Lead's check of SYN7's two main statements; lane code not opened. a0 = 1, x = pull, y = Newton's pull.
import sys
from scipy.integrate import quad
from scipy.optimize import brentq
mut='MUT' in sys.argv; k=2 if mut else 3
f=lambda s:(k-1)/(1+s)**k                      # spread of thresholds, normalised to 1
bad=0
for x in (.01,.1,1,5,50):                       # side by side: y = Int f(s)(x-s)+ ds against the law x^2/(1+x)
    y=quad(lambda s:f(s)*(x-s),0,x)[0]; r=y/(x*x/(1+x)); bad|=abs(r-1)>1e-6; print('side by side x=%-5g y/law = %.6f'%(x,r))
def emt(x):                                     # 3D effective medium (Bruggeman): element s has mu = 1 - s/x_loc, x_loc = pull inside it
    def F(m):                                   # sphere in medium m, far pull x: flux condition mu_s x_loc + 2 m x_loc = 3 m x
        def g(s):
            xl=(3*m*x+s)/(1+2*m)                # open element
            if xl<=s: xl=1.5*x                  # closed element (mu = 0)
            return f(s)*(xl-x)                  # mean pull inside elements equals the far pull
        s0=1.5*x; return quad(g,0,s0,limit=200)[0]+quad(g,s0,float('inf'),limit=200)[0]
    try: return brentq(F,1e-9,1)
    except ValueError: return 0.0
for x in (.2,.3,.4,.7,1,2,5):
    m=emt(x); p=max(0,(x-1/3)/(x+2/3)); print('through space x=%-4g mu = %.4f ; lane formula %.4f'%(x,m,p)); bad|=(not mut) and abs(m-p)>.01
sys.exit(1 if bad else 0)
