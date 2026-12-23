"""SYN24, the soft upper limit: a galaxy that gathers ordinary matter evenly outgrows a halo that follows with one return time. python3 -B syn24_upper.py"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def lag(tau,y0=.1,t0=1.,t1=13.8):
    """whole pull under the law's, dex, today; inner pull y0*a0 today, ordinary matter growing evenly with time. In units of a0"""
    y=lambda t:y0*t/t1; law=lambda y:y/2+np.sqrt(y*y/4+y); ex=lambda t:law(y(t))-y(t); s=solve_ivp(lambda t,m:(ex(t)-m)/tau,(t0,t1),[ex(t0)],rtol=1e-9,atol=1e-12); return np.log10(law(y(t1))/(y(t1)+s.y[0,-1]))
if __name__=="__main__":
    for t in (.3,1,2,3,3.47,5,10): print(f"tau {t} Gyr: {lag(t):.3f} dex under the law")
    for y in (.1,.03,1.): print(f"inner pull {y} a0: tau_up {brentq(lambda t:lag(t,y)-.068,.05,200):.2f} Gyr" if lag(200,y)>.068 else f"inner pull {y} a0: no limit up to 200 Gyr (largest lag {lag(200,y):.3f} dex)")
    print("the same on both footings: only the pull in units of a0 enters. CFG763's own line: 3.47 Gyr")
