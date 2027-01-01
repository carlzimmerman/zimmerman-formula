"""Late times of family B: the slice leaves the cylinder in the vacuum part. C_B(T), sign of C_B-C_max, e-fold; value at T-T_p=1000."""
import numpy as np
from scipy.optimize import brentq
from famB import *
from slowman import *
from q4_main import setup
for n, b in ((2, 100.), (3, 100.)):
    cl, Tp, Cp, _ = setup(n, b); r0 = 0.965*b; xs = xstar(cl, r0, 1e-13)
    def end(x):
        y = cyl_state(cl, r0, x); code, y, r, out, se, ns = integ(cl, y, r0, 1, rtol=1e-13)
        R = np.exp(y[1]); sh, ch, v = np.sinh(y[2]), np.cosh(y[2]), np.sqrt(2/R); return y, R, -R*R*(sh-v*ch), ch-v*sh
    y, R, C, E = end(xs); S = (1.5-R)*np.sqrt(R*R+R+.75)/R**2
    print('n=%d b=%g limit slice at the surface: R_b=%.9f C-Cmax=%.3e E_b=%.4e S=%.4e  t_b-ts0=%.6f (surface reaches R=0 at %.6f)'%(n, b, R, C-CMAX, E, S, y[0], cl.lagb))
    last = None
    for L in np.arange(-3, -13.6, -0.75):
        q = famB(cl, r0, eta=10.0**L, xs=xs, rtol=1e-13)
        dT = q['T']-Tp; s = ''
        if last is not None and np.isfinite(dT): s = 'e-fold of (C-Cmax): %.6f'%(-(dT-last[0])/np.log(abs((q['C']-CMAX)/last[1]))) if (q['C']-CMAX)*last[1] > 0 else '(sign change)'
        print('    eta=1e%-6g T-T_p=%.6f C_B-Cmax=%+.6e R_b=%.8f E_b=%+.3e %s %s'%(L, dT, q['C']-CMAX, q['Rb'], q['E'], 'throat outside the surface' if q.get('throat') else '', s)); last = (dT, q['C']-CMAX)
    k = last[1]*np.exp(last[0]/(3*np.sqrt(6)/4)); print('    so C_B-Cmax -> %+.4g exp(-(T-T_p)/1.837117): at T-T_p=1000 it is %+.1e x 10^%d'%(k, np.sign(k)*10**((np.log10(abs(k))-1000/(3*np.sqrt(6)/4)/np.log(10))%1), np.floor(np.log10(abs(k))-1000/(3*np.sqrt(6)/4)/np.log(10))))
