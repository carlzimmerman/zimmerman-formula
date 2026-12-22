"""Questions 1 and 2: local slopes of the mock stellar halo and of the cited source."""
import numpy as np
from mwlib import *
R = [30., 40., 50., 80., 120., 160.]
print('local slope -dln(rho)/dln(r) of rho ~ (r/rd)^-1 (1+r/rd)^(1-g), g = 4.55')
print('  rd      ' + ''.join(f'{r:8.0f}' for r in R))
for rd in (10., 12.5, 15., 17.5, 20.):
    f = Formula(rd); num = [-(f.lnrho(r*1.0001)-f.lnrho(r/1.0001))/(2*np.log(1.0001)) for r in R]
    assert np.allclose(num, f.slope(np.array(R)), atol=1e-6)
    print(f'  {rd:5.1f}   ' + ''.join(f'{x:8.3f}' for x in f.slope(np.array(R))))
rd = np.linspace(10, 20, 100001)
print('  mean over the uniform prior 10-20: ' + ''.join(f'{(1+3.55*(r/rd)/(1+r/rd)).mean():8.3f}' for r in R))
print('extreme corner of the prior box, g = 5, rd = 10: ' + ''.join(f'{x:8.3f}' for x in Formula(10., 5.).slope(np.array(R))))
print('radius at which rd = 10 (20) and g = 4.55 first comes within 0.10 of 4.55: x/(1+x) = 1-0.1/3.55 ->', round(10*(35.5-1), 0), round(20*(35.5-1), 0), 'kpc')
print('scale length needed for slope 4.55 at 50 kpc with g = 4.55: none (only rd -> 0); with g = 5:', round(50*(1/(3.55/4)-1), 2), 'kpc')
print('\nsource, Amarante et al.: break 19.1 (+1.7 -1.8) kpc, inner 2.85 (+0.14 -0.17), outer 4.55 (+0.10 -0.11), fitted over 5-120 kpc')
print('local slope of a standard broken power law at 30-120 kpc: 4.55 at every radius (4.44 to 4.65)')
print('eq. 9 taken literally as printed, (rq - rbr)^aout: slope 4.55 r/(r-19.1): ' + ''.join(f'{4.55*r/(r-19.1):8.2f}' for r in R), ' -> infinite at the break, so a misprint, not a profile')
print('mean slope between 30 and 120 kpc, i.e. ln[rho(30)/rho(120)]/ln 4: ' + ', '.join(f'rd={q:.0f}: {-(Formula(q).lnrho(120.)-Formula(q).lnrho(30.))/np.log(4.):.3f}' for q in (10, 15, 20)))
