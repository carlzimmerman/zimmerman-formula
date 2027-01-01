"""family B: slices that come out of p along the slowly widening cylinder R ~ 1.5 m(r)"""
import numpy as np
from families import *
def xstar(cl, r0, rtol=1e-10):
    side = slow_x(cl, r0, rtol)
    lo, hi = 1.2, 2.6
    slo, shi = side(lo), side(hi)
    if not (slo < 0 < shi): return None
    while hi-lo > 4e-16*hi:
        mid = 0.5*(lo+hi)
        if mid in (lo, hi): break
        if side(mid) > 0: hi = mid
        else: lo = mid
    return 0.5*(lo+hi)
def famB(cl, r0, eta=1e-6, rtol=1e-12, xs=None, **kw):
    if xs is None: xs = xstar(cl, r0)
    if xs is None: return None
    y = cyl_state(cl, r0, xs*(1+eta)); r = r0
    code, y, r, out, se, ns = integ(cl, y, r, 1, rtol=rtol, **kw)
    if code != 1: return dict(code=code, T=np.nan, y=y, r=r, out=out, xs=xs)
    res = finish(cl, y, want_N=False); res['code'] = res.get('code', 1); res['out'] = out; res['y'] = y; res['xs'] = xs
    return res
if __name__ == '__main__':
    for n, b in ((2, 100.), (3, 100.)):
        cl = Cloud(n, b)
        Tp = regular(cl, 1e-14*cl.ts0, rtol=1e-13, hmax=0.1); Cp = Tp['C']; Tp = Tp['T']
        print('n=%d b=%g T_p=%.9f C_p=%.9f'%(n, b, Tp+cl.ts0, Cp))
        for r0 in (0.5, 1., 2., 5., 10., 20., 30., 40., 50., 60., 70., 80., 90., 95., 98.):
            q = famB(cl, r0)
            if q is None: print('   r0', r0, 'no bracket'); continue
            print('   leaves near r=%.3g: R/m on cylinder %.8f  T-Tp %.8f  C %.9f  R_b %.6f E_b %.5f code %s %s'%(r0, q['xs'], q['T']-Tp, q.get('C', np.nan), q.get('Rb', np.nan), q.get('E', np.nan), q['code'], 'throat' if q.get('throat') else ''))
