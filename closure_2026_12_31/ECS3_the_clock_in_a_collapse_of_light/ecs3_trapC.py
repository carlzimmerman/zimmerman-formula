"""
ECS3 L8, case C: the light that leaves p is trapped later.  After the gas (0 < v < 1, mass lambda) one thin heavy shell of light falls in
at v = v1, so that the horizon of the sum swallows the first ray from p.  Two slices at the same far time, the one without pull at p and
the one held at p on the first ray: how fast does the difference that is seen from far die away?
On the shell r and Z run through.   argument: nothing
"""
import warnings
import numpy as np
from scipy.interpolate import CubicSpline
from ecs3_lib import *
from ecs3_caseC import *
from ecs3_caseC_after import Free, first_ray
from ecs3_caseA import vac_vol_diff
warnings.filterwarnings('ignore')

lam, v1, Mt = 1/32., 1.2, 0.35


def beyond(v, r, Z, M, V=0.0):
    """slice with (r, Z) at v in empty space of mass M, followed in v (which runs through a narrowest place) out to r = 3 M; C and far time,
    then the volume inside and the r where that stops.  None: it falls on r = 0"""
    n, E = nE(1-2*M/r, Z); C = -r*r*n
    if r < 3*M:
        e1 = lambda v, W: W[0]-3*M
        e2 = lambda v, W: W[0]-1e-3*M
        e1.terminal = True; e1.direction = 1; e2.terminal = True
        q = ode(lambda v, W: [0.5-M/W[0]+W[1], (2*W[1]/W[0])*(1-M/W[0]-2*W[1]), W[0]**2*np.sqrt(2*W[1])], v, v+200*M, [r, Z, V], rtol=1e-12, atol=1e-15, events=[e1, e2])
        if not len(q.t_events[0]): return None
        v, r, V = q.t[-1], q.y[0, -1], q.y[2, -1]
    return C, far_T(v, r, C, M), V, r


def on(c, Y):
    """slice state at v = 1 (ln x, ln Z, volume) -> r, Z on the heavy shell, then what "beyond" gives"""
    M = c.M; r, Z = np.exp(-Y[0]), np.exp(Y[1])
    ev = lambda v, W: W[0]-1e-4*M
    ev.terminal = True
    q = ode(lambda v, W: [0.5-M/W[0]+W[1], (2*W[1]/W[0])*(1-M/W[0]-2*W[1]), W[0]**2*np.sqrt(2*W[1])], 1.0, v1, [r, Z, Y[2]], rtol=1e-12, atol=1e-15, events=ev)
    if q.status == 1: return None
    r, Z, V = q.y[:, -1]; z = beyond(v1, r, Z, Mt, V)
    return None if z is None else (r, Z)+z


if __name__ == '__main__':
    c = CaseC(lam); M = c.M; F = Free(c); hu = first_ray(c)
    rr = 1/c.x1
    q = ode(lambda v, W: [0.5-M/W[0]], 1.0, v1, [rr]).y[0, -1]
    print('ECS3 case C, trapped later: lambda = 1/32, gas up to v = 1, then a thin heavy shell at v = %.1f; mass seen from far M_t = %.2f = %.1f times the gas' % (v1, Mt, Mt/M))
    print('   first ray from p reaches v = 1 at r = %.4f and the heavy shell at r = %.4f = %.3f M_t, inside 2 M_t: %s' % (rr, q, q/Mt, q < 2*Mt))
    rs = lambda r: r+2*Mt*np.log(abs(r/(2*Mt)-1))
    def table(o, a, b):
        """orbit positions from a (early) towards b; the last one that still gets out is found by halving"""
        good = lambda u: on(c, o.so.sol(u)[:3]) is not None
        g = np.linspace(a, b, 200); i = next((i for i, u in enumerate(g) if not good(u)), None)
        lo, hi = (g[i-1], g[i]) if i is not None else (g[-1], g[-1])
        for _ in range(50):
            m = 0.5*(lo+hi)
            if good(m): lo = m
            else: hi = m
        us = lo+np.sign(a-b)*np.exp(np.linspace(np.log(abs(a-lo)), np.log(1e-13), 420)); rows = []
        for u in us:
            z = on(c, o.so.sol(u)[:3])
            if z is not None: rows.append((z[3], z[2], u, z[0]))
        r = np.array(rows); k = [0]
        for j in range(1, len(r)):
            if r[j, 0] > r[k[-1], 0]+1e-9: k.append(j)
        return r[k], lo
    th, eh = table(hu, 12.0, 0.0)
    tf, ef = table(F.p, 20.0, 0.0)
    Cf, Ch = CubicSpline(tf[:, 0], tf[:, 1]), CubicSpline(th[:, 0], th[:, 1])
    T0 = float(np.interp(-2*Mt, -tf[:, 3], tf[:, 0]))
    print('   the slice without pull meets the heavy shell at r = 2 M_t at far time T_0;  times below are counted from T_0, in M_t;  the hole\'s last slice has C/M_t^2 = %.7f' % CMAX)
    chk = []
    for o, tb in ((F.p, tf), (hu, th)):
        for x in (0.5, 3.0, 7.0):
            u = tb[np.searchsorted(tb[:, 0], T0+x*Mt), 2]; d = 1e-4*max(u, 1e-3); a, b = on(c, o.so.sol(u-d)[:3]), on(c, o.so.sol(u+d)[:3])
            dV = a[4]-b[4]+vac_vol_diff(a[5], a[2], b[5], b[2], Mt); chk.append((dV/(a[3]-b[3]), on(c, o.so.sol(u)[:3])[2]))
    print('   check, growth of the volume with far time against C (six slices): '+', '.join('%.7f / %.7f' % q for q in chk))
    for dT in (-2, 0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 15):
        T = T0+dT*Mt
        if not (tf[0, 0] < T < tf[-1, 0] and th[0, 0] < T < th[-1, 0]): print('   T_0 %+5.1f M_t: outside the table' % dT); continue
        a, b = float(Cf(T)), float(Ch(T)); d = a-b
        # what it does outside: the two slices at r = 3 M_t, apart in time by
        C = 0.5*(a+b); g = lambda u: 1/(1-2*Mt*u+C*C*u**4)**1.5
        dt = d*gl(g, 0.0, 1/(3*Mt), 8)
        print('   T_0 %+5.1f M_t: C/M_t^2 without pull %+.8f, held %+.8f, difference %.3e;  apart at r = 3 M_t by %.3e M_t' % (dT, a/Mt**2, b/Mt**2, d/Mt**2, dt/Mt))
    g = np.linspace(T0, T0+30*Mt, 3001); g = g[(g < tf[-1, 0]) & (g < th[-1, 0])]; d = (Cf(g)-Ch(g))/Mt**2
    k = np.where(np.abs(d) > 1e-3)[0][-1]; i, j = np.searchsorted(g, T0+14*Mt), np.searchsorted(g, T0+18*Mt)
    print('   difference below 1e-3 M_t^2 from T_0 + %.1f M_t on; between T_0 + 14 and + 18 M_t it falls by e in %.4f M_t (the clock on the hole\'s last slice: 1.8371)' % ((g[k+1]-T0)/Mt, (g[j]-g[i])/Mt/np.log(d[i]/d[j])))
