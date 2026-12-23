"""Rows. Row of choice: r_L without the supernova's own FASHI entry."""
from s_lib import *
s = load(); o = load(own_fashi=False)
def row(nm, k=None, f=s, **kw):
    q = f if k is None else f[k]
    x = (lambda d: {'extra': d.HOST_LOGMASS.values[:, None]-10.}) if kw.pop('mass', 0) else (lambda d: {})
    q = q.reset_index(drop=True); L = q.dropna(subset=['rL']).reset_index(drop=True)
    print('--', nm); say('   beta alone', L, ['rL'], **x(L), **kw); say('   t alone', q, ['y'], **x(q), **kw); say("   beta and t'", L, ['rL', 'y'], **x(L), **kw)
print('hosts with no usable mass (<= 5):', (s.HOST_LOGMASS <= 5).sum())
row('beyond 40 Mpc', s.d > 40); row('no calibrators', s.cal == 0); row('20 degrees off the plane', abs(s.b) >= 20)
row('host mass as a term', s.HOST_LOGMASS > 5, mass=1); row('nothing pulled in', clip=False)
row('peak after MJD 57204', s.PKMJD > 57204); row("own FASHI entry left out of r_L", f=o)
