"""HOD1, parts A2 and A3: the hold that keeps the charge up, the random motion that would give it, and the bill for stirring. python3 -B hod1_need.py -> hod1_need.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess
import numpy as np
import hod1_build as B
H = os.path.dirname(os.path.abspath(__file__)); L = []
def out(s): print(s); L.append(s)
MS, PC, YR = 1.98847e33, 3.0857e18, 3.156e7; CC = MS / (1e3 * PC) ** 3
def table(f, s): t = subprocess.run([B.E + '/flat_need', B.A0[f], 'matter=' + B.MATTER, 'need=%g' % s], capture_output=True, text=True).stdout; return np.array([[float(x) for x in l.split()[1:]] for l in t.splitlines() if l.startswith('NEED')])
if __name__ == '__main__':
    subprocess.check_call(['/usr/bin/clang', '-O3', '-w', '-DACCELERATE_NEW_LAPACK', '-o', B.E + '/flat_need', H + '/hod1.c', '-framework', 'Accelerate', '-lm'])
    for f in B.A0:
        a = table(f, 1.); q = (a[:, 0] > 4) & (a[:, 0] < 20) & (a[:, 1] > .3) & (a[:, 1] < 5); out('%s: known answer, the flat state holds itself: missing force over gravity, middle of the places %.3f' % (f, np.median(np.hypot(a[q, 3], a[q, 4]) / np.hypot(a[q, 7], a[q, 8]))))
        t = table(f, 0.); i = np.argmin(np.hypot(t[:, 0] - 8.122, t[:, 1])); out('  known answer, the round state turns at %.1f km/s at the Sun (FDS1: %s)' % ((-t[i, 7] * t[i, 0]) ** .5, {'canonical': 202.2, 'alt': 207.3}[f]))
        t = table(f, .3); R, z = np.unique(t[:, 0]), np.unique(t[:, 1]); g = {n: t[:, k].reshape(len(z), len(R)) for n, k in zip(('rho', 'HR', 'Hz', 'bR', 'bz', 'gR', 'gz'), range(2, 9))}; power = mass = 0
        out('  share 0.3: at distance R, height z: hold up (km/s)^2/kpc, over the ordinary matter\'s own pull down; hold sideways over its own pull in; random speed one way that gives the hold')
        s2 = np.zeros_like(g['rho'])
        for i in range(len(R)):
            r, h = np.maximum(g['rho'][:, i], 1e-9), g['Hz'][:, i]; p = np.zeros(len(z))
            for j in range(len(z) - 2, -1, -1): p[j] = p[j + 1] + .5 * (r[j] * h[j] + r[j + 1] * h[j + 1]) * (z[j + 1] - z[j])
            s2[:, i] = np.maximum(p / r, 0)
        for R0 in (8.1, 14., 20.):
            i = np.argmin(abs(R - R0)); out('   R %4.1f  ' % R[i] + '; '.join('z %.1f: %.0f, %.2f, %.2f, %.0f km/s' % (z[j], g['Hz'][j, i], g['Hz'][j, i] / abs(g['bz'][j, i]), g['HR'][j, i] / abs(g['bR'][j, i]), s2[j, i] ** .5) for j in [np.argmin(abs(z - v)) for v in (.4, 1.1, 2., 4., 8.)]))
        dz, dR = np.gradient(z), np.gradient(R); V = 4 * np.pi * R[None] * dR[None] * dz[:, None]; m = (R[None] < 20) & (z[:, None] < 10); K = 500 * 200 * 1e5; w = .25 * .15 * 1.85 * 6 * s2 * 1e10
        P = (np.maximum(g['rho'], 0) ** 2 * CC ** 2 * .5 * K * w * V * (1e3 * PC) ** 3 * m).sum(); E = (np.maximum(g['rho'], 0) * MS * 1.5 * s2 * 1e10 * V * m).sum()
        out('  inside 20 kpc: motion held %.1e erg, lost in meetings at %.1e erg/s (gone in %.0f million years). Handed over by gravity in HTG1, 1e11 Msun: 1.1e40 erg/s (clumps, blow-outs, infall); all supernovae 2.1e42. Needed over handed: %.0f, over all supernovae: %.1f -> %s' % (E, P, E / P / YR / 1e6, P / 1.1e40, P / 2.1e42, 'RULED OUT BY POWER' if P > 5 * 1.1e40 else 'not ruled out'))
    open(os.path.join(H, 'hod1_need.out'), 'w').write('\n'.join(L) + '\n')
