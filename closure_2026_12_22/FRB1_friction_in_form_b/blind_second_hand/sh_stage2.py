"""Second hand, FRB1, stage 2 (after the lane's result was read): checks on its claims.
usage: sh_stage2.py keep | dense | orbits | elements | elements_table | ssc1
keep      the lane's own modes, in-step over static answer, per pattern and with the free-shift pattern (l = 1) taken apart
dense     my shells for a bright, dense galaxy: does "never in step" hold there?
orbits    my shells, nearly round orbits (farthest over nearest 1, 1.1, 1.25, 1.5), after the switch-on
elements  my own program for charge elements with a local spring (first order dropped), circle, blurred cluster
ssc1      SSC1's own programs, stiff world with its friction times 12, 20 and 37 (bins grade), pools kept outside the repository
"""
import os
import sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
UP = os.path.dirname(HERE)
np.seterr(all='ignore')
what = sys.argv[1]

if what == 'keep':
    sys.path.insert(0, UP)
    from frb1_model import Gal, GALS
    from frb1_global import Halo, graded
    from scipy.special import sph_harm
    print('in-step over static answer at frequency m Omega (switch-on rate 0.05), the lane\'s own modes, l to 12')
    print(' galaxy r/Re | lane, all l (its floor for the shift) | l = 1 alone, stars free | l = 1, stars held | all l, stars held | l = 2 to 12')
    for foot in ('canonical', 'alt'):
        for n in GALS:
            g = Gal(n, foot); H = Halo(g, lmax=12)
            for f in (0.5, 1.0, 2.0):
                r = f * g.Re; Om = g.at(g.Vc, r) / r
                T = {}
                for l in range(1, 13):
                    q = H.mode[l]; h = H.h(l, r)[:, 0]
                    P2 = [((q['B'].T @ h) ** 2, q['w2'])]
                    if l == 1:                         # the stars held: drop the last unknown
                        U, W = q['U'][:-1, :-1], q['W'][:-1, :-1]; C = np.linalg.cholesky(W)
                        w2, V = np.linalg.eigh(C.T @ U @ C); P2.append((((C @ V).T @ h[:-1]) ** 2, w2))
                    for k, (p2, w2) in enumerate(P2):
                        s = d = 0
                        for m in range(l, 0, -2):
                            Y2 = 2 * sph_harm(m, l, 0.0, np.pi / 2).real ** 2
                            s += Y2 * np.sum(p2 / np.maximum(w2, 1e-3 * np.median(w2)))
                            d += Y2 * np.sum(p2 / (w2 - (m * Om * (1 + 0.05j)) ** 2)).real
                        T[l, k] = (s, d)
                a = lambda ks: sum(T[k][1] for k in ks) / sum(T[k][0] for k in ks)
                hi = [(l, 0) for l in range(2, 13)]
                print(f'  {foot:9s} {n:3s} {f:3.1f} | {a([(1, 0)] + hi):7.3f} | {a([(1, 0)]):7.3f} | {a([(1, 1)]):7.3f} | {a([(1, 1)] + hi):7.3f} | {a(hi):7.3f}', flush=True)

elif what == 'dense':
    import sh_galaxy
    from sh_galaxy import Galaxy, G
    sys.argv = ['x']
    from sh_shells import Shells, instep
    sh_galaxy.GAL['bright'] = (6e10, 4.0, 1.0)
    sh_galaxy.GAL['dense'] = (1e10, 1.0, 1.0)
    sh_galaxy.GAL['middle'] = (3e9, 2.5, 1.0)
    print(' galaxy    r/Re    x     w0/Om across, along   in-step/static: all l,m (L 16)   l=1,m=1   l=2,m=2   extra share of the pull')
    for foot in ('canonical', 'alt'):
        for n in ('A', 'middle', 'bright', 'dense'):
            g = Galaxy(n, foot); sh = Shells(g)
            for f in (0.5, 1.0, 2.0):
                r = f * g.Re; x = float(g.x(r)); Om = float(g.V(r)) / r; Q = float(g.q_e(r))
                _, o = instep(sh, r, 16)
                print(f'  {foot:9s} {n:7s} {f:3.1f}  {x:6.2f}   {np.sqrt(Q*x)/Om:5.2f}  {np.sqrt(Q*x*(2+x))/Om:5.2f}      {sum(q[2].real for q in o)/sum(q[1] for q in o):7.3f}                  {o[0][4][1].real:7.3f}  {o[1][4][2].real:7.3f}     {1-float(g.gN(r)/g.g(r)):.2f}', flush=True)

elif what == 'orbits':
    sys.argv = ['x']
    from sh_galaxy import Galaxy
    from sh_shells import Shells, path, drive_all, halo_power
    print('charge\'s friction over a cold halo\'s, after the switch-on, orbits 1 to 10; mean of farthest and nearest point 1.9 kpc, galaxy A')
    for foot in ('canonical', 'alt'):
        g = Galaxy('A', foot); sh = Shells(g, 130); tab = {l: sh.modes(l)[:2] for l in range(1, 17)}; out = []
        for q in (1.0, 1.1, 1.25, 1.5, 3.0):
            ra = 2 * 1.9 * q / (1 + q); rp = ra / q
            t, r, ph, T = path(g, ra, rp, 11, 300)
            e = sum(drive_all(sh, t, r, ph, T, 16, table=tab).values()); k = t >= T
            Ph, _ = halo_power(g, r[:-1], ph[:-1], t[:-1], np.log(16))
            out.append(f'{q}: {np.polyfit(t[k], e[k], 1)[0] / Ph:.2f}')
        print(' ', foot, '  '.join(out), flush=True)

elif what == 'elements':
    from sh_galaxy import Galaxy, G
    from sh_local_functions import Bfun
    M, r0, eps = 1e6, 1.9, float(sys.argv[2]) if len(sys.argv) > 2 else 0.05
    norb = 8
    for foot in ('canonical',):
        g = Galaxy('A', foot); V = float(g.V(r0)); Om = V / r0; T = 2 * np.pi / Om
        rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 5); n = 12000
        b1, b2 = 0.3 * eps, 0.8                          # distance from the path, even in ln b
        b = b1 * (b2 / b1) ** ((np.arange(n) + rng.random(n)) / n); psi = 2 * np.pi * rng.random(n); az = 2 * np.pi * rng.random(n)
        q, z = r0 + b * np.cos(psi), b * np.sin(psi)
        r = np.hypot(q, z)
        wt = 2 * np.pi * q * 2 * np.pi * b ** 2 * np.log(b2 / b1) / n * g.rho_e(r)
        x = g.x(r); w2 = g.q_e(r) * x * (1 + (1 + x) / 3)          # mean over directions of M - 1
        X0 = np.stack([q * np.cos(az), q * np.sin(az), z]); X = X0.copy(); U = np.zeros_like(X)
        dt = 0.12 * eps / V; ns = int(norb * T / dt); dt = norb * T / ns
        E = []; tt = []
        def acc(X, t):
            a = np.sin(0.5 * np.pi * min(t / T, 1)) ** 2 * G * M
            dx = r0 * np.cos(Om * t) - X[0]; dy = r0 * np.sin(Om * t) - X[1]; dz = -X[2]
            f = a / (dx * dx + dy * dy + dz * dz + eps * eps) ** 1.5
            return np.stack([f * dx, f * dy, f * dz]) - w2 * (X - X0)
        A = acc(X, 0)
        for i in range(ns):
            U += 0.5 * dt * A; X += dt * U; A = acc(X, (i + 1) * dt); U += 0.5 * dt * A
            if i % 50 == 0:
                E.append(np.sum(wt * 0.5 * (np.sum(U * U, 0) + w2 * np.sum((X - X0) ** 2, 0)))); tt.append((i + 1) * dt)
        E, tt = np.array(E), np.array(tt); k = tt > T
        P = np.polyfit(tt[k], E[k], 1)[0]
        P1 = np.polyfit(tt[k & (tt < 3 * T)], E[k & (tt < 3 * T)], 1)[0]
        s = float(g.sigma(r0)); base = 4 * np.pi * G ** 2 * M ** 2 * float(g.rho_e(r0)) / V
        lnL = np.log(r0 / np.hypot(G * M / (V ** 2 + 2 * s ** 2), eps))
        print(f' {foot} A 1.9 kpc, 1e6 Msun, blur {eps*1e3:.0f} pc, {n} elements within 0.8 kpc of the path, {ns} steps: friction over a cold halo\'s (formula, same blur): orbits 1 to {norb} {P/(base*lnL*Bfun(V/np.sqrt(2)/s)):.2f}, orbits 1 to 3 {P1/(base*lnL*Bfun(V/np.sqrt(2)/s)):.2f}')

elif what == 'ssc1':
    S1 = os.path.join(os.path.dirname(UP), 'SSC1_sinking_star_clusters')
    os.environ.setdefault('SSC1_CACHE', sys.argv[2])
    sys.path.insert(0, S1)
    import json
    import ssc1_pool
    from ssc1_compare import table, pval, SS
    d = json.load(open(os.path.join(S1, 'ssc1_data.json'))); B = d['bins']; y = np.log([b[3] / 1.9 for b in B]); rng = np.random.default_rng(8)
    for f in sys.argv[3:]:
        O = ssc1_pool.pool('S', 'canonical', 'ln' + f)
        P = {s: {k: np.asarray(v, dtype=np.float32) for k, v in o.items()} for s, o in O.items()}
        p = pval(table(P, [tuple(b[:3]) for b in B], 26.5, rng), y)
        su = P[p[2]]['sunk']
        print(f' S, friction x {f}: bins p {p[0]:.4f} chi2 {p[3]:.1f} (s {p[2]}), -2lnL {p[1]:.1f}; mass sunk within 0.1 kpc: median {np.median(su):.1e}, share of runs above 3e6 Msun {np.mean(su > 3e6):.2f}', flush=True)
