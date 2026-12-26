"""Second program for LINE_SETTLED.md: ../second.py (fixed radii, clock flows past, own solver) with the second switch added; shares no code with settled.c or ../two.c. The light by ../light/second_light.py's own projection. python3 -W ignore second_settled.py sums | runs | read | many (after the reading: the same at six times from z = 0.35 to 0.1, because the zone's edge breathes) | readmany; add the word mended to sums, runs or read for the two repairs (stays settled, cold pull counted first)"""
import math, pathlib, sys
from multiprocessing import Pool
import numpy as np
H = pathlib.Path(__file__).resolve().parent; STORE = H.parents[3] / '_external_data' / 'one_pull_settled'; WORD = sys.argv[1] if len(sys.argv) > 1 else ''; MANY = WORD == 'many'; MEND = 'mended' in sys.argv; ZM = (.35, .3, .25, .2, .15, .1)
def source():
    s = (H.parent / 'second.py').read_text()
    def R(a, b, n=1):
        nonlocal s
        assert s.count(a) == n, (s.count(a), a); s = s.replace(a, b)
    # q lives on the fixed radii: matter averages 200 times today's mean inside r, and the clock rests there. The relation P = q a0 A/(q a0 + |A|) is solved with A as a function of P through q a0; where q is off the floor is 1e-4 a0
    R('A = 0 * r; Kp = None;', 'A = 0 * r; Kp = None; q2 = 0 * r; aq = np.full(nr, 1e-4 * a0); TR = [];')
    R('sc = (S[1:] + S[:-1]) / 2 * counted\n', 'sc = (S[1:] + S[:-1]) / 2 * q2\n'); R('sc = (S[1:] + S[:-1]) / 2 * counted; st', 'sc = (S[1:] + S[:-1]) / 2 * q2; st')
    R('np.clip(Fs, -.5 * a0 * r2, .5 * a0 * r2)', 'np.clip(Fs, -.5 * aq * r2, .5 * aq * r2)'); R('(A * gc)[1:] + (A * gc)[:-1]', '(A * q2 * gc)[1:] + (A * q2 * gc)[:-1]')
    # own solver: A follows from the clock's step itself, A = (w - vs)/dt + X(w), and what is solved is q a0 A/(q a0 + |A|) = X(w) + q s g_c. Nothing can leave its range, however weak the law (my first form, P/(1 - |P|/q a0), returned steps that had not settled, and the resting phase filled the web)
    a, b = s.index('        def solve(w):'), s.index('        out = solve(v.copy()) or'); s = s[:a] + """        def solve(w):
            def ev(w):
                K = np.append(np.diff(np.append(0, r2 * w)) / dv, Hb); Xn = (Fs + dt * qF * np.diff(st * K)) / r2; A_ = (w - vs) / dt + Xn; return K, Xn, A_, dt * (aq * A_ / (aq + np.abs(A_)) - Xn - sc * gc)
            K, Xn, A_, res = ev(w)
            def step(c):
                p = (1 - c) * dt * dt * qF / r2; J = np.zeros((3, nr)); J[1] = c + p * (np.append(st[1:-1] / dv[1:], 0) * r2 + st[:-1] / dv * r2); J[0, 1:] = -p[:-1] * st[1:-1] / dv[1:] * r2[1:]; J[2, :-1] = -p[1:] * st[1:-1] / dv[1:] * r2[:-1]; return -solve_banded((1, 1), J, res)
            for it in range(300):
                c = aq / (aq + np.abs(A_)); d = step(np.maximum(c * c, 1e-9)); q = ev(w + d); full = np.abs(q[3]).sum() < .5 * np.abs(res).sum() or np.abs(d).max() < 1e-4
                if not full: d = step(c); q = ev(w + d)      # the law's strength held at its last value: slow but never runs off
                w = w + d; K, Xn, A_, res = q
                if np.abs(d).max() < 1e-4 and full: return w, K, Xn, A_
            return None
""" + s[b:]
    R('        Kp = K; ip =', '''        dens = (gb + gc) * r2 / g_ / (4 * pi / 3 * r**3) / rho; up2 = (S[1:] > .5) & (dens > np.where(q2 < .5, 1.1, .9) * 200); q2 = q2 + (up2 - q2) * (1 - np.exp(-dt * GYR / .02)); q2[q2 < 1e-9] = 0; aq = a0 * np.maximum(q2, 1e-4); k2 = np.nonzero(q2 < .5)[0]; TR.append((t * GYR, r[max(k2[0] - 1, 0)] if len(k2) else r[-1], np.interp(100., r, gb + gc + X) / law(np.interp(100., r, gb), a0), ((gb + gc + X) / np.maximum(law(gb, a0), gb + gc))[(r > 10) & (r < 1000)].max(), int(((q2 < .5) & (r < (r[q2 > .5].max() if (q2 > .5).any() else 0))).sum())))
        Kp = K; ip =''')
    R('rows[z] = (', 'KEEP.append((z, r.copy(), gb.copy(), gc.copy(), q2.copy(), X.copy())); rows[z] = ('); R('ac = np.array(acc);', 'TRACK.extend(TR); ac = np.array(acc);')
    if MEND: R('* q2\n', '* np.minimum(1, 2 * q2)\n'); R('* q2; st', '* np.minimum(1, 2 * q2); st'); R('np.maximum(q2, 1e-4)', 'np.maximum(2 * q2 - 1, 1e-4)'); R('(dens > np.where(q2 < .5, 1.1, .9) * 200)', '((dens > 220) | (q2 > .5))')      # the two repairs
    if MANY: R('zs = (5., 3., 2., 1., .5, .2, 0.)', 'zs = (5., 3., 2., 1., .5, .35, .3, .25, .2, .15, .1, 0.)')
    return s
def one(j):
    f, lm, sh, zc, nr = j; av, sys.argv = sys.argv, ['x']; ns = {'__name__': 'x', 'KEEP': [], 'TRACK': []}; exec(compile(source(), 'second', 'exec'), ns); sys.argv = av; o = ns['collapse']((f, 10**lm, sh, 10., .1, 1, zc, 160, 500, nr)); return j, o, ns['KEEP'], ns['TRACK']
edge = lambda r, q: (lambda k: r[max(k[0] - 1, 0)] if len(k) else r[-1])(np.nonzero(q < .5)[0])
if __name__ == "__main__" and WORD == "sums":
    with Pool(6) as p:
        for j, o, K, Tq in p.imap(one, [(f, m, s, 2., 160) for m, s in ((11., 5.41), (10., 5.41), (11., 29.)) for f in ('canonical', 'alt')]):
            if o[1] is None: print(j, f'STOPS at {o[2]:.2f} Gyr', flush=True); continue
            _, m, sd, tb = o[1]; late = [t for t in Tq if t[0] > 8.6]; h = [t[0] for t in Tq if t[4] > 3 and t[0] > 3]; low = [t for t in Tq if t[2] < .5 and t[0] > 3]
            print(f'{j[0]}, 1e{j[1]:.0f} Msun, cold {j[2]:g} [{j[4]} radii, {o[3]} steps, {o[4]} poor, {o[5]:.0f} s]: pull over the law\'s from z = 0.5 on, 30, 100, 300 kpc: ' + ', '.join(f'{a:.2f} +- {b:.2f}' for a, b in zip(m[:3], sd[:3])) + '; zone ends, z = 2, 1, .5, .2, 0: ' + ', '.join(f'{edge(k[1], k[4]):.0f}' for k in K if k[0] <= 2) + (f'; pull at 100 kpc under half the law\'s from {low[0][0]:.1f} to {low[-1][0]:.1f} Gyr, least {min(t[2] for t in low):.2f}' if low else '') + f'; from z = 0.5 on the pull is at most {max(t[3] for t in late):.2f} times the larger of the two' + (f'; holes in the zone seen from {h[0]:.1f} to {h[-1]:.1f} Gyr, {100 * len(h) / sum(t[0] > 3 for t in Tq):.0f} per cent of the time' if h else '; no holes'), flush=True)
LM = np.arange(9., 12.01, .25)
if __name__ == '__main__' and WORD in ('runs', 'many'):
    J = [(f, float(m), s, float(np.interp(m, [9, 10, 11, 12], [2.5, 2, 2, 1.5])), 160) for f in A for s in (5.41, 29.) for m in LM] if (A := ('canonical', 'alt')) else 0; out = {}
    with Pool(8) as p:
        for j, o, K, _ in p.imap(one, J, chunksize=1):
            k = [x for x in K if x[0] == .2]
            if not k: print('no answer', j[:3], flush=True); continue
            for x in K:
                if x[0] == .2 or (MANY and x[0] in ZM): z, r, gb, gc, q, X = x; out[f'{j[0]} {j[2]:g} {j[1]:.2f}' + (f' z{z:g}' if MANY else '')] = np.column_stack([r, (gb + gc) * r * r / 4.30091e4, np.full(len(r), edge(r, q))])
    np.savez_compressed(STORE / ('second_many.npz' if MANY else 'second_mended.npz' if MEND else 'second_runs.npz'), **out)
    if MANY: print('canonical, 1e11, edges at z = .35 to .1, cold 5.41 and 29:', [[round(out[f'canonical {s:g} 11.00 z{z:g}'][0, 2]) for z in ZM] for s in (5.41, 29.)]); sys.exit()
    for s in (5.41, 29.): print(f'canonical, cold {s:g}: settled zone ends at z = 0.2, kpc: ' + ', '.join(f'{m:.2f}: {out[f"canonical {s:g} {m:.2f}"][0, 2]:.0f}' for m in LM if f'canonical {s:g} {m:.2f}' in out))
if __name__ == '__main__' and WORD in ('read', 'readmany'):
    t = (H.parent / 'light' / 'second_light.py').read_text(); a = "'one_pull_light' / 'second_runs.npz'); T"; assert t.count(a) == 1; t = t.replace(a, "'one_pull_settled' / 'second_runs.npz'); T"); __file__ = str(H.parent / 'light' / 'second_light.py'); sys.argv[1] = 'read'
    if MEND: t = t.replace("'second_runs.npz'); T", "'second_mended.npz'); T")
    if WORD == 'readmany':
        t = t.replace("'second_runs.npz'); T", "'second_many.npz'); T"); a = "U = np.array([light(10**(x - 10), a0, (q := D[f'{f} {sh:g} {x:.2f}'])[0, 2], q[:, 0], q[:, 1]) for x in LM])"; assert t.count(a) == 1; t = t.replace(a, "U = np.mean([[light(10**(x - 10), a0, (q := D[f'{f} {sh:g} {x:.2f} z{z:g}'])[0, 2], q[:, 0], q[:, 1]) for x in LM] for z in (.35, .3, .25, .2, .15, .1)], 0)")
    exec(compile(t, 'second_light', 'exec'))
