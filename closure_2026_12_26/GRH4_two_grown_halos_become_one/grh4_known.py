"""GRH4 known answers 1 to 3 (FROZEN_CRITERIA.md section 4); 4 is read by the grader, 5 by grh4_sat.py. python3 -B grh4_known.py -> grh4_known.out"""
import re, subprocess, numpy as np; from multiprocessing.pool import ThreadPool; import grh4_build as B
A0 = dict(canonical='9.3603e-11', alt='1.1312e-10'); bad = 0; out = []; LAW = 'kin=1 k=500 q=.15 wb=900 '
def sh(a): return subprocess.run(['nice', '-n', '10', B.EXT + '/gal'] + a.split(), capture_output=True, text=True).stdout.strip()
def say(c, x): global bad; bad += not c; out.append(('PASS  ' if c else 'FAIL  ') + x); print(out[-1], flush=True)
trap = lambda y, x: float((.5 * (y[1:] + y[:-1]) * np.diff(x)).sum()); G = 4.49852e-6; S_ = lambda D, D0: (lambda t: t * t * (3 - 2 * t))(np.clip(2 * D / D0 - 1, 0, 1))
def tables(D0, sl):
    De = lambda e: sl * e + np.maximum(D0, e / (1 + e))
    def E(D):                                                    # by halving, no formula shared with the program
        D = np.asarray(D, float); a, b = np.zeros_like(D), np.full_like(D, (np.max(D) + 1) / sl)
        for _ in range(110): c = .5 * (a + b); hi = De(c) > D; b = np.where(hi, c, b); a = np.where(hi, a, c)
        return np.where(D <= D0, 0, .5 * (a + b))
    E0 = D0 / (1 - D0)
    def U(D): e = E(D); return e * D - .5 * sl * e * e - np.where(e < E0, D0 * e, D0 * E0 + (e - E0) - np.log((1 + e) / (1 + E0)))
    return E, U
J = [(f, m, i) for f, m, i in (('canonical', '1e10', 9), ('alt', '1e11', 3))]; H = {9: 'rat=60 aa=1 tg=1.5 tau=0.3', 3: 'rat=20 aa=1 tg=1.5 tau=0.3'}; NN = {'1e10': 6000, '1e11': 12000}
L = [(f, m, x) for f in A0 for m in NN for x in (.5, .15)]
with ThreadPool(6) as p: R = p.map(sh, [f'{LAW} a0={A0[f]} mb={m} n={NN[m]} {H[i]}' for f, m, i in J] + [f'{LAW} a0={A0[f]} test=9 mb={m} n=6000 tend=5 tm=0 sh={x}' for f, m, x in L] + [f'{LAW} a0={A0[f]} test=9 mb=1e11 n=4000 tend=1 f4=1' for f in A0])
for (f, m, i), s in zip(J, R): t = open(B.B3.EXT + f'/runs/g_{f}_{m}_{i}_main.txt').read().strip(); s = re.sub(r' small=\S+ went=\S+ undone=\S+ small_by_half_Gyr=\S*', '', s); say(s == t, f'1. nothing marked, GRH3 stored run {f} {m} Msun history {i}: {"every number the same" if s == t else "NOT the same"}')
for (f, m, x), s in zip(L, R[2:]): e = float(re.search(r'strays (\S+)', s)[1]); w = float(re.search(r'worst (\S+)', s)[1]); say(e < .01 and abs(w) <= .1, f'2. law halo laid into two, {f} {m} Msun, share {x}: energy strays {e:.5f} of the binding, worst miss {w:+.4f} dex, small share left {re.search("left ([^;]+)", s)[1]}')
for f, s in zip(A0, R[2 + len(L):]):
    h, *l = s[s.index('FORCES'):].split('\n'); a0, D0, b, sl, e2 = (float(re.search(k + r' (\S+)', h)[1]) for k in ('a0', 'D0', ' b', 'sl', 'e2')); r, m, q, k, ee = np.array([[float(z) for z in y.split()] for y in l]).T; E, U = tables(D0, sl); kind = np.where(q == -1, 0, k).astype(int); C = [np.cumsum(m * (kind == j)) - .5 * m * (kind == j) for j in range(3)]; worst = {}
    for c in range(3):
        w = 0
        for i in np.where(kind == c)[0][5::61]:
            dm = .01 * m[i]; x = np.linspace(r[i] * (1 - 1e-4), r[i] * (1 + 1e-4), 41)
            def dens(sg): c0, c1, c2 = (C[j][i] + sg * dm / 2 * (j == c) for j in range(3)); D = lambda M: G * M / (a0 * (x * x + e2)); return U(D(c0 + c1)) + U(D(c0 + c2)) - U(D(c0)) - b * S_(D(c1), D0) - b * S_(D(c2), D0)
            P = a0 * a0 / G * trap((x * x + e2) * (dens(1) - dens(-1)), x) / (x[-1] - x[0]) / dm; w = max(w, abs(P - ee[i]) / a0 / max(abs(ee[i]) / a0, .05))
        worst[c] = w
    say(max(worst.values()) < 1e-3, f'3. {f}: push against the slope of F worked out apart, largest miss: loose {worst[0]:.1e}, halo 1 {worst[1]:.1e}, halo 2 {worst[2]:.1e}')
out.append(f'KNOWN ANSWERS: {bad} FAIL'); print(out[-1]); open(B.HERE + '/grh4_known.out', 'w').write('\n'.join(out + ['GRH4; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled']) + '\n')
