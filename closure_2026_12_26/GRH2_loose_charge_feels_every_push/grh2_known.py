"""GRH2 known answers (FROZEN_CRITERIA.md section 4). python3 -B grh2_known.py -> grh2_known.out"""
import os, re, subprocess, sys, ctypes as C, numpy as np; from multiprocessing.pool import ThreadPool; import grh2_build as B
E_ = B.EXT; GAL = E_ + '/gal'; LAW = 'k=500 q=.15 wb=900'; A0 = dict(canonical='a0=9.3603e-11', alt='a0=1.1312e-10'); bad = 0; out = []
def sh(a): return subprocess.run(['nice', '-n', '10', GAL] + a.split(), capture_output=True, text=True).stdout.strip()
def say(c, x): global bad; bad += not c; out.append(('PASS  ' if c else 'FAIL  ') + x); print(out[-1], flush=True)
ST = {tuple(x.split('|')[1:4]): x.split('|')[4].strip() for x in open(os.path.join(E_, '..', 'gwp14b', 'gal_vote.txt'))}
S1 = (('canonical', '1e10', '7', 'rat=60 aa=0.5 tg=3 tau=1.5'), ('alt', '1e9', '3', 'rat=20 aa=1 tg=1.5 tau=0.3'))
j1 = [f'{LAW} {A0[f]} mb={m} n=6000 {z} kin=1 b=0 rest=0' for f, m, i, z in S1]; j3 = [f'test=9 mb={m} n=6000 kin=1 tend=5 {LAW} {A0[f]}' for f in A0 for m in ('1e10', '1e11')]
C2 = [(f, x) for f in A0 for x in ('k=500 wb=900', 'k=2000 wb=900', 'k=500 wb=250', 'k=500 wb=250 seed=2')]; j2 = [f'test=6 cm=1e12 rb=200 tend=8 n=3000 eps=.5 ad=.03 kin=1 q=.15 {A0[f]} {x}' for f, x in C2]
j6 = [f'mb=6.6e10 n=4000 kin=1 conv=0 {LAW} {A0[f]} rat=60 aa=1 tg=3 tau=1.5' for f in A0]; j4 = [f'test=9 mb=1e11 n=4000 kin=1 mix=1 {A0[f]}' for f in A0]
with ThreadPool(6) as p: R = p.map(sh, j1 + j3 + j2 + j6 + j4)
strip = lambda s: re.sub(r'calm=\S+ ', '', re.sub(' (m2|hist)=.*', '', s))
for (f, m, i, z), b in zip(S1, R[:2]): same = strip(ST[f, m, i]) == strip(b); say(same, f"1. b = 0, GWP14B's stored voting run {f} {m} Msun history {i}: every number of the line {'the same' if same else 'NOT the same'}, with {re.search('calm=([^ ]+)', b)[1]} of the charge inside R settled (that share is the one number left out)")
for (f, x), s in zip(C2, R[6:14]): v = float(re.search(r'stray (\S+)', s)[1]); say(v < .01, f"2. lone ball of loose charge, {f} {x}: stray {v:.5f}; {s[s.index('soft'):].replace('calm', 'settled')}")
for a, s in zip(j3, R[2:6]): w = float(re.search(r'depth (\S+)', s)[1]); d = float(re.search(r'worst (\S+)', s)[1]); say(abs(d) < .05 and abs(w - 1) < .03, f"3. a law halo at rest, {a.split()[1]} {a.split()[-1]}: worst miss after 5 Gyr {d:+.4f} dex; depth of its wall {w:.4f} of 3 (G a0 N)^(1/2)")
trap = lambda y, x: float((.5 * (y[1:] + y[:-1]) * np.diff(x)).sum())
# 4. slope, worked out apart. E from its inverse D = sl E + max(D0, E/(1 + E)), U = integral of E dD
def tables(D0, sl):
    De = lambda e: sl * e + np.maximum(D0, e / (1 + e))
    def E(D):                                                    # by halving, no formula shared with the program
        D = np.asarray(D, float); a, b = np.zeros_like(D), np.full_like(D, (np.max(D) + 1) / sl)
        for _ in range(110): c = .5 * (a + b); hi = De(c) > D; b = np.where(hi, c, b); a = np.where(hi, a, c)
        return np.where(D <= D0, 0, .5 * (a + b))
    E0 = D0 / (1 - D0)
    def U(D): e = E(D); return e * D - .5 * sl * e * e - np.where(e < E0, D0 * e, D0 * E0 + (e - E0) - np.log((1 + e) / (1 + E0)))
    return E, U
S_ = lambda D, D0: (lambda t: t * t * (3 - 2 * t))(np.clip(2 * D / D0 - 1, 0, 1)); G = 4.49852e-6
for f, s in zip(A0, R[16:18]):
    h, *L = s.split('\n'); a0, D0, b, sl, e2 = (float(re.search(k + r' (\S+)', h)[1]) for k in ('a0', 'D0', ' b', 'sl', 'e2')); r, m, q, ee = np.array([[float(x) for x in l.split()] for l in L]).T; E, U = tables(D0, sl); worst = {}
    Ma, Mk = np.cumsum(m) - m, np.cumsum(m * (q == 1)) - m * (q == 1)
    Ma += .5 * m; Mk += .5 * m * (q == 1)                        # one more bit, a hundredth as heavy, laid on top of bit i (DEPARTURES D1)
    for k in (1, -1):
        w = 0
        for i in np.where(q == k)[0][5::97]:
            dm = .01 * m[i]; x = np.linspace(r[i] - 1e-4 * r[i], r[i] + 1e-4 * r[i], 41); D = lambda M: G * M / (a0 * (x * x + e2)); g = U(D(Ma[i] - .5 * dm)) - U(D(Ma[i] + .5 * dm)) - ((b * (S_(D(Mk[i] - .5 * dm), D0) - S_(D(Mk[i] + .5 * dm), D0))) if k == 1 else 0)
            F = a0 * a0 / G * trap((x * x + e2) * g, x) / (x[-1] - x[0]) / dm; w = max(w, abs(-F - ee[i]) / a0 / max(abs(ee[i]) / a0, .05))
        worst[k] = w
    say(max(worst.values()) < 1e-3, f"4. {f}: push in the program against the slope of F worked out apart, 1e11 Msun, a third of the charge loose, largest miss: settled {worst[1]:.1e}, loose {worst[-1]:.1e}")
# 5. three dimensions: a big settled halo, a small one outside it, loose charge; a box of n^3, all by Fourier sums
n = 96; k1 = np.fft.fftfreq(n, 1 / n) * 2 * np.pi; K = np.stack(np.meshgrid(k1, k1, k1, indexing='ij')); K[:, n // 2] = 0; K[:, :, n // 2] = 0; K[:, :, :, n // 2] = 0; K2 = (K ** 2).sum(0); Z = K2 == 0; K2[Z] = 1; ft, it = np.fft.fftn, lambda x: np.fft.ifftn(x).real; g = np.arange(n) / n; X = np.stack(np.meshgrid(g, g, g, indexing='ij'))
def blob(c, w, M): d = X - np.array(c)[:, None, None, None]; d -= np.round(d); z = np.exp(-.5 * (d ** 2).sum(0) / w ** 2); return M * z / z.mean()
def pull(rho): p = -4 * np.pi * ft(rho) / K2; p[Z] = 0; return np.stack([it(1j * K[i] * p) for i in range(3)])       # units G = a0 = 1
D0, sl, b = .08 / 1.08, .003, .0752; E, U = tables(D0, sl); nm = lambda v: np.sqrt((v ** 2).sum(0))
def y_of(rho, wall): v = pull(rho); D = nm(v) + 1e-30; s = -b * (lambda t: np.where((t > 0) & (t < 1), 12 * t * (1 - t) / D0, 0))(2 * D / D0 - 1) if wall else E(D); d = sum(1j * K[i] * ft(s * v[i] / D) for i in range(3)); p = d / K2; p[Z] = 0; return p     # y = -lap^-1 div(s n), as Fourier sums
def F(r0, r1, r2): return (U(nm(pull(r0))) + sum(U(nm(pull(r0 + x))) - U(nm(pull(r0))) - b * S_(nm(pull(x)), D0) for x in (r1, r2))).mean() / (4 * np.pi)
c1, c2 = (.35, .5, .5), (.75, .55, .5); w1, w2 = .06, .035; M1, M2, M0 = .01, .0008, .002; r0, r1, r2 = blob((.42, .47, .52), .13, M0), blob(c1, w1, M1), blob(c2, w2, M2); push = lambda rho, y: np.array([-(rho * it(1j * K[i] * y)).mean() for i in range(3)])
yk = y_of(r0 + r2, 0) + y_of(r2, 1); h2 = push(r2, yk); d = 1e-4; slope2 = lambda big: np.array([-(F(r0, big, blob(np.array(c2) + d * u, w2, M2)) - F(r0, big, blob(np.array(c2) - d * u, w2, M2))) / 2 / d for u in np.eye(3)]); fd, fd0 = slope2(r1), slope2(0 * r1)
y0 = y_of(r0 + r1, 0) + y_of(r0 + r2, 0) - y_of(r0, 0); h0 = push(r0, y0); c0 = np.array((.42, .47, .52)); f0 = np.array([-(F(blob(c0 + d * u, .13, M0), r1, r2) - F(blob(c0 - d * u, .13, M0), r1, r2)) / 2 / d for u in np.eye(3)])
shared = push(r2, y_of(r0 + r1 + r2, 0)); host = push(r2, y_of(r2, 0)); only = push(r2, y_of(r2, 0) + y_of(r2, 1)); sc = np.abs(shared).max()
say(np.abs(h2 - fd).max() < 3e-3 * sc and np.abs(h0 - f0).max() < 3e-3 * np.abs(f0).max(), f"5. in three dimensions, small halo beside a big one, loose charge around both: push against the slope of F, small halo {np.abs(h2 - fd).max() / sc:.1e} of the old shared push on it, loose charge {np.abs(h0 - f0).max() / np.abs(f0).max():.1e} of its own")
say(np.abs(fd - fd0).max() < 1e-6 * sc, f"5. push on the small halo from the big one's settled charge, slope of F with the big one there less without it: {np.abs(fd - fd0).max() / sc:.1e} of the old shared push {np.array2string(shared / sc, precision=3)}")
out.append(f"      beside, no line: push of the small halo on itself, zero but for the grid, {np.abs(only).max() / sc:.1e} at {n}^3; whole push on it with a fifth as much loose charge about {np.abs(h2).max() / sc:.4f}"); print(out[-1])
for f, s in zip(A0, R[14:16]): v = [float(x) for x in re.search(r'sat=(\S+)', s)[1].split(',')]; say(min(v) > .999, f"6. sabotage, nothing ever settles (the old shared push), {f}: share of the host's push on a satellite {min(v):.3f} to {max(v):.3f}, so the satellites' line of 0.10 refuses it")
sys.path.insert(0, B.OLD); import model as M; a = np.load(B.OLD + '/../../_external_data/gwp14b/cl_vote_XCOP_canonical_0.4.npz'); M.lib = C.CDLL(E_ + '/shell.so'); M.lib.grh_set.argtypes = [C.c_double] + [C.c_int] * 3; M.lib.grh_set(0., 0, 1, 0); c = M.cluster('XCOP', 'canonical', .4, **{**M.SETTING, 'law': 3}); x = float(np.abs(c[0] / a['K'] - 1).max()); say(x < 1e-9, f"1. b = 0 in the cluster program, X-COP like, canonical, history 0.4: largest difference of the cold pull from GWP14B's stored run {x:.1e}")
out.append(f'KNOWN ANSWERS: {bad} FAIL'); print(out[-1]); open(B.HERE + '/grh2_known.out', 'w').write('\n'.join(out + ['GRH2; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled']) + '\n')
