"""Known answers, before the reading. Prints cross shear, random against random, planted skies; never the lenses' tangential signal."""
import sys
from measure import *
AL = np.load(BIG+'sum_lens.npy'); H = np.load(BIG+'sum_rand_usable.npy'); AR = H.sum(0)
full = draws('full', np.ones(N, bool))
T0 = table(); print('1/Sigma_c x 1e4 at z=0.1,0.2,0.3 north', np.round(1e4*T0[0][:, [24, 64, 104]], 3).tolist(), 'south', np.round(1e4*T0[1][:, [24, 64, 104]], 3).tolist())
m = M(AL, AR); C, Hh = m.factors(m.groups(full)); np.set_printoptions(precision=3, suppress=True, linewidth=160)
print('C/H by group (light blue, light red, middle blue, ...), bins down, rings across'); print((C/Hh)[0]); print('H', Hh[0].ravel())
def chi2(m, name):
    A, p = m.amp(full, True)
    for g in (6, 7, 8):
        y, t, v = p[g]; print(name, 'class', g-6, 'chi2 of 7', round(float((y[0]**2/v).sum()), 1), 'amplitude', round(A[0, g], 3), '+-', round(float((t[0]**2/v).sum()**-.5), 3))
# the cross shear is shown only through component 1
chi2(M(AL, AR, comp=1, repair=False), 'cross shear, no repair'); chi2(M(AL, AR, comp=1), 'cross shear, repaired')
R = H[0].copy(); mm = M(R, H[1], nr=30); A, p = M(R, H[1], nr=30, repair=False).amp(full, True)
for g in (6, 7, 8): print('random half 1 less half 2, class', g-6, 'amplitude', round(A[0, g]/1, 4), 'chi2', round(float((p[g][0][0]**2/(2*p[g][2])).sum()), 1))
# planted skies
S = sources(); l = lib(); rng = np.random.default_rng(55); b = np.asarray(S['bin']); reg = south(np.asarray(S['ra'])); n = len(b); cs = np.zeros(n, np.float32)
for r in (0, 1):
    for k in range(4):
        q = np.flatnonzero((b == k) & (reg == r)); cd = np.cumsum(fine(r, k)); cs[q] = chi(np.interp(rng.random(len(q)), cd, FZ+.0025))
u = rng.random(n, dtype=np.float32); K = FAC*DA(L['z']); cl = chi(L['z'])
rd = np.load(BIG+'rand_usable.npz')
for name, keep in (('A: no extra sources', np.ones((N, 4, NR))), ('B: extra sources without shear', np.minimum(1, (Hh/C)[0][GR]))):
    g1 = np.zeros(n, np.float32); g2 = np.zeros(n, np.float32); a = [C_(L['ra']), C_(L['dec']), C_(kpcdeg(L['z'])), C_(TI), C_(keep)]
    l.plant(ctypes.c_long(N), P(a[0]), P(a[1]), P(a[2]), NR, P(EDGE), P(S['start']), P(S['ra']), P(S['dec']), P(cs), P(u), P(S['bin']), P(cl), P(K), P(a[3]), P(a[4]), P(g1), P(g2))
    pl = sums(S, L['ra'], L['dec'], L['z'], np.arange(N), N, (g1, g2)); pr = sums(S, rd['ra'].ravel(), rd['dec'].ravel(), np.repeat(L['z'], 60), np.repeat(np.arange(N), 60), N, (g1, g2))
    for rep in ((False,) if name[0] == 'A' else (False, True)):
        for bn in ((0, 1, 2, 3), (0, 1), (2, 3)):
            x = M(pl, pr, repair=rep, bins=bn); x.var = M(AL, AR, bins=bn).var; print('planted', name, '; repair', rep, 'bins', [k+1 for k in bn], x.amp(full)[0])
