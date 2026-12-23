"""AFTER THE FACT: sky-dependent faults that could make or hide a dipole. One-number fits; errors as in the main run."""
from s_1_tools import *
rng = np.random.default_rng(91); d, M = load(); foot = 'canonical'; a0 = FOOT[foot]; n = d[['nx', 'ny', 'nz']].values
def D(P, *ex): return np.array([L10 * fit(P, cols('n' + k, *ex))[0][0] for k in CLAIM])
def free(P, *ex): return fit(P, cols('nx', 'ny', 'nz', *ex))[0][:3]
def say(t, P, *ex): f = free(P, *ex); print('%-58s Zhou %+.3f  Chang %+.3f  free %.3f dex l %3.0f b %+3.0f' % (t, *D(P, *ex), np.linalg.norm(f), *to_lb(f)), flush=True)
P = prepare(d, a0); m0 = D(P, 'y'); f0 = free(P, 'y'); say('main', P, 'y')
d['csc'] = 1 / np.sin(np.radians(np.maximum(d.b.abs(), 15))); say('1. dust: 1 / sin of the height over the plane held', prepare(d, a0), 'y', 'csc')
e = pd.read_csv(os.path.join(rfs.ROOT, '_external_data/kmp3/fresh.csv'), usecols=['ra', 'dec', 'ebv']).drop_duplicates(['ra', 'dec']); d['ebv'] = d[['ra', 'dec']].merge(e, how='left', on=['ra', 'dec']).ebv.values
q = prepare(d, a0, sets=SETS[:3]); say('1. fresh sets alone', q, 'y'); say('1. fresh sets, listed dust held', q, 'y', 'ebv')
for t, o in (('2. camera: south of dec 32.375 only', d.dec <= 32.375), ('2. camera: north only', d.dec > 32.375), ('3. northern spring sky (RA 100 to 280)', d.ra.between(100, 280)), ('3. autumn sky (the rest)', ~d.ra.between(100, 280))): say(t, prepare(d, a0, keep=o), 'y')
d['s1'], d['s2'] = np.sin(np.radians(d.dec)), np.sin(np.radians(d.dec)) ** 2; say('4. telescope height: sin dec and its square held', prepare(d, a0), 'y', 's2')
def star(p, k): return d.lms + k * (n @ p)
l0, h0, w0 = d.lms.copy(), d.lmhi.copy(), d.W20.copy(); need = []
for k, (p, D0) in CLAIM.items():
    i = list(CLAIM).index(k)
    d['lms'] = l0 + .05 * (n @ p); a = (D(prepare(d, a0), 'y') - m0)[i]; d['lms'] = l0
    d['lmhi'] = h0 + .05 * (n @ p); g = (D(prepare(d, a0), 'y') - m0)[i]; d['lmhi'] = h0
    d['W20'] = w0 * 10 ** (.01 * (n @ p)); w = (D(prepare(d, a0), 'y') - m0)[i]; d['W20'] = w0
    d['Dc'] = d.Dm * 10 ** (.01 * (n @ p)); r = (D(prepare(d, a0, Dcol='Dc'), 'y') - m0)[i]
    miss = D0 - m0[i]
    print('5. to hide %s (%.3f missing) a fault along it would have to be: star mass %+.2f dex, gas mass %+.2f, width %+.1f per cent, distance %+.1f per cent (one side; double for side to side)' % (
        k, miss, miss / a * .05, miss / g * .05, 100 * (10 ** (miss / w * .01) - 1), 100 * (10 ** (miss / r * .01) - 1)), flush=True)
for i, ax in enumerate(('RA 0', 'RA 90', 'the pole')):
    d['Dc'] = d.Dm * (1 + 50 * n[:, i] / (d.Dz * 70)); f = free(prepare(d, a0, Dcol='Dc'), 'y') - f0; print('6. 50 km/s of unknown flow towards %-8s moves the free parts by %s dex' % (ax, f.round(4)))
for k in CLAIM:
    p0 = CLAIM[k]; b = D(prepare(d, a0, plant=lambda p: p0[1] / L10 * p['S'] * p['q']['n' + k].values), 'y') - m0; print('7. %s claim planted in the real misses comes back as %.3f' % (k, b[list(CLAIM).index(k)]))
dv, Mv = load('map_bias.npz'); say('8. variant map', prepare(dv, a0), 'y')
# 9. what 150 discs show by chance when the direction is searched for
A = np.concatenate([rfs.off(p, p['f'][:, None] * np.c_[p['q'][['nx', 'ny', 'nz']].values, np.ones(len(p['f']))]) for p in P]); U = np.concatenate([p['u'] for p in P]); L = []
for _ in range(3000):
    o = rng.choice(len(U), 150, replace=False); L.append(L10 * np.linalg.norm(np.linalg.lstsq(A[o], U[o], rcond=None)[0][:3]))
print('9. any 150 of our discs, best direction searched: D middle %.2f, one in twenty above %.2f; share above 0.25: %.0f per cent, above 0.37: %.0f per cent' % (np.median(L), np.quantile(L, .95), 100 * np.mean(np.array(L) > .25), 100 * np.mean(np.array(L) > .37)))
ids, cn = np.unique(d.p20, return_counts=True); v = np.array([D(prepare(d, a0, keep=d.p20 != i), 'y') for i in ids[cn > 150]]); print('10. one 20 degree patch out: Zhou %.3f to %.3f, Chang %.3f to %.3f' % (v[:, 0].min(), v[:, 0].max(), v[:, 1].min(), v[:, 1].max()))
