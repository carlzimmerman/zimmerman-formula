"""Do gas discs inside clusters turn slower, as they should if their settled zone is gone? (LINE_DISCS.md). python3 discs.py forecast | read <canonical|alt>
Discs, misses of speed and the fit: OPD1 and SUR1, unchanged. Clusters: DHC1's list, from positions and redshifts alone."""
import os, sys, pathlib
import numpy as np
H = pathlib.Path(__file__).resolve().parent; R0 = H.parents[5]; D = R0 / 'closure_2026_12_24' / 'OPD1_outside_pull_on_discs'; mine = sys.argv[1:]; sys.argv = ['x']; sys.path.insert(0, str(D)); os.chdir(D); import opd1_lib as O; os.chdir(H)
C = 299792.458; A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}; LM = np.array([9.5, 10., 10.5, 11., 11.5, 12.]); KZ = R0 / '_external_data' / 'kick_zones'
xyz = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
c = np.load(R0 / '_external_data' / 'dhc1' / 'clusters_merged.npy'); c = c[(c[:, 3] >= 500) & (c[:, 5] >= 30)]; P = xyz(c[:, 0], c[:, 1])
def place(q):
    """distance on the sky over r200 and speed over the cluster's spread, for the nearest cluster within 2 spreads; and for the nearest within 3"""
    p = np.arccos(np.clip(q.u @ P.T, -1, 1)) * (C * c[:, 2] / 70 / (1 + c[:, 2])) / c[:, 4]; v = np.abs(q.d.cz.values[:, None] - C * c[:, 2]) / (1 + c[:, 2]) / c[:, 3]; return np.where(v < 2, p, 99).min(1), np.where(v < 3, p, 99).min(1)
def forecast(f):
    """change of log line width on a grid of stars and hydrogen when the zone is lost, by how much cold matter has come back"""
    z = np.load(KZ / f'refill_{f}.npz'); g = np.load(KZ / f'gal_{f}.npz'); a = A0[f] / O.A0C; out = {}
    for lab, get in [('lost, nothing back', lambda x: 0 * z['r'])] + [(f'lost {t0:g} to {t1:g} Gyr ago', lambda x, t0=t0, t1=t1: z[f'{x:g} c'][(z[f'{x:g} t'] > t0) & (z[f'{x:g} t'] < t1)].mean(0)) for t0, t1 in ((.5, 1.5), (1.5, 2.5), (2.5, 4.))] + [('never had the law', lambda x: g[f'{x:g} 0'][1])]:
        o = np.zeros((len(O.LS), len(O.LH)))
        for i, s in enumerate(O.LS):
            for j, h in enumerate(O.LH):
                R, w, y = O.curve(s, h); mb = 10**s + 1.33 * 10**h; lm = np.clip(np.log10(mb), 9.5, 12); k = min(np.searchsorted(LM, lm, 'right') - 1, 4); t = (lm - LM[k]) / (LM[k + 1] - LM[k]); m = lambda x: np.interp(np.log(R), np.log(z['r']), get(x) / 10**x, left=0); cold = ((1 - t) * m(LM[k]) + t * m(LM[k + 1])) * mb; gc = O.KP * cold / R**2 / O.AK
                law = y / 2 + np.sqrt(y * y / 4 + a * y); V = lambda g_: np.sqrt(g_ * O.AK * R); o[i, j] = np.log10(O.width(R, w, V(y + gc), .2) / O.width(R, w, V(law), .2))
        out[lab] = o
    return out
def on(o, q):
    from scipy.interpolate import RegularGridInterpolator as RI
    k = lambda v, a: np.clip(v, a[0], a[-1]); return RI((O.LS, O.LH), o)(np.c_[k(q.d.lms.values, O.LS), k(q.d.lmhi.values, O.LH)])
if __name__ == '__main__':
    J = np.concatenate
    for f in A0 if mine[0] == 'forecast' else mine[1:]:
        Q = O.ready(f); F = forecast(f)
        for q in Q: q.p2, q.p3 = place(q); q.ins = q.p2 < 1; q.far = q.p3 > 4
        mean = {k: J([on(o, q)[q.ins] for q in Q]).mean() for k, o in F.items()}; plain = .75 * mean['lost 1.5 to 2.5 Gyr ago']; kind = .5 * max(v for k, v in mean.items() if k.startswith('lost ')); print(f'== {f}: {sum(q.ins.sum() for q in Q)} discs inside, {sum(q.far.sum() for q in Q)} far from any cluster. Forecast, change of log width: ' + '; '.join(f'{k} {v:+.3f}' for k, v in mean.items()) + f'. PLAIN {plain:+.3f}, KIND {kind:+.3f}', flush=True)
        if mine[0] == 'forecast': continue
        def one(Q, ins, far, held=False, tag=''):
            use = lambda q: ins(q) | far(q); reg = lambda q: [ins(q) / q.S] + ([q.y] if held else []); n = sum(ins(q).sum() for q in Q)
            j = O.Joint(Q, reg, use); r = np.random.default_rng(5); s = [j.cubes(40.)[0], j.cubes(80., seed=4)[0], np.std([O.Joint(Q, reg, use, e=[O.dealt(q, r) for q in Q]).b[0] for _ in range(20)])]; e = np.hypot(max(s), .02); b = j.b[0]
            word = 'RULED OUT' if (b - kind) / e > 3 else 'SEEN' if b / e < -3 and b > plain - 2 * e else 'CANNOT TELL'; print(f'   {tag:46s} {n:5d} {b:+.4f} +- {max(s):.4f}, in all {e:.4f}; above the kind forecast by {(b - kind) / e:.1f}, above the plain by {(b - plain) / e:.1f} errors: {word}', flush=True); return b
        ins, far = (lambda q: q.ins), (lambda q: q.far); one(Q, ins, far, tag='MAIN: inside 1 r200 and 2 spreads'); pl = [np.where(q.ins, on(F['lost 1.5 to 2.5 Gyr ago'], q), 0) for q in Q]
        e0 = [q.P.e for q in Q]; use = lambda q: q.ins | q.far; reg = lambda q: [q.ins / q.S]; b0 = O.Joint(Q, reg, use, e=e0).b[0]; b1 = O.Joint(Q, reg, use, e=[a + b for a, b in zip(e0, pl)]).b[0]; print(f'   known answer: a planted loss of {mean["lost 1.5 to 2.5 Gyr ago"]:+.3f} comes back as {b1 - b0:+.3f}')
        one(Q, ins, far, True, 'crowding held'); one(Q, lambda q: q.p2 < .5, far, tag='inside half of r200'); one(Q, lambda q: (q.p2 > 1) & (q.p2 < 2), far, tag='1 to 2 r200'); one(Q, lambda q: q.ins & (q.d.lms.values > 9.5), lambda q: q.far & (q.d.lms.values > 9.5), tag='stars above 10^9.5'); one(Q, lambda q: q.ins & (q.d.lms.values <= 9.5), lambda q: q.far & (q.d.lms.values <= 9.5), tag='stars below 10^9.5')
        N = [q for q in Q if not q.tag.startswith('old')]; one(N, ins, far, tag='new sets only'); one([q for q in Q if q.tag.startswith('old')], ins, far, tag='old sets only')
        W = O.ready(f, how='W50')
        for q in W: q.p2, q.p3 = place(q); q.ins = q.p2 < 1; q.far = q.p3 > 4
        one(W, ins, far, tag='width at half height')
