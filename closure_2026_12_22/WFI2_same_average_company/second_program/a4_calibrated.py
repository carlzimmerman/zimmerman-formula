"""WFI2 addendum A4, second program, part 3 h6: first make the simulation's RED galaxies right, then ask about the blue ones.
The share d of companions eaten inside 150 kpc of red hosts is set, star-mass bin by star-mass bin, so that the simulated red
inner shares are those of the sky. Nothing is then free but the link and, for the law, N. Judged on 18 numbers: nine speed offsets,
nine inner shares of BLUE hosts. Blue hosts have eaten nothing, half as much, or the same as red ones of their star mass.
Run: nice -n 10 python3 a4_calibrated.py"""
from a4_eaten import *

SH = [0., .5, 1.]


def caljob(arg):
    si, f, d3 = arg                        # d3: share eaten for red hosts of 10.6-10.9, 10.9-11.2, above
    t, F0, FE, FV = sim_feats(si, .15, 0., False)
    dcl = np.array([d3[0] if RED_BINS[k][1] <= 10.9 + 1e-6 else d3[1] if RED_BINS[k][1] <= 11.2 + 1e-6 else d3[2] for k in range(len(RED_BINS))])
    g = t['inhalo'] & (t['r3'] < 150) & (t['R'] < 300)
    h, ab = t['h'][g], np.abs(t['dv'][g])
    rr, cc = [], []
    for v, (kind, q) in enumerate(VAR):
        sc = 1. if kind == 'halo' else np.sqrt(q) if kind == 'mass' else np.sqrt(law_mass(q * 10 ** t['m'][h] + t['mst'][g], t['r3'][g], kind) / t['msim'][g])
        b = np.digitize(ab * sc, EDGES) - 1
        k = b < NB
        rr.append(h[k]); cc.append(v * NB + b[k])
    rr, cc = np.concatenate(rr), np.concatenate(cc)
    FX = sp.csr_matrix((np.ones(len(rr)), (rr, cc)), shape=(len(t['m']), len(VAR) * NB))
    one = np.ones((1, len(t['m'])))
    out = {s: [] for s in SH}
    for m in np.linspace(0, np.sqrt(1 - f[0] ** 2 - f[1] ** 2), 6):
        for dr in range(NDRAW):
            lab = label(t['m'], blue_flags(si, f[0], f[1], m, dr, BASE))
            S, E, V = sums(lab, one, F0, FE, FV, list(range(len(VAR))))
            E[:, :, 0] = 0
            X = np.stack([np.asarray(FX[np.where(lab == k)[0]].sum(0)).reshape(len(VAR), NB) for k in range(3)], 1)
            Eb = np.stack([np.asarray(FE[np.where(lab == k)[0]].sum(0)).ravel() for k in range(3)])
            Eb[:, 0] = 0
            for s in SH:
                T = S.copy()
                T[0, 3:] -= dcl[:, None] * E[0, 3:]
                T[0, :3] -= s * d3[:, None] * Eb
                q = numbers(T, E * 0, np.maximum(V - s * (d3[:, None] * X)[None], 0), BASE)
                out[s].append({k: q[k][0] for k in q})
    return si, f, {s: {k: np.stack([z[k] for z in out[s]]) for k in out[s][0]} for s in SH}


def main():
    P = Tee(os.path.join(HERE, 'a4_calibrated.out'))
    sw = sky18(True)
    R_ = worlds()
    P(__doc__.split('\n')[0]); P('')
    red = sw['x27'][18:]
    D = {}
    for f in EF:
        for si in range(3):
            q = R_[(si, f)][0]
            d3 = []
            for c in range(3):
                z = np.array([read(q['r'][:, j, c], q['pr'][:, j, 1, c], sw['r'][3 * si + c]) for j in range(len(EAT))])
                y = red[3 * si + c]
                d3.append(np.interp(-y, -z, EAT) if y < z[0] else (y - z[0]) / (z[1] - z[0]) * .1)
            D[(si, f)] = np.array(d3)
    for f in EF:
        P('  link a %.2f: share eaten near red hosts that the sky\'s red galaxies ask for: ' % f[0] + ' | '.join(fmt(D[(si, f)], 2) for si in range(3)))
    fn = os.path.join(CACHE, 'a4_cal.npy')
    if not os.path.exists(fn):
        Z = {}
        with get_context('spawn').Pool(4) as p:
            for si, f, o in p.imap_unordered(caljob, [(si, f, D[(si, f)]) for si in range(3) for f in EF]):
                Z[(si, f)] = o
        np.save(fn, np.array([Z], dtype=object), allow_pickle=True)
    Z = np.load(fn, allow_pickle=True)[0]
    k18 = list(range(18))
    J = {}
    for s in SH:
        Q_ = {(si, f): (Z[(si, f)][s], R_[(si, f)][1]) for si in range(3) for f in EF}
        LN = Lines(Q_, sw['r'], absolute=True, fams=EF)
        T = table(sw['x27'], sw['r'], sw['cov27'], LN, k18, fams=EF)
        P('\n  blue hosts have eaten %.1f times what red hosts of their star mass have' % s)
        for i, f in enumerate(EF):
            ms = T[i, MV]
            P('    a %.2f  halos %6.1f (p %.4f; speeds %.1f, places %.1f) | law can %5.1f (N %.2f) alt %5.1f (N %.2f) | halos with less mass %5.1f (factor %.1f)' % (
                f[0], T[i, 0], chi2d.sf(T[i, 0], 18), *[chi(sw['x27'], LN.line(f, sw['r']), sw['cov27'] + LN.noise(f), k) for k in (range(9), range(9, 18))],
                T[i, LV['canonical']].min(), NLAW[T[i, LV['canonical']].argmin()], T[i, LV['alt']].min(), NLAW[T[i, LV['alt']].argmin()], ms.min(), MQ[ms.argmin()]))
        h = T[:, 0].min()
        P('    lead of the law: canonical %+.1f (best chance %.3f), alt %+.1f (%.3f)' % tuple(x for f in FOOT for x in (h - T[:, LV[f]].min(), chi2d.sf(T[:, LV[f]].min(), 18))))
        J[str(s)] = T.tolist()
    P('WFI2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')
    json.dump(J, open(os.path.join(HERE, 'a4_calibrated.json'), 'w'), indent=1)


def read(x, y, x0):
    c = np.polyfit(x, y, 2)
    return np.polyval(c, x0)


if __name__ == '__main__':
    main()
