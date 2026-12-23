"""Check 3. Planted signals. The real shapes are never used as they are: they are zero or turned at random.
Part A: no noise, real places, no dilution. The answer planted must come back.
Part B: places of the shapes scrambled, false members without signal put round every lens, dilution corrected.
Part C: real places, shapes turned at random (noise), planted signal: is the quoted error the true scatter?"""
import sys
import time
import numpy as np
from common import EDGES, SHAPE, g2sign, da, unit, vec2rd, offset
from engine import Shapes, Mask, Sample, Result, boot_err, jack_err, stack

t0 = time.time()
sign = g2sign()
sh, mask = Shapes(), Mask()
S = Sample(mask)
A0, SL, SOFT = 12., 0.8, 30.
amp = lambda m: A0 * 10 ** (0.6 * (m - 10.9))
p, s = S.p, S.s
fm = S.nm.min()
g0 = sh.g1, sh.g2


def tables(x):
    return (x.rings(p['ra'], p['dec'], p['z']), x.rings(S.dra, S.ddec, S.dz), x.rings(S.rra, S.rdec, S.rz),
            x.rings(S.qra, S.qdec, S.qz))


def put(x, qin):
    """Signal round every usable single and round both members of every usable pair, the members times qin."""
    x.plant(s['ra'], s['dec'], s['z'], amp(s['m']), sign, SL, SOFT)
    for k in (0, 1):
        x.plant(p['mra'][:, k], p['mdec'][:, k], p['zm'][:, k], qin * amp(p['m'][:, k]), sign, SL, SOFT)


part = sys.argv[1]
if part == 'A':
    for qin in (1.0, 1.6):
        sh.g1, sh.g2 = np.zeros_like(g0[0]), np.zeros_like(g0[1])
        put(sh, qin)
        tb = tables(sh)
        r = Result(S, *tb, sign, boost=False)
        b = r.bootstrap(200)
        print('A planted Q %.2f, back %.3f +- %.3f (scatter of places); first member alone %.2f, second alone %.2f'
              % (qin, r.full['Q'], boot_err(b, 'Q'), r.full['Q1'], r.full['Q2']))
        print('   cross / signal %.4f' % (r.full['Apx'] / r.full['Ap']))
        print('   from g1 alone %.3f, from g2 alone %.3f' % tuple(Result(S, *tb, sign, boost=False, comp=c).full['Q'] for c in (1, 2)))
    # absolute size: singles stacked on their own places against the planted curve
    t = sh.rings(s['ra'], s['dec'], s['z']).sum(0)
    got = (t[:, 3] + sign * t[:, 4]) / t[:, 1]
    x = np.array([np.linspace(a, b, 200) for a, b in zip(EDGES[:-1], EDGES[1:])])
    curve = ((100 / x) ** SL * x).sum(1) / x.sum(1)
    t = sh.rings(s['ra'], s['dec'], s['z'])
    want = curve * (t[:, :, 1] * amp(s['m'])[:, None]).sum(0) / t[:, :, 1].sum(0)
    print('A singles on their own places, got / planted:', np.round(got / want, 3))
if part == 'B':
    rng = np.random.default_rng(21)
    n0 = len(sh.ra)
    a, d = offset(np.degrees(sh.ra), np.degrees(np.arcsin(sh.sd)), rng.uniform(0.12, 0.25, n0), rng.uniform(0, 2 * np.pi, n0))
    # false members: only round pairs and singles, density falling as 1 / r, about 20 per cent at 100-160 kpc
    la = np.concatenate([p['ra'], s['ra']]); ld = np.concatenate([p['dec'], s['dec']])
    lz = np.concatenate([p['z'], s['z']]); lf = np.concatenate([np.full(S.n, 2.), np.ones(len(s['ra']))])
    dens = n0 / (mask.cov.sum() * 41252.96 / len(mask.cov))           # per square degree
    k2d = np.degrees(1 / 1000 / da(lz))
    n = rng.poisson(lf * 0.2 * dens * 2 * np.pi * 120 * 1000 * k2d ** 2)
    i = np.repeat(np.arange(len(la)), n)
    fa, fd = offset(la[i], ld[i], rng.uniform(0, 1000, len(i)) * k2d[i], rng.uniform(0, 2 * np.pi, len(i)))
    j = rng.integers(0, n0, len(i))
    ra, dec = np.radians(np.concatenate([a, fa])), np.radians(np.concatenate([d, fd]))
    bn, w = np.concatenate([sh.bin, sh.bin[j]]), np.concatenate([sh.w, sh.w[j]])
    fake = np.arange(len(ra)) >= n0
    dec0 = dec.min() - 1e-6
    band = np.floor((dec - dec0) / sh.band).astype(int)
    o = np.lexsort((ra, band))
    ra, dec, bn, w, fake, band = (x[o] for x in (ra, dec, bn, w, fake, band))
    y = Shapes(dict(ra=ra, sd=np.sin(dec), cd=np.cos(dec), w=np.ascontiguousarray(w), bin=np.ascontiguousarray(bn), dec0=dec0,
                    band=sh.band, start=np.searchsorted(band, np.arange(band[-1] + 2)).astype(np.int64), s2=sh.s2,
                    g1=np.zeros(len(ra), np.float32), g2=np.zeros(len(ra), np.float32)))
    put(y, 1.3)
    # a false member carries no signal of its own lens (it keeps what other lenses do to it)
    own = np.concatenate([np.full(n0, -1), i])[o][fake]
    fr, fdd, fb = np.degrees(ra[fake]), np.degrees(dec[fake]), bn[fake].astype(int)

    def take_out(m, lra, ldec, z, am):
        from common import inv_sigcrit, RESP, north
        e = (np.radians(fr[m] - lra + 180) % (2 * np.pi)) - np.pi
        sx = np.cos(np.radians(fdd[m])) * np.sin(e)
        sy = np.sin(np.radians(fdd[m])) * np.cos(np.radians(ldec)) - np.cos(np.radians(fdd[m])) * np.sin(np.radians(ldec)) * np.cos(e)
        r2 = sx ** 2 + sy ** 2
        r = np.maximum(np.sqrt(r2) * da(z) * 1000, SOFT)
        k = np.arange(len(z))
        gt = am * (100 / r) ** SL * inv_sigcrit(z)[k, fb[m]] * RESP[north(lra, ldec)][k, fb[m]]
        f = np.flatnonzero(fake)[m]
        y.g1[f] += (gt * (sx ** 2 - sy ** 2) / r2).astype(np.float32)
        y.g2[f] += (sign * gt * 2 * sx * sy / r2).astype(np.float32)
    m = own >= S.n
    q = own[m] - S.n
    take_out(m, s['ra'][q], s['dec'][q], s['z'][q], amp(s['m'][q]))
    m = own < S.n
    q = own[m]
    for k in (0, 1):
        take_out(m, p['mra'][q, k], p['mdec'][q, k], p['zm'][q, k], 1.3 * amp(p['m'][q, k]))
    tb = tables(y)
    r1, r0 = Result(S, *tb, sign, boost=True), Result(S, *tb, sign, boost=False)
    x = np.array([np.linspace(a, b, 200) for a, b in zip(EDGES[:-1], EDGES[1:])])
    print('B false members added %d; boost of pairs' % len(i), np.round(r1.full['Bp'], 3), 'of first members', np.round(r1.full['Bd'][0], 3))
    b = r1.bootstrap(200)
    print('B planted Q 1.30, back %.3f +- %.3f with the dilution corrected, %.3f without' % (r1.full['Q'], boot_err(b, 'Q'), r0.full['Q']))
    put_only = Shapes({**y.__dict__, 'g1': np.zeros(len(ra), np.float32), 'g2': np.zeros(len(ra), np.float32)})
    put(put_only, 1.3)
    r2 = Result(S, *tables(put_only), sign, boost=False)
    print('B amplitude of the sum: corrected %.4f, true %.4f, uncorrected %.4f' % (r1.full['Ad'], r2.full['Ad'], r0.full['Ad']))
if part == 'C':
    nsim = int(sys.argv[2]) if len(sys.argv) > 2 else 80
    qin, boostamp = 1.0, 4.0        # the signal is four times too strong so that few pairs are enough for a stable ratio
    sh.g1, sh.g2 = np.zeros_like(g0[0]), np.zeros_like(g0[1])
    A0 *= boostamp
    put(sh, qin)
    pl = sh.g1, sh.g2
    out = []
    for k in range(nsim):
        sh.g1, sh.g2 = g0
        sh.rotate(5000 + k)
        sh.g1, sh.g2 = sh.g1 + pl[0], sh.g2 + pl[1]
        r = Result(S, *tables(sh), sign, boost=False)
        b, j, b2 = r.bootstrap(200), r.jackknife(), r.bootstrap2(100)
        out.append([r.full['Q'], boot_err(b, 'Q'), jack_err(j, 'Q'), r.full['Ap'], boot_err(b, 'Ap'), jack_err(j, 'Ap'),
                    r.full['Ad'], boot_err(b, 'Ad'), jack_err(j, 'Ad'), r.full['Q1'], r.full['Qx'],
                    boot_err(b2, 'Q'), boot_err(b2, 'Ap'), boot_err(b2, 'Ad')])
        print('sky %d: Q %.3f, pair amplitude %.3f, sum amplitude %.3f; errors of Q %.3f %.3f %.3f' % (
            k, *(out[-1][i] for i in (0, 3, 6, 1, 2, 11))), flush=True)
    o = np.array(out)
    m, sd = o.mean(0), o.std(0, ddof=1)
    print('C %d noise skies, planted Q %.2f: mean Q %.3f +- %.3f' % (nsim, qin, m[0], sd[0] / np.sqrt(nsim)))
    for k, t in ((0, 'Q'), (3, 'pair amplitude'), (6, 'sum amplitude')):
        print('C %-15s true scatter %.4f, bootstrap says %.4f, jackknife says %.4f, with shared singles %.4f'
              % (t, sd[k], m[k + 1], m[k + 2], m[11 + k // 3]))
    print('C one member alone: mean %.2f; cross shear over sum: %.3f +- %.3f' % (m[9], m[10], sd[10] / np.sqrt(nsim)))
print('%.0f s' % (time.time() - t0))
