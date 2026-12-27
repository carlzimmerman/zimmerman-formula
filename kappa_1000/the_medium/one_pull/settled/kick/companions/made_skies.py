"""Made-up skies for companions.py: real structure from two ordinary simulations (TNG100 at z = 0, EAGLE at z = 0.18), read as the sky is; companions truly inside 1.3 r200 of a central host get speeds drawn from the tracers (no kick, or the full kick), all others keep the simulation's own motion, falling in included.
As many companions as the real sky has, by host mass and ring. TNG300 (z = 0) joins for hosts above 10^9.7. python3 -W ignore made_skies.py TNG100|EAGLE|TNG300 [number of skies]. The real speeds are not used (their numbers and places are)"""
import sys
import numpy as np
from companions import *
ROOT = H.parents[5]; sys.path.insert(0, str(ROOT / 'closure_2026_12_24' / 'CSL1_companion_speed_level')); import csl1_lib as C1
LOW = dict(TNG100=9., EAGLE=9., TNG300=9.7)      # least ordinary mass of a host. Our files hold no galaxy lighter than 10^9.17 (TNG) or 10^8.87 Msun (EAGLE) in stars, so companions here are heavier than most real ones
def raw(name='main', nt=3000):
    """places and speeds of the tracers themselves, canonical: [kind][mass] -> r/r200, v_r, v_t, weight; kinds none, full, a1, a75"""
    p = O / f'raw_{name}.npz'
    if p.exists(): z = np.load(p); return [[z[f'{q}_{x}'] for x in range(len(LM))] for q in range(4)]
    _, s0, s1, vk = NAMES[name]; tag = '' if vk == 150 else f'_{vk:g}'; T = pathlib.Path(tempfile.mkdtemp()); subprocess.run(['cc', '-O3', '-o', str(T / 'tr'), str(H / 'tracers.c'), '-lm'], check=True); z = np.load(H / 'own_zone.npz'); [np.savetxt(T / f'g{q}', np.c_[z['x'], z['g'][2, :, c]]) for q, c in enumerate((0, 0, 0, 3))]
    def one(j): q, x = j; d = np.fromstring(subprocess.run([str(T / 'tr'), str(O / f'field_canonical_{LM[x]:.2f}{tag}.txt'), str(T / f'g{q}'), repr(6.41 * 10**LM[x]), str(zg(LM[x])), '.3', str(min(q, 2)), str(vk), str(nt), str(s0), str(s1), '5'], capture_output=True, text=True).stdout, sep=' ').reshape(-1, 6); d = d[d[:, 1] < 1.8 * r200(LM[x])]; return np.c_[d[:, 1] / r200(LM[x]), d[:, 2], d[:, 3], d[:, 4]].astype(np.float32)
    J = [(q, x) for q in range(4) for x in range(len(LM))]
    with ThreadPoolExecutor(8) as ex: R = list(ex.map(one, J))
    np.savez_compressed(p, **{f'{q}_{x}': r for (q, x), r in zip(J, R)}); return raw(name)
def pairs(name, iso=500.):
    z = C1.sim(name); pos, vel, ms, mg, L = (z[k] for k in ('pos', 'vel', 'ms', 'mg', 'L')); mb = np.log10(10**ms + 10**mg); h = np.flatnonzero((mb >= LOW[name]) & (mb < 11.1) & (ms > 8) & (np.random.default_rng(4).random(len(ms)) < (.12 if name == 'TNG300' else 1))); keep = np.flatnonzero(ms > 8); o = []; Hz = z['Hz']
    for a in range(3):
        b = [k for k in range(3) if k != a]; t = C1.cKDTree(pos[keep][:, b], boxsize=L); nb = t.query_ball_point(pos[h][:, b], iso, workers=4); c = np.array([len(q) for q in nb]); i = np.repeat(np.arange(len(h)), c); j = keep[np.concatenate([np.array(q, int) for q in nb])]; k = j != h[i]; i, j = i[k], j[k]; w = lambda d: d - L * np.round(d / L)
        da = w(pos[j, a] - pos[h[i], a]); dv = vel[j, a] - vel[h[i], a] + Hz * da; k = np.abs(dv) < 1500; i, j, da, dv = i[k], j[k], da[k], dv[k]; R = np.hypot(*w(pos[j][:, b] - pos[h[i]][:, b]).T); big = (np.abs(dv) < 1000) & (ms[j] > mb[h[i]] - .5) & (R < iso); lone = np.ones(len(h), bool); lone[i[big]] = False
        x = R / r200(mb[h[i]]); k = lone[i] & (R > 15) & (x > XE[0]) & (x < 2.5); o.append(np.c_[mb[h[i[k]]], x[k], dv[k], (np.hypot(R, da) / r200(mb[h[i]]))[k], (da / np.hypot(R, da))[k], z['cen'][h[i[k]]]])
    return np.concatenate(o)
def plant(p, kind, rw, rg, near=1.3):
    """speeds of the companions truly near a central host drawn anew from the tracers near that place"""
    dv = p[:, 2].copy(); b = np.flatnonzero((p[:, 3] < near) & (p[:, 5] > .5)); xi = np.clip(np.round((p[b, 0] - 9) / .25).astype(int), 0, len(LM) - 1)
    for x in np.unique(xi):
        q = b[xi == x]; d = rw[kind][x]; d = d[np.argsort(d[:, 0])]; r = p[q, 3]; n = max(len(d) // 60, 40); c = np.searchsorted(d[:, 0], r); lo = np.clip(c - n, 0, len(d) - 2 * n); W = d[lo[:, None] + np.arange(2 * n)[None], 3]; W = np.cumsum(W, 1); k = lo + (rg.random(len(q))[:, None] * W[:, -1:] > W).sum(1); s = (10**p[q, 0] / 10**LM[x])**.25; mu = p[q, 4]; dv[q] = s * (d[k, 1] * mu + d[k, 2] * np.sqrt(1 - mu**2) * np.cos(2 * np.pi * rg.random(len(q))))
    return dv
if __name__ == '__main__':
    name, ns = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 12; z = np.load(O / 'sky.npz'); m, x = z['mb'][z['i']], z['R'] / r200(z['mb'][z['i']]); P = curves(np.load(O / 'tables_main.npz')['t'][1, 0]); real = pick(m, x, z['dv']); ME = np.arange(9., 11.11, .3); cl = lambda m, x: (np.digitize(m, ME) - 1) * 10 + np.digitize(x, XE); HG = ((9., 10.2), (9., 9.7), (9.7, 10.2), (10.2, 10.7), (10.7, 11.1)); K = ('no kick', 'full kick', 'largest', 'three quarters largest'); out = {}
    P0 = pairs(name); k = pick(P0[:, 0], P0[:, 1], P0[:, 2]); print(f'{name}: {k.sum()} pairs in the window, {(k & (P0[:, 0] < 10.2)).sum()} round hosts under 10^10.2; truly inside r200 {(P0[k, 3] < 1).mean():.2f}; host a central {P0[k, 5].mean():.2f}; companions per area, inner over outer, its own {counts(P0[:, 0], P0[:, 1], P0[:, 2])[0]:.1f}\nlevel read for hosts ' + ', '.join(f'{a:g}-{b:g}' for a, b in HG))
    for row, orb, near in (('main', 'main', 1.3), ('round orbits', 'round', 1.3), ('radial orbits', 'radial', 1.3), ('planted inside r200 only', 'main', 1.), ('planted out to 1.7 r200', 'main', 1.7)):
        rw = raw(orb); p = P0
        for q in ((-1, 0, 1, 2, 3) if row == 'main' else (0, 1)):
            rg = np.random.default_rng(3); v = []
            for s in range(ns):      # hosts drawn again too: the box's own few hosts are in the scatter
                hid = np.unique(p[:, 0], return_inverse=True)[1]; hw = rg.poisson(1, hid.max() + 1)[hid]; dv = (p[:, 2] if q < 0 else plant(p, q, rw, rg, near)) + 25 * rg.normal(size=len(p)); o = []
                for lo, hi in HG:
                    a = np.flatnonzero(pick(p[:, 0], p[:, 1], dv, lo, hi) & (hw > 0)); b = real & (m >= lo) & (m < hi); c, r = cl(p[a, 0], p[a, 1]), cl(m[b], x[b]); G = [g for g in np.unique(r) if (c == g).any()]; o.append(np.nan if len(a) < 30 else level(P, p[j := np.concatenate([rg.choice(a[c == g], max(int((r == g).sum() * min(1, 1500 / len(r))), 1), p=hw[a[c == g]] / hw[a[c == g]].sum()) for g in G]), 0], p[j, 1], dv[j])[0])
                v.append(o)
            v = np.array(v); out[f'{row}|{q}'] = np.r_[np.nanmean(v, 0), np.nanstd(v, 0)]; print(f'  {row}, {"its own motions" if q < 0 else K[q]}: ' + '  '.join(f'{a:.2f} +- {b:.2f}' for a, b in zip(np.nanmean(v, 0), np.nanstd(v, 0))), flush=True)
    np.savez(O / f'made_{name}.npz', **out)
