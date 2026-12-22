"""WFI2 second program: hosts and their companions, on the sky and in the simulation.
A table holds one row per host and one row per host-companion pair (30 to 1000 kpc, within 1500 km/s)."""
from common import *
from multiprocessing import get_context

WMAX = 1500.


# ------------------------------------------------------------------ sky
def sky_table(si, margin=.15, mmin=10.2, flags='both'):
    """Hosts above mmin of sample si. Isolation is judged with the host's own (unshifted) star mass."""
    name, z1, z2, mc = SAMPLES[si]
    fn = os.path.join(CACHE, 'sky_%s_%.2f_%s.npz' % (name, margin, flags))
    if os.path.exists(fn):
        f = np.load(fn)
        return {k: f[k] for k in f.files}
    s = load_sky()
    ms = measured(s['flag'])
    d2r = np.pi / 180
    xyz = np.stack([np.cos(s['dec'] * d2r) * np.cos(s['ra'] * d2r), np.cos(s['dec'] * d2r) * np.sin(s['ra'] * d2r), np.sin(s['dec'] * d2r)], 1)
    host = np.where(ms & (s['z'] > z1) & (s['z'] < z2) & (s['m'] > mmin))[0]
    # measured neighbours that can matter: heavier than the companion cut or than the lowest host minus margin
    nb = np.where(ms & (s['z'] > z1 - .02) & (s['z'] < z2 + .02) & (s['m'] > min(mc, mmin - margin)))[0]
    un = np.where(~ms)[0]
    tn = cKDTree(xyz[nb])
    tu = cKDTree(xyz[un])
    DA = dang(s['z']) * 1000.            # kpc
    keep, H, Cc, R, V = [], [], [], [], []
    for a in range(0, len(host), 4000):
        h = host[a:a + 4000]
        th = 2 * np.sin(1000. / DA[h] / 2)
        L = tn.query_ball_point(xyz[h], th)
        n = np.array([len(x) for x in L])
        i = np.repeat(np.arange(len(h)), n)
        j = nb[np.concatenate([np.asarray(x, int) for x in L])]
        ok = j != h[i]
        i, j = i[ok], j[ok]
        sep = 2 * np.arcsin(np.clip(np.linalg.norm(xyz[h[i]] - xyz[j], axis=1) / 2, 0, 1)) * DA[h[i]]
        dv = C * (s['z'][j] - s['z'][h[i]]) / (1 + s['z'][h[i]])
        w = np.abs(dv) < WMAX
        i, j, sep, dv = i[w], j[w], sep[w], dv[w]
        bad = np.zeros(len(h), bool)
        bad[i[s['m'][j] > s['m'][h[i]] - margin]] = True
        Lu = tu.query_ball_point(xyz[h], 2 * np.sin(300. / DA[h] / 2))
        nu = np.array([len(x) for x in Lu])
        iu = np.repeat(np.arange(len(h)), nu)
        ju = un[np.concatenate([np.asarray(x, int) for x in Lu])] if nu.sum() else np.zeros(0, int)
        bad[iu[s['r'][ju] < s['r'][h[iu]]]] = True
        good = ~bad
        new = np.cumsum(good) - 1 + sum(len(x) for x in keep)
        keep.append(h[good])
        p = good[i] & (s['m'][j] > mc) & (sep > 30)
        if flags == 'flag0':
            p &= s['flag'][j] == 0
        H.append(new[i[p]]); Cc.append(j[p]); R.append(sep[p]); V.append(dv[p])
    keep = np.concatenate(keep)
    out = dict(m=s['m'][keep], q=s['q'][keep], gr=s['gr'][keep], z=s['z'][keep], gid=keep, ra=s['ra'][keep], dec=s['dec'][keep],
               h=np.concatenate(H), c=np.concatenate(Cc), R=np.concatenate(R), dv=np.concatenate(V))
    out['cm'] = s['m'][out['c']]
    np.savez(fn, **out)
    return out


# ------------------------------------------------------------------ simulation
def star_map(si):
    """log star mass of every simulated galaxy on DESI's scale: equal number per volume (all DESI flags)."""
    name, z1, z2, mc = SAMPLES[si]
    s = load_sky()
    v = volume(z1, z2)
    ds = np.sort(s['m'][(s['z'] > z1) & (s['z'] < z2)])[::-1]
    c = load_sim()
    lm = np.log10(c['obs_sm'])
    o = np.argsort(-lm)
    n = (np.arange(len(lm)) + .5) / (BOX / HSIM) ** 3 * v          # DESI rank with the same density
    out = np.empty(len(lm))
    out[o] = np.interp(n, np.arange(len(ds)) + .5, ds)
    cut = np.interp(mc, out[o][::-1], lm[o][::-1])
    return out, cut


def nfw_mu(x):
    return np.log1p(x) - x / (1 + x)


def concentration(m, rv, vmax):
    """from vmax / virial speed; m in Msun, rv in physical kpc"""
    vv = np.sqrt(G * m / rv)
    cg = np.linspace(2.17, 60, 4000)
    rat = np.sqrt(.2162166 * cg / nfw_mu(cg))
    return np.interp(np.clip(vmax / vv, rat[0], rat[-1]), rat, cg)


def sim_table(si, los, margin=.15, mmin=10.2, keep_frac=.8, seed=0):
    name, z1, z2, mc = SAMPLES[si]
    fn = os.path.join(CACHE, 'sim_%s_%d_%.2f_%.2f_%d.npz' % (name, los, margin, keep_frac, seed))
    if os.path.exists(fn):
        f = np.load(fn)
        return {k: f[k] for k in f.files}
    c = load_sim()
    lm, cut = star_map(si)
    ax = [k for k in range(3) if k != los]
    pos = c['pos'][:, :3].astype(float) % BOX
    xy = pos[:, ax]
    vz = c['pos'][:, 3 + los].astype(float)
    kp = 1000. * ASIM / HSIM            # physical kpc per comoving Mpc/h
    rng = np.random.default_rng(1000 + los + 10 * seed)      # the same 80 per cent for the three samples
    ms = rng.random(len(c)) < keep_frac
    host = np.where(ms & (lm > mmin))[0]
    nb = np.where(ms & (lm > min(mc, mmin - margin)))[0]
    un = np.where(~ms & (lm > mmin))[0]
    tn = cKDTree(xy[nb], boxsize=BOX)
    tu = cKDTree(xy[un], boxsize=BOX) if len(un) else None

    def dpos(a, b):
        d = pos[b] - pos[a]
        return d - BOX * np.round(d / BOX)
    keep, H, Cc, R, V = [], [], [], [], []
    for a in range(0, len(host), 8000):
        h = host[a:a + 8000]
        L = tn.query_ball_point(xy[h], 1000. / kp)
        n = np.array([len(x) for x in L])
        i = np.repeat(np.arange(len(h)), n)
        j = nb[np.concatenate([np.asarray(x, int) for x in L])]
        ok = j != h[i]
        i, j = i[ok], j[ok]
        d = dpos(h[i], j)
        sep = np.hypot(d[:, ax[0]], d[:, ax[1]]) * kp
        dv = vz[j] - vz[h[i]] + d[:, los] * ASIM * HZ
        w = np.abs(dv) < WMAX
        i, j, sep, dv = i[w], j[w], sep[w], dv[w]
        bad = np.zeros(len(h), bool)
        bad[i[lm[j] > lm[h[i]] - margin]] = True
        if tu is not None:
            Lu = tu.query_ball_point(xy[h], 300. / kp)
            nu = np.array([len(x) for x in Lu])
            iu = np.repeat(np.arange(len(h)), nu)
            ju = un[np.concatenate([np.asarray(x, int) for x in Lu])]
            bad[iu[lm[ju] > lm[h[iu]]]] = True
        good = ~bad
        new = np.cumsum(good) - 1 + sum(len(x) for x in keep)
        keep.append(h[good])
        p = good[i] & (lm[j] > mc) & (sep > 30)
        H.append(new[i[p]]); Cc.append(j[p]); R.append(sep[p]); V.append(dv[p])
    keep = np.concatenate(keep)
    h = np.concatenate(H); cc = np.concatenate(Cc); R = np.concatenate(R); dv = np.concatenate(V)
    hg = keep[h]
    r3 = np.linalg.norm(dpos(hg, cc), axis=1) * kp
    inhalo = (c['upid'][hg] == -1) & (c['upid'][cc] == c['id'][hg])
    # halo mass inside r
    mh = c['m'][keep] / HSIM; rv = c['r'][keep] * ASIM / HSIM
    con = concentration(mh, rv, c['v'][keep])
    x = np.minimum(r3 / rv[h], 1.) * con[h]
    msim = mh[h] * nfw_mu(x) / nfw_mu(con[h])
    # companions' stars inside r: every galaxy of the halo above the cut, measured or not
    sat = np.where((c['upid'] != -1) & (lm > mc))[0]
    pid = c['upid'][sat]
    hid = c['id'][keep]
    o = np.argsort(hid)
    k = np.searchsorted(hid[o], pid)
    k[k == len(hid)] = 0
    ok = hid[o][k] == pid
    sat, sh = sat[ok], o[k[ok]]
    sr = np.linalg.norm(dpos(keep[sh], sat), axis=1) * kp
    oo = np.lexsort((sr, sh)); sat, sh, sr = sat[oo], sh[oo], sr[oo]
    ms_ = 10 ** lm[sat]
    cum = np.concatenate([[0], np.cumsum(ms_)])
    key = sh * 1e5 + np.minimum(sr, 9e4)
    first = np.searchsorted(sh, h)
    last = np.searchsorted(key, h * 1e5 + np.minimum(r3, 9e4) - 1e-3)      # strictly inside r
    mst = np.where(inhalo, cum[np.maximum(last, first)] - cum[first], 0.)
    out = dict(m=lm[keep], idx=keep, cen=c['upid'][keep] == -1, mp=c['mp'][keep] / HSIM, mh=mh, rv=rv, con=con,
               ssfr=c['obs_sfr'][keep] / c['obs_sm'][keep], ssfr_t=c['sfr'][keep] / c['sm'][keep], vmp=c['vmp'][keep], v=c['v'][keep],
               h=h, c=cc, R=R, dv=dv, r3=r3, inhalo=inhalo, msim=msim, mst=mst, cm=lm[cc], cut=cut)
    np.savez(fn, **out)
    return out


def _job(a):
    kind, args, kw = a
    t = sky_table(*args, **kw) if kind == 'sky' else sim_table(*args, **kw)
    return kind, args, kw, len(t['m']), len(t['h'])


def build(jobs, workers=4):
    with get_context('spawn').Pool(workers) as p:
        for r in p.imap_unordered(_job, jobs):
            print('built', *r, flush=True)


if __name__ == '__main__':
    load_sky(); load_sim()
    jobs = []
    for mg in (.15, 0.):
        jobs += [('sky', (i,), dict(margin=mg)) for i in range(3)]
        jobs += [('sim', (i, l), dict(margin=mg)) for i in range(3) for l in range(3)]
    build(jobs)
