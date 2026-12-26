"""CLS1B runs. python3 grow.py start X|C   (seeds in order, coarse and full runs without a push, till two are taken; writes starts_X.json)
python3 grow.py vote X|C SEED canonical|alt N|J [eps-free]   -> _external_data/cls1b/KIND_SEED_FOOT_READING.npz, can be resumed
The log tells time, steps, halos and memory only. No number that votes is printed."""
from halos import *
import json
from scipy.ndimage import binary_dilation
fil = lambda *a: os.path.join(DATA, '_'.join(str(q) for q in a) + '.npz'); FIRST = dict(X=501, C=601)
def snap(S, O):
    n = S.nc; c, _ = densest(S.x[:n], S.m[:n], S.xb); O['dens'].append(S.read(c, RA)); O['body'].append(S.read(S.xb, RA)); O['mb'].append(S.mb); O['off'].append(np.sqrt(((c - S.xb) ** 2).sum())); O['t'].append(S.t); O['cen'].append(c); O['xb'].append(S.xb.copy())
    q = (((S.x[:n] - c) ** 2).sum(1) < 1e4) & (S.calm > 0); O['small'].append(S.m[:n][q & (S.own != S.great)].sum() if isinstance(S, Halos) else 0.); O['net'].append(np.sqrt(((S.m[:n, None] * S.p[:n]).sum(0) ** 2).sum()) / ((S.m[:n] * np.sqrt((S.p[:n] ** 2).sum(1))).sum() + 1e-30)); return c
def go(S, link, name, ck=None):
    t1 = age(S.B['z']); stops = [('body', age(2.))] + [('snap', q) for q in np.arange(age(2.) + .5, t1 - 2.01, .5)] + [('snap', q) for q in np.linspace(t1 - 2, t1, 41)]; O = {k: [] for k in ('dens', 'body', 'mb', 'off', 't', 'cen', 'xb', 'small', 'net')}; T = time.time()
    if ck and os.path.exists(ck): stops, O = S.load(ck); print(f'{name} goes on at t {S.t:.2f}', flush=True)
    while stops:
        w, q = stops[0]
        while S.t < q - 1e-9:
            S.step(q)
            if ck and S.n % 50 == 0: S.save(ck, (stops, O))
            if S.n % 25 == 0: print(f"{name} n {S.n} t {S.t:.2f} {time.time() - T:.0f} s, active {S.nact / S.n / len(S.x):.2f}, mlx cache {mx.get_cache_memory() / 2 ** 20:.0f} active {mx.get_active_memory() / 2 ** 20:.0f} MB" + (f", halos {S.info.get('led')} inside others {S.info.get('inside')} new {S.info.get('new')}, looking {S.tl[0] / max(S.tl[2], 1):.2f} + {S.tl[1] / max(S.tl[2], 1):.2f} s" if isinstance(S, Halos) else ''), flush=True)
        if w == 'body': S.startbody(link / 3)
        else: snap(S, O)
        stops = stops[1:]
    return {k: np.array(v) for k, v in O.items()}, time.time() - T
def cells(info, keep, fine):
    """block of every cold point of the start that is no far one, in their order"""
    if fine is None: return np.flatnonzero(keep.ravel())
    fi = fine & keep; ff = fi.repeat(2, 0).repeat(2, 1).repeat(2, 2); i = np.array(np.unravel_index(np.flatnonzero(ff), ff.shape)) // 2; return np.r_[np.ravel_multi_index(tuple(i), fi.shape), np.flatnonzero((keep & ~fi).ravel())]
def nearblocks(x, c, blk): f = np.zeros((NG // 2) ** 3, bool); f[blk[((x[:len(blk)] - c) ** 2).sum(1) < 3000. ** 2]] = True; return binary_dilation(f.reshape((NG // 2,) * 3), np.ones((3, 3, 3)))
def heavy(o, a=-1): d = o['dens'][a]; return float(d[3, 1] / max(d[:2, 1].sum(), 1e-30))
def keepall(out, S, O, **kw):
    n = S.nc; e = dict(own=S.own, sett=S.sett, hM=S.hM, great=S.great, ex=S.ex, hlead=S.hlead) if isinstance(S, Halos) else {}; bk = np.concatenate(S.brk) if S.brk else np.zeros((0, 4))
    np.savez(out + '.part.npz', **O, **e, **kw, led=S.led, brk=bk, calm=S.calm, x=S.x.astype(np.float32), v=S.v.astype(np.float32), m=S.m, nc=n, xb_=S.xb, share=S.mb / S.B['Mt'], heavy=S.heavy[:n]); os.replace(out + '.part.npz', out)
def coarse(kind, seed):
    out = fil('coarse', kind, seed)
    if not os.path.exists(out):
        B = cluster(kind); x, v, m, nc, t0, info = begin(seed, B); S = lib.Run(x, v, m, nc, t0, B, None, eps=20.); O, T = go(S, .4 * box(B) / NG, f'coarse {kind} {seed}'); f = nearblocks(S.x[:nc], O['cen'][-1], cells(info, info['keep'], None)); np.savez(out, fine=f, share=S.mb / B['Mt']); print(f'coarse {kind} {seed}: {T:.0f} s, fine blocks {f.sum()}', flush=True)
    return np.load(out)
def full(kind, seed, foot, reading='N', name=None):
    """foot None: no push, the control"""
    name = name or ('ctrl_%s_%d' % (kind, seed) if foot is None else '%s_%d_%s_%s' % (kind, seed, foot, reading)); out = os.path.join(DATA, name + '.npz')
    if os.path.exists(out): return np.load(out)
    B = cluster(kind); fine = coarse(kind, seed)['fine']; link = .2 * box(B) / NG; wide = os.path.join(DATA, name + '.fine.npy'); tries = 0
    if os.path.exists(wide): fine, tries = np.load(wide, allow_pickle=True)
    while True:
        x, v, m, nc, t0, info = begin(seed, B, fine); kw = dict(eps=10., seed=1000 + seed)
        S = lib.Run(x, v, m, nc, t0, B, None, **kw) if foot is None else Halos(x, v, m, nc, t0, B, foot, reading=reading, link=link, **kw); blk = cells(info, info['keep'], fine); assert len(blk) == nc - info['nfar']
        print(f"{name} try {tries + 1}: {info['nfine']} light {info['nheavy']} heavy {info['nfar']} far cold points, {info['nord']} ordinary, {info['m'] * 1e12:.2e} Msun per place", flush=True)
        O, T = go(S, link, name, out + '.ck'); tries += 1; bad = heavy(O) >= .02; print(f"{name} try {tries}: {T:.0f} s, {S.n} large steps, {'NOT CLEAN' if bad else 'clean'}", flush=True)
        if not bad or tries == 3: break
        fine = fine | nearblocks(S.x[:nc], O['cen'][-1], blk); a = np.empty(2, object); a[0], a[1] = fine, tries; np.save(wide, a, allow_pickle=True); os.remove(out + '.ck')
    keepall(out, S, O, tries=tries, clean=not bad); os.path.exists(out + '.ck') and os.remove(out + '.ck'); return np.load(out)
def kval(o, foot, R=100., round_='dens', win=41, a0=None):
    a = o[round_][-win:]; j = list(RD).index(R); u = G / (A0[foot] * R * R); return float(np.log(max((a[:, :2, j].sum(1) * u / Klaw(a[:, 2, j] * u)).mean(), 1e-3)))
def start(kind, want=2):
    p = os.path.join(ME, f'starts_{kind}.json'); rec = json.load(open(p)) if os.path.exists(p) else []
    for seed in range(FIRST[kind], FIRST[kind] + 10):
        if sum(r['taken'] for r in rec) >= want: break
        if any(r['seed'] == seed for r in rec): continue
        c = coarse(kind, seed); sh = float(c['share']); r = dict(seed=seed, coarse_body=round(sh, 3), taken=False)
        if .5 <= sh <= 1.75: o = full(kind, seed, None); k = [kval(o, f) for f in A0]; r.update(body=round(float(o['share']), 3), k_canonical=round(k[0], 3), k_alt=round(k[1], 3), clean=bool(o['clean']), taken=bool(min(k) >= 1 and .6 <= o['share'] <= 1.6 and o['clean']))
        rec.append(r); json.dump(rec, open(p, 'w'), indent=1); print(r, flush=True)
if __name__ == '__main__':
    a = sys.argv
    if a[1] == 'start': start(a[2], int(a[3]) if len(a) > 3 else 2)
    else: full(a[2], int(a[3]), a[4], a[5])
