"""GFL2B runs, resumable, one file each in _external_data/gfl2b.
  run.py coarse FIRST LAST            coarse runs without a push, seeds in order
  run.py SEED KIND FOOT|none DRAW     KIND: main | half (160 a side) | standin | soft3; none: control. SEED 0: the round start"""
from lib import *
fn = lambda *a: os.path.join(EXT, '_'.join(str(q) for q in a) + '.npz')
TE = age(0.)
def go(S, name, ck=None, every=25):
    st = {T1: 'ball', age(2.): 'z2'}; stops = sorted(list(st) + list(TE - 3 + .05 * np.arange(61))); O = dict(t=[], M=[], xb=[], off=[], m200=[], book=[]); ex = {}; T0 = time.time(); used = 0.
    if ck and os.path.exists(ck): stops, O, ex, used = S.load(ck); print(name, 'goes on at t %.2f' % S.t, flush=True)
    while stops:
        q = stops[0]
        while S.t < q - 1e-9:
            S.step(q); S.t = q if abs(S.t - q) < 1e-9 else S.t
            if S.foot: O['book'].append([S.t] + [S.book.get(k, 0) for k in ('net_standin', 'net_cube', 'add', 'n', 'rounds', 'err', 'even')])
            if ck and S.n % every == 0: S.save(ck, (stops, O, ex, used + time.time() - T0))
            if ck and S.n % 50 == 0: print(f"{name} n {S.n} t {S.t:.2f} {used + time.time() - T0:.0f} s, evaluations of all {S.nact / len(S.x):.0f}, free {1 - S.calm.mean():.4f} touches {S.led[0]:.0f} breakings {S.led[1]:.0f} drawn/asked {S.cnt[1] / (S.cnt[2] + 1e-9):.3f} cubes {S.book.get('n', 0) if S.foot else 0} added {S.book.get('add', 0) if S.foot else 0:.3f}", flush=True)
        if st.get(q) == 'ball':
            if S.xb is None: S.startball()
        elif st.get(q) == 'z2': ex['x2'] = S.x[:S.nl].astype(np.float32).copy()
        if q > TE - 3.01: O['t'].append(S.t); O['M'].append(S.read(S.xb)); O['xb'].append(S.xb.copy()); O['m200'].append(S.m200())
        stops = stops[1:]
    d = S.densest(30., S.xb, 500.); ex['off'] = np.sqrt(((d - S.xb) ** 2).sum()); used += time.time() - T0; O = {k: np.array(v) for k, v in O.items() if len(v)}; print(f'{name} DONE {used:.0f} s, {S.n} common steps', flush=True); return {**O, **ex, 'sec': used}
def coarse(seed):
    out = fn('coarse', seed)
    if os.path.exists(out): return np.load(out)
    x, v, m, t0, info = begin(seed); S = Run(x, v, m, t0, None, eps=3.); O = go(S, f'coarse {seed}'); near = (np.sqrt(((S.x - S.xb) ** 2).sum(1)) < 650)[:info['nh']]; keep = info['keep']
    from scipy.ndimage import binary_dilation
    f = np.zeros(keep.size, bool); f[np.flatnonzero(keep.ravel())[near]] = True; f = binary_dilation(f.reshape(keep.shape), np.ones((3, 3, 3))); np.savez(out, fine=f, **{k: v for k, v in O.items() if k != 'x2'}); return np.load(out)
def quiet(o):
    """largest share by which the cold mass inside 60 and 155 kpc strays from today's, every 0.1 Gyr over 3 Gyr"""
    M = o['M'][::2, :2].sum(1); return [float(np.abs(M[:, k] / M[-1, k] - 1).max()) for k in (int(np.searchsorted(RAD, 60.)), int(np.searchsorted(RAD, 155.)))]
def widen(seed):
    """rule 6: the fine part made larger by every block that ended within 650 kpc in the fine run, and its neighbours two deep; the run is then made again"""
    from scipy.ndimage import binary_dilation
    old = np.load(fn('fine' if os.path.exists(fn('fine', seed)) else 'coarse', seed))['fine']; keep = begin(seed, 128, old)[4]['keep']; p = fn(seed, 'main', 'none', 1); o = np.load(p); near = np.sqrt(((o['x'] - o['xe']) ** 2).sum(1)) < 650; fi = old & keep; ff = fi.repeat(2, 0).repeat(2, 1).repeat(2, 2)
    i = np.array(np.unravel_index(np.flatnonzero(ff), ff.shape)) // 2; b = np.r_[np.ravel_multi_index(tuple(i), fi.shape), np.flatnonzero(keep & ~fi)]; g = np.zeros(fi.size, bool); g[b[near[:len(b)]]] = True; new = old | binary_dilation(g.reshape(fi.shape), np.ones((3, 3, 3)), iterations=2); np.savez(fn('fine', seed), fine=new); os.replace(p, p[:-4] + '_before_%d.npz' % old.sum()); print(seed, 'fine blocks', old.sum(), '->', new.sum())
def heavies(seed): o = np.load(fn(seed, 'main', 'none', 1)); k = np.searchsorted(RAD, 200.); return o['M'][-1, 2, k] / o['M'][-1, :2, k].sum()
def control(seed):
    """the fine run without a push, made again with a larger fine part until heavy points are under 2 per cent inside 200 kpc"""
    from scipy.ndimage import binary_dilation
    if not os.path.exists(fn('fine', seed)) and not os.path.exists(fn(seed, 'main', 'none', 1)): np.savez(fn('fine', seed), fine=binary_dilation(np.load(fn('coarse', seed))['fine'], np.ones((3, 3, 3))))     # one block deeper from the start
    for _ in range(5):
        if not os.path.exists(fn(seed, 'main', 'none', 1)): main(seed, 'main', 'none', 1)
        q = heavies(seed); far = np.sqrt(((np.load(fn(seed, 'main', 'none', 1))['xe'] - np.load(fn('coarse', seed))['xb'][-1]) ** 2).sum()); print(seed, 'heavy points inside 200 kpc %.4f, galaxy %.0f kpc from the coarse one' % (q, far), flush=True)
        if q < .02: return
        widen(seed)
def main(seed, kind, foot, draw):
    out = fn(seed, kind, foot, draw)
    if os.path.exists(out): return
    name = f'{seed} {kind} {foot} {draw}'
    if seed == 0: x, v, m, t0, info = roundstart(); kw = dict(turn=.35, ballat=(0., 0., 0.))
    else: x, v, m, t0, info = begin(seed, 160 if kind == 'half' else 128, np.load(fn('fine' if os.path.exists(fn('fine', seed)) else 'coarse', seed))['fine']); kw = {}
    S = Run(x, v, m, t0, None if foot == 'none' else foot, seed=1000 * draw + seed, eps=3. if kind == 'soft3' else 1.5, solver=kind != 'standin', **kw); print(f"{name}: {info['nl']} light, {info['nh']} heavy, {info['nf']} far points, light {m[0]:.2e}e12", flush=True)
    O = go(S, name, out + '.ck'); bk = np.concatenate(S.brk) if S.brk else np.zeros((0, 2)); np.savez(out + '.part.npz', **O, led=S.led, cnt=S.cnt, brk=bk, calm=S.calm, x=S.x.astype(np.float32), v=S.v.astype(np.float32), m=S.m, nl=S.nl, xe=S.xb, vb=S.vb); os.replace(out + '.part.npz', out); os.path.exists(out + '.ck') and os.remove(out + '.ck')
if __name__ == '__main__':
    a = sys.argv
    if a[1] == 'coarse':
        for s in range(int(a[2]), int(a[3]) + 1):
            o = coarse(s); q = quiet(o); W = o['m200'][-1][0] * 10; print(f"{s}: M200 {W:.1f} times the ordinary mass, strays {q[0]:.2f} {q[1]:.2f}, densest {float(o['off']):.0f} kpc off, fine blocks {o['fine'].sum()} | {'stays in' if 28 <= W <= 110 and max(q) <= .35 else 'left out'}", flush=True)
    elif a[1] == 'auto':                                                        # coarse run, then the clean fine one if the seed stays in; nothing if three starts are taken already
        import pick; s = int(a[2])
        if len(pick.starts()) < 3:
            o = coarse(s); q = quiet(o); W = o['m200'][-1][0] * 10; ok = 28 <= W <= 110 and max(q) <= .35; print(s, 'stays in' if ok else 'left out', flush=True)
            if ok: control(s)
    elif a[1] == 'control': control(int(a[2]))
    elif a[1] == 'widen': widen(int(a[2]))
    else: main(int(a[1]), a[2], a[3], int(a[4]))
