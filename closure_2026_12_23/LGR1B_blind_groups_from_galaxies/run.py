"""LGR1B runs. python3 run.py coarse SEED BODY | full SEED BODY nopush|canonical|alt [DRAW] [variant]  -> _external_data/lgr1b/*.npz
A full run needs the coarse one of the same seed and body: it says which blocks are finely sampled."""
from lib import *
fn = lambda *a: os.path.join(EXT, '_'.join(str(q) for q in a) + '.npz')
def go(S, link, name, log=True, ck=None):
    t1 = age(ZOBS); tr = np.linspace(t1 - 2, t1, 41); st = {age(2.): 'body', age(1.): 'z1', age(.5): 'z05'}; stops = sorted(list(st) + list(tr)); T = time.time(); lump = {}; O = dict(body=[], dens=[], mb=[], off=[], net=[])
    if ck and os.path.exists(ck): stops, lump, O = S.load(ck); print(f'{name} goes on at t {S.t:.2f}', flush=True)
    while stops:
        q = stops[0]
        while S.t < q - 1e-9:
            S.step(q)
            if ck and S.n % 50 == 0: S.save(ck, (stops, lump, O))
            if log and S.n % 100 == 0: print(f"{name} n {S.n} t {S.t:.2f} z {S.z():.2f} {time.time() - T:.0f} s, active {S.nact / S.n / len(S.x):.2f} of all per large step, free {1 - S.calm.mean():.3f}, soft {S.led[0]:.0f} breaking {S.led[1]:.0f}", flush=True)
        if st.get(q) == 'body': lump['z2'] = [(a, b) for a, b in lumps(S, link / 3) if b >= .3]; S.startbody(link / 3); print(f"{name} body starts: {S.mb:.2f}e12 in a lump of {lump['z2'][0][1] if lump['z2'] else 0:.2f}e12 cold", flush=True)
        elif q in st: lump[st[q]] = [(a, b) for a, b in lumps(S, link / (1 + S.z())) if b >= .3]
        else:
            d = S.densest(); O['body'].append(S.read(S.xb)); O['dens'].append(S.read(d)); O['mb'].append(S.mb); O['off'].append(np.sqrt(((d - S.xb) ** 2).sum())); n = S.nc; O['net'].append(np.sqrt(((S.m[:n, None] * S.p[:n]).sum(0) ** 2).sum()) / ((S.m[:n] * np.sqrt((S.p[:n] ** 2).sum(1))).sum() + 1e-30))
        stops = stops[1:]
    fell = {k: [float(b) for a, b in v if np.sqrt(((np.median(S.x[a], 0) - S.xb) ** 2).sum()) < 1000] for k, v in lump.items()}; O = {k: np.array(v) for k, v in O.items()}
    print(f"{name} DONE {time.time() - T:.0f} s, {S.n} large steps: body {S.mb / S.B['Mt']:.2f} of its ordinary matter; lumps of 3e11 or more that end within 1 Mpc: " + ', '.join(f"{k}: {len(v)} ({' '.join('%.1f' % b for b in v[:12])})" for k, v in fell.items()) + f"; densest place {O['off'].mean():.0f} kpc from the body", flush=True)
    return O, fell
def coarse(seed, st):
    B = body(st); x, v, m, nc, t0, info = begin(seed, B); S = Run(x, v, m, nc, t0, B, None, eps=10.); O, fell = go(S, .2 * 2 * box(B) / NG, f'coarse {seed} {st}', False)
    near = np.sqrt(((S.x[:nc] - S.xb) ** 2).sum(1)) < 1500; near = near[:info['nheavy']]; keep = info['keep']; f = np.zeros(keep.size, bool); f[np.flatnonzero(keep.ravel())[near]] = True
    from scipy.ndimage import binary_dilation
    f = binary_dilation(f.reshape(keep.shape), np.ones((3, 3, 3))); np.savez(fn('coarse', seed, st), fine=f, share=S.mb / B['Mt'], n1=len(fell['z1']), q=[(O['body'][:, :2].sum(1) * G / (A0[a] * RAD ** 2) / Klaw(O['body'][:, 2] * G / (A0[a] * RAD ** 2))).mean(0) for a in A0]); print(f"   fine blocks {f.sum()}, {f.sum() * 8 * info['m'] / (6.41 * B['Mt']):.2f} M0", flush=True)
def wider(seed, st, foot, B, fine):
    """the fine part made larger by every block that ends within 1.5 Mpc in the run with a push, and its neighbours"""
    from scipy.ndimage import binary_dilation
    keep = begin(seed, B, fine)[5]['keep']; o = np.load(fn('full', seed, st, foot, 1, 'main')); nc = int(o['nc']); near = np.sqrt(((o['x'][:nc] - o['xb']) ** 2).sum(1)) < 1500; n = NG // 2; fi = fine & keep; ff = fi.repeat(2, 0).repeat(2, 1).repeat(2, 2)
    i = np.array(np.unravel_index(np.flatnonzero(ff), ff.shape)) // 2; b = np.r_[np.ravel_multi_index(tuple(i), fi.shape), np.flatnonzero(keep & ~fi)]; g = np.zeros(n ** 3, bool); g[b[near[:len(b)]]] = True; return fine | binary_dilation(g.reshape(fi.shape), np.ones((3, 3, 3)))
def full(seed, st, foot, draw=1, var=''):
    kw = dict(k140=dict(k=.7), k280=dict(k=1.4), w750=dict(wb=750 / 800), w850=dict(wb=850 / 800), nomesh=dict(mesh=False), still=dict(meetings=False)).get(var, {})
    out = fn('full', seed, st, foot, draw, var or 'main')
    if os.path.exists(out): return
    B = body(st); fine = np.load(fn('coarse', seed, st))['fine'] if seed else np.sqrt((places(B)[1] ** 2).sum(-1)) < (3 * 1.2 * 6.41 * B['Mt'] / (4 * np.pi * RHO)) ** (1 / 3)
    if var == 'wide': fine = wider(seed, st, foot, B, fine)
    x, v, m, nc, t0, info = begin(seed, B, fine); S = Run(x, v, m, nc, t0, B, None if foot == 'nopush' else foot, seed=1000 * draw + seed, **kw); name = f'{seed} body {st} {foot} draw {draw} {var}'
    print(f"{name}: {info['nfine']} light {info['nheavy']} heavy and {info['nfar']} far cold points, {info['lost']} fine blocks too far out, {info['nord']} ordinary, {info['m']:.2e}e12 per place; means of the start {info['after']}", flush=True)
    O, fell = go(S, .2 * box(B) / NG, name, ck=out + '.ck'); bk = np.concatenate(S.brk) if S.brk else np.zeros((0, 3))
    np.savez(out, **O, led=S.led, brk=bk, calm=S.calm, x=S.x.astype(np.float32), v=S.v.astype(np.float32), m=S.m, nc=nc, xb=S.xb, share=S.mb / B['Mt'], n1=len(fell['z1']), n2=len(fell['z2']), n05=len(fell['z05']), z1=fell['z1'], z2=fell['z2'], z05=fell['z05']); os.path.exists(out + '.ck') and os.remove(out + '.ck')
if __name__ == '__main__':
    a = sys.argv
    if a[1] == 'coarse': coarse(int(a[2]), int(a[3]))
    else: full(int(a[2]), int(a[3]), a[4], int(a[5]) if len(a) > 5 else 1, a[6] if len(a) > 6 else '')
