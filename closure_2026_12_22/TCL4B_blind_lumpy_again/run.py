"""TCL4 blind: runs. nice python3 -B run.py SEED CASE [coarse|full] [WIDEN] ; CASE ctrl, canonical_0, canonical_2, alt_2 ...
Full runs need both coarse runs (ctrl and canonical_0). WIDEN: extra rings of neighbour blocks beyond the first (0). Appends one line to run.out."""
from lib import *
seed, case, kind = int(sys.argv[1]), sys.argv[2], sys.argv[3]; wid = int(sys.argv[4]) if len(sys.argv) > 4 else 0
name = lambda c, k: os.path.join(DATA, f's{seed}_{c}_{k}.npz'); tag = f's{seed}_{case}_{kind}' + (f'_w{wid}' if wid else ''); T0 = time.time()
fine, note = None, ''
if kind == 'full':
    fine = np.zeros((NG // 2,) * 3, bool); idx = np.argwhere(places()[2])
    for c in ('ctrl', 'canonical_0'):
        d = np.load(name(c, 'coarse')); near = ((d['x'] - d['cen']) ** 2).sum(1) < 3000. ** 2; fine[tuple(idx[near].T)] = True
    n0 = int(fine.sum()); fine = binary_dilation(fine, np.ones((3, 3, 3)), iterations=1 + wid); note = f', blocks that end within 3 Mpc {n0}, with neighbours {int(fine.sum())}'
x, v, m, nc, t0, info = start(seed, fine); a0, tau = (None, 0.) if case == 'ctrl' else (A0[case.split('_')[0]], float(case.split('_')[1])); light = m[0]
S = nb.Run(x, v, m, nc, a0, tau, t0, eps=10. if kind == 'full' else 20.); p0 = (m[:, None] * v).sum(0); t1, tb = nb.age(nb.ZOBS), nb.age(2.); out = []
print(tag, {k: (np.round(q, 4) if not isinstance(q, int) else q) for k, q in info.items()}, note, flush=True)
def snap():
    B = S.body['x']; c, _ = densest(S.x[:nc], S.m[:nc], B); r = np.sqrt(((S.x[:nc] - c) ** 2).sum(1)); q = r < 100; hv = S.m[:nc] > 1.5 * light; mc = S.m[:nc]
    out.append(np.r_[S.t, *masses(S, c), *masses(S, B), S.body['m'], np.sqrt(((c - B) ** 2).sum()), q.sum(), (mc[q & hv].sum() / max(mc[q].sum(), 1e-30)), (hv & (r < 1000)).sum(), c, B]); return c
nx = list(np.arange(tb + .2, t1 - 2, .2)) + list(np.linspace(t1 - 2, t1, 41)); i = 0; pr = 0
while S.t < t1 - 1e-9:
    if S.body is None and S.t >= tb - 1e-9: S.startbody(.2 * S1 * (1 if kind == 'full' else 2) / 3)
    S.step(tb if S.body is None else nx[i])
    if S.body and S.t >= nx[i] - 1e-9:
        cen = snap(); i += 1
        if i % 10 == 0: print(f'  t {S.t:.2f} steps {S.n} {time.time() - T0:.0f} s cold in 100 kpc {out[-1][2]:.2f} body {S.body["m"] / MT:.2f} off {np.sqrt(((cen - S.body["x"]) ** 2).sum()):.0f} kpc', flush=True)
q = (S.m[:, None] * S.v).sum(0) + S.body['m'] * S.body['v']; pa = np.abs(S.m[:, None] * S.v).sum() + S.body['m'] * np.abs(S.body['v']).sum(); O = np.array(out); e = O[-1]
np.savez(os.path.join(DATA, tag + '.npz'), o=O, x=S.x[:nc].astype(np.float32), v=S.v[:nc].astype(np.float32), xo=S.x[nc:].astype(np.float32), m=S.m, nc=nc, cen=cen, bx=S.body['x'], bm=S.body['m'], light=light)
n = 1 + 4 * len(RALL); s = (f"{tag}: points {info['n']} (fine cold {info['nfine']}, heavy cold {info['nheavy']}){note}, excess in the two balls {info['after'][0]:.6f} {info['after'][1]:.6f}, lump at z 2 {S.lump:.1f}, steps {S.n}, {time.time() - T0:.0f} s; "
     f"body {S.body['m'] / MT:.3f} M_t, {e[n + 1]:.0f} kpc from the centre; cold points in 100 kpc at the end {int(e[n + 2])}, share in heavy points {e[n + 3]:.4f} (last 2 Gyr up to {O[-41:, n + 3].max():.4f}), heavy in 1 Mpc {int(e[n + 4])}; momentum change over sum of all {np.sqrt(((q - p0) ** 2).sum()) / pa:.4f}")
print(s); open(os.path.join(ME, 'run.out'), 'a').write(s + '\n')
# TCL4B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
