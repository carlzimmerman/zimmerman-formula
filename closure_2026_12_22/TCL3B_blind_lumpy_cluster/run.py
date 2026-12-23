"""TCL3 blind: the runs. nice python3 -B run.py SEED CASE [N] [eps] [largest step] ; CASE = ctrl, canonical_0, canonical_2, alt_0, alt_2
Saves to _external_data/tcl3b/. Prints one line of facts, appended to run.out."""
from nb import *
seed, case = int(sys.argv[1]), sys.argv[2]; N = int(sys.argv[3]) if len(sys.argv) > 3 else 112; eps = float(sys.argv[4]) if len(sys.argv) > 4 else 20.; dtm = float(sys.argv[5]) if len(sys.argv) > 5 else .01
tag = f's{seed}_{case}' + (f'_N{N}_e{eps:g}_dt{dtm:g}' if len(sys.argv) > 3 else '')
a0, tau = (None, 0.) if case == 'ctrl' else (A0[case.split('_')[0]], float(case.split('_')[1])); T0 = time.time()
x, v, m, nc, t0, link, info = start(seed, N); t1, tb = age(ZOBS), age(2.); S = Run(x, v, m, nc, a0, tau, t0, eps=eps, dtmax=dtm); p0 = (m[:, None] * v).sum(0); pin = 0. * p0
FINE = np.geomspace(10, 4000, 60); out = []
def snap():
    c, o = S.read(np.r_[RAD, FINE]); xc = S.x[:nc]; r = np.sqrt(((xc - S.body['x']) ** 2).sum(1)); near = np.where(r < 500)[0]   # densest cold place within 500 kpc: 60 kpc smoothing
    if len(near) > 5:
        T = cKDTree(xc[near]); dn = [((1 - ((xc[near[j]] - xc[near[i]]) ** 2).sum(1) / 3600) ** 2).sum() for i, j in enumerate(T.query_ball_point(xc[near], 60.))]; pk = xc[near[int(np.argmax(dn))]]
    else: pk = S.body['x']
    c2 = S.read(RAD, pk)[0]; w = r < 200; sp = np.sqrt(((S.v[:nc][w] - S.body['v']) ** 2).sum(1).mean()) * KMS if w.any() else 0
    hv = (np.sqrt((S.x[:nc] - S.body['x']) ** 2 @ np.ones(3)) < 1000)[S.m[:nc] > 2 * S.m[0]].sum() if (S.m[:nc] > 2 * S.m[0]).any() else 0
    out.append(np.r_[S.t, c, o, c2, S.body['m'], np.sqrt(((pk - S.body['x']) ** 2).sum()), sp, hv, S.body['x']])
nx = [t for t in np.arange(tb + .1, t1 - 2, .1)] + list(np.linspace(t1 - 2, t1, 41)); i = 0
while S.t < t1 - 1e-9:
    if S.body is None and S.t >= tb - 1e-9: S.startbody(.2 * link / 3)
    g = tb if S.body is None else nx[i]; S.step(g)
    if S.body and S.t >= nx[i] - 1e-9: snap(); i += 1
q = lambda s: (s.m[:, None] * s.v).sum(0) + s.body['m'] * s.body['v']; pa = np.abs(S.m[:, None] * S.v).sum() + S.body['m'] * np.abs(S.body['v']).sum()
np.savez(os.path.join(EXT, tag + '.npz'), o=np.array(out), fine=FINE, x=S.x.astype(np.float32), v=S.v.astype(np.float32), m=S.m, nc=nc, bx=S.body['x'], bv=S.body['v'], bm=S.body['m'], t=S.t)
s = f"{tag}: points {info['n']} (light cold {info['nlight']}), start mass {info['mass']:.3f} M0, excess {info['before']:.2f} -> {info['after']:.3f} (sigma {info['sigma_M0']:.2f}), lump at z 2 {S.lump:.1f}, steps {S.n}, {time.time() - T0:.0f} s; body {S.body['m'] / MT:.3f} M_t, momentum change over sum of all {np.sqrt(((q(S) - p0) ** 2).sum()) / pa:.4f}, heavy points in 1 Mpc at the end {int(out[-1][-4])}"
print(s); open(os.path.join(HERE, 'run.out'), 'a').write(s + '\n')
