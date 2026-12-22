"""MGP1 addendum A1: the blind reader's own replay and grade with 3.8 Gyr, forward and backward-then-forward. Uses its functions unedited."""
from replay import *
from D import go, grade
P = np.load('P.npy', allow_pickle=True).item(); D = dirs(len(P['x']), 12); W = lambda x, v: widths(x, v, P['mt'], P['w'], D)[0][:, 0]
f = np.load('D_main.npz'); xs, vs, _ = run(P, S=0, T=3.8); s0 = W(xs, vs); B = dict(P); B['x'], B['v'], _ = run(P, S=0, T=3.8, back=True); sb = W(P['x'], P['v'])
rows = {'main': (f['D'], f['e'])}
for n, a, b, k in (('z10', 'z10', 'main', {}), ('t06', 't06', 't06', {}), ('v1500', 'v1500', 'v1500', dict(vc=1500.)), ('both', 'both', 'main', {})): D_, e_, _, _ = go(a, b, nb=200, verbose=False, **k); rows[n] = (D_, e_)
print('no push', {n: round(float(grade(d, e, np.ones(4))[0]), 2) for n, (d, e) in rows.items()}, 'three inner rings', {n: round(float(grade(d[:3], e[:3], np.ones(3))[0]), 2) for n, (d, e) in rows.items()}, flush=True)
for n, mu, ft in (('can0', 0., 'can'), ('can0.95', .95, 'can'), ('can2', 2., 'can'), ('can3.5', 3.5, 'can'), ('alt0', 0., 'alt'), ('alt0.76', .76, 'alt'), ('alt2', 2., 'alt'), ('alt3.5', 3.5, 'alt')):
    x, v, _ = run(P, mu=mu, foot=ft, T=3.8); p = W(x, v) / s0; x, v, _ = run(B, mu=mu, foot=ft, T=3.8); pb = W(x, v) / sb; x, v, _ = run(P, mu=mu, foot=ft, T=3.8, mfix=3.); p3 = W(x, v) / s0
    r = {k: float(grade(d, e, p)[0]) for k, (d, e) in rows.items()}; r['back first'] = float(grade(f['D'], f['e'], pb)[0]); r['m 3'] = float(grade(f['D'], f['e'], p3)[0]); w = min(r, key=r.get); q = min(float(grade(d[:3], e[:3], p[:3])[0]) for d, e in rows.values())
    print(n, 'p', np.round(p, 3), {k: round(x, 2) for k, x in r.items()}, 'weakest', w, round(r[w], 2), 'three inner rings, weakest data row', round(q, 2), flush=True)
