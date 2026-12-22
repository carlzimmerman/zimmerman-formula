"""MGP1 addendum A2: the blind reader's functions, 3.8 Gyr: stiffness 0.5, and ten other bootstrap draws and two simulated skies for the words near the line. python3 -B r6.py"""
from replay import *
from D import go, grade
P = np.load('P.npy', allow_pickle=True).item(); D = dirs(len(P['x']), 12); W = lambda x, v: widths(x, v, P['mt'], P['w'], D)[0][:, 0]
xs, vs, _ = run(P, S=0, T=3.8); s0 = W(xs, vs); B = dict(P); B['x'], B['v'], _ = run(P, S=0, T=3.8, back=True); sb = W(P['x'], P['v'])
SETS = (('main', 'main', 'main', {}), ('main, second sky', 'main', 'main2', {}), ('z10', 'z10', 'main', {}), ('t06', 't06', 't06', {}), ('v1500', 'v1500', 'v1500', dict(vc=1500.)), ('both', 'both', 'main', {}))
R = {n: [go(a, b, nb=300, verbose=False, seed=s, **k)[:2] for s in range(20, 25)] for n, a, b, k in SETS}
for nm, mu, ft in (('can0', 0., 'can'), ('can0.5', .5, 'can'), ('alt0', 0., 'alt'), ('alt0.5', .5, 'alt'), ('alt0.76', .76, 'alt')):
    x, v, _ = run(P, mu=mu, foot=ft, T=3.8); p = W(x, v) / s0; x, v, _ = run(B, mu=mu, foot=ft, T=3.8); pb = W(x, v) / sb; x, v, _ = run(P, mu=mu, foot=ft, T=3.8, mfix=3.); p3 = W(x, v) / s0
    r = {n: [float(grade(d, e, p)[0]) for d, e in q] for n, q in R.items()}; r['back first'] = [float(grade(d, e, pb)[0]) for d, e in R['main']]; r['m 3'] = [float(grade(d, e, p3)[0]) for d, e in R['main']]
    w = np.min([r[k] for k in r], 0); print(nm, {k: '%.2f +- %.2f' % (np.mean(x), np.std(x)) for k, x in r.items()}, 'weakest %.2f, 5 or more in %d of %d' % (w.mean(), (w >= 5).sum(), len(w)), flush=True)
