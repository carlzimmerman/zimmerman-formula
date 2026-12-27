"""Why the cold matter stays away (beside LINE_BACK.md, no vote). A galaxy with the cold matter it had when alone falls into the cluster with the law off everywhere from the start: only the tide acts. And by hand, how far the galaxy's own pull reaches against the tide. python3 tide.py <canonical|alt> <mass>"""
import pathlib, sys
H = pathlib.Path(__file__).resolve().parent; av, sys.argv = sys.argv, ['x']; __file__ = str(H / 'cold_one.py'); exec(compile((H / 'cold_one.py').read_text(), __file__, 'exec')); f, x = av[1], float(av[2])
g = Galaxy(f, x, 'path'); c = cluster(f, 14.25); K = Cold(f, x, g); never = [np.interp(r, g.r, g.off) / 10**x for r in (10, 30, 100)]; r = np.geomspace(5, 1500, 600); gc = lambda D: float(c.g(np.array(D), 0) + c.g(np.array(D), 1)); m0 = np.interp(r, g.r, g.mb + K.grid()); reach = []
for D in (5000., 3000., 2000., 1500., 1000.): tide = (gc(D - 10) - gc(D + 10)) / 20; k = np.flatnonzero(G * m0 / r**3 > tide); reach.append(r[k[-1]] if len(k) else 0)
D, V, t, a = 5000., 0., 0., []
while D > 1000.:
    dt = min(.01, 4 / max(V, 1)); V += dt * gc(D); D -= V * dt; t += dt; K.move(dt, None, K.body(), c, D)
    if D < 2000.: a.append([dt, *K.inside()])
a = np.array(a); a = (a[:, :1] * a[:, 1:]).sum(0) / a[:, 0].sum(); print(f'{f} 10^{x:g}: by hand its pull beats the tide out to ' + ' '.join(f'{y:.0f}' for y in reach) + ' kpc at 5, 3, 2, 1.5, 1 Mpc from the centre (with the cold matter it starts with); fall with the law off everywhere: share of never-had-the-law back inside 10, 30, 100 kpc, 2 to 1 Mpc, ' + ' '.join(f'{y / z:.2f}' for y, z in zip(a, never)))
