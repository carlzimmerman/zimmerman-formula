"""Second program for LINE_REAL.md: ../second_weigh.py (fixed radii, own solver) with galaxies of measured size. The seats come from galaxy.py by table; ../weigh.c finds its own by halving. python3 -W ignore second_real.py <row> [<footing>] | seats [<mass> ...]
-> _external_data/one_pull_settled_weigh/two_real_<row>.npz, laid out as ../second_weigh.py lays them out; at the end of each 'sum': pull over the law's at 15 kpc, its swing"""
import os, pathlib, sys
for v_ in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(v_, '1')
HR = pathlib.Path(__file__).resolve().parent; mine_ = sys.argv[1:]; sys.argv = ['x', 'none']; sys.path.insert(0, str(HR)); import galaxy
p = HR.parent / 'second_weigh.py'; MY_TEXT, MY_FILE = p.read_text(), __file__; __file__ = str(p); exec(compile(MY_TEXT[:MY_TEXT.index("if __name__ == '__main__' and mine[0] == 'known'")], str(p), 'exec')); __file__ = MY_FILE
BASE.update(nb=320, nd=2000, spin=.002, size=1., rest=1., seed=0); SEVEN = (10., 10.25, 10.5, 10.75, 11., 11.25, 11.5); ALL13 = tuple(np.arange(9., 12.001, .25)); NINE = (9.5, *SEVEN, 12.); GOT = []
REAL = dict(main={}, off=dict(lo=99., hi=99.), nopush=dict(push=0), wide=dict(size=1.6), small=dict(size=1 / 1.6), near=dict(rest=.5), far=dict(rest=2.), narrow=dict(wid=1 / 6, nr=260), broad=dict(wid=2 / 3), before=dict(lo=12.75, hi=13.25), v250=dict(v=250.), v350=dict(v=350.), early=dict(when=4.), late=dict(when=1.), fine=dict(nr=260),
    steps=dict(sub=32), narrow_steps=dict(wid=1 / 6, nr=260, sub=32), **{f'draw{i}': dict(seed=i) for i in (1, 2, 3)}, **{f'grain{i}': dict(seed=i, nd=6000) for i in (1, 2, 3)})      # added after the first runs, no vote: four times finer steps for matter; other draws of the cold shells' spins; the same with three times the cold shells
_weighed = weighed
def weighed(k):
    """the spin a shell gets where it turns round: enough to rest at its measured radius, by the law's pull there or all matter's, whichever is greater"""
    s = _weighed(k)
    def R(a, b):
        nonlocal s
        assert s.count(a) == 1, (s.count(a), a); s = s.replace(a, b)
    R(f'Lb[nw] = {k["spin"]!r} * pb[nw] * Rb[nw]**3', 'Lb[nw] = spin_(np.minimum(SEAT[nw], .7 * Rb[nw]), g_ * fb * mb[nw], lambda x: g_ * inside(x, Rc, dc, t, 1 - fb) / x**2)')
    R('    def self_(R, d):', f'    SEAT = galaxy.seat(fb * mb * 1e10, Mb, {k["size"]!r}, {k["rest"]!r})\n    def spin_(x, n, cold): own = n * x / (x * x + 1)**1.5; return (own + np.maximum(law(n / x**2, a0) - n / x**2, cold(x))) * (x * x + 1)**2 / x\n    def self_(R, d):')
    R('P4 = np.array([30., 100., 300., 1000.])', 'P4 = np.array([30., 100., 300., 15.])'); R('    TRACK.extend(TR);', '    TRACK.extend(TR); GOT.append(np.column_stack([fb * mb * 1e10, SEAT, Rb]));')
    R('default_rng(11)', f'default_rng({11 + k["seed"]})')
    return s
def one(j):
    f, lm, zc, o = j; k = dict(BASE, **o); av, sys.argv = sys.argv, ['x']; ns = {'__name__': 'x', 'KEEP': [], 'TRACK': [], 'GOT': [], 'Weigher': Weigher, 'galaxy': galaxy}; exec(compile(weighed(k), 'second', 'exec'), ns); sys.argv = av; J_ = (f, 10**lm, 5.41, 10., .1, 1, zc, k['nb'], k['nd'], k['nr'])
    try: o = ns['collapse'](J_)
    except (ValueError, FloatingPointError): o = (J_, None, (max((x[0] for x in ns['KEEP']), default=0) and 1 / (1 + ns['KEEP'][-1][0])) * 13.8, 0, 0, 0)
    return j, o, ns['KEEP'], ns['TRACK'], ns['GOT']
if __name__ == '__main__':
    n = mine_[0]
    if n == 'seats':
        with Pool(NW) as p_:
            for j, o, K, Tq, S_ in p_.imap(one, [(f, float(x), zg(float(x)), REAL['off']) for x in (mine_[1:] or (10, 11, 11.5)) for f in ('canonical', 'alt')], chunksize=1):
                if o[1] is None: print(j[:2], 'STOPS', o[2]); continue
                s = S_[0]; M = 10**j[1]; m, sd = o[1][1:3]; i = np.argsort(s[:, 2]); own = np.cumsum(np.diff(np.append(0, s[:, 0]))[i]); print(f'(c) program two, {j[0]}, 10^{j[1]:g} Msun: radius with a tenth, half, nine tenths, one and a half times the named mass inside: ' + '; '.join(f'{np.interp(q * M, s[:, 0], s[:, 1]):.2f} asked, {np.interp(q * M, own, s[i, 2]):.2f} today' for q in (.1, .5, .9, 1.5)) + f' | pull over the law\'s at 15 kpc {m[3]:.3f} +- {sd[3]:.3f}, 30: {m[0]:.3f}, 100: {m[1]:.3f} | {o[5]:.0f} s', flush=True)
        sys.exit()
    FT = mine_[1:] or ['canonical', 'alt']; out = {}; ms = ALL13 if n in ('main', 'off', 'nopush') else SEVEN if n[:4] in ('draw', 'grai') else NINE; tag = f'real_{n}' + ('' if len(FT) == 2 else '.' + FT[0]); print(f'== {n}: {REAL[n] or "the graded clock"}', flush=True)
    with Pool(NW) as p_:
        for j, o, K, Tq, S_ in p_.imap(one, [(f, float(x), REAL[n].get('when') or zg(x), REAL[n]) for f in FT for x in ms], chunksize=1):
            k = f'{j[0]} {j[1]:.2f}'
            if o[1] is None: print(f'[{j[0]}] 10^{j[1]:g} Msun: STOPS at {o[2]:.2f} billion years', flush=True); continue
            m, sd = o[1][1:3]; late = [t for t in Tq if t[0] > 8.6]
            for z, r, gb, gc, q, X, sw, kg in K:
                if z in (.2, 0.): out[f'{k} {z:g}'] = np.column_stack([r, gb, gc, X, q, sw, kg])
            out[f'{k} sum'] = np.array([*np.column_stack([m[:3], sd[:3]]).ravel(), *o[1][3], max(t[3] for t in late), step(K, .2), step(K, 0.), max((r[q > .5].max() if (q > .5).any() else 0) for z, r, gb, gc, q, X, sw, kg in K if z == .2), m[3], sd[3]])
            print(f'[{j[0]}] 10^{j[1]:g} Msun ({o[3]} steps, {o[4]} poor, {o[5]:.0f} s): pull over the law\'s at 15, 30, 100, 300 kpc ' + ', '.join(f'{m[i]:.2f} +- {sd[i]:.2f}' for i in (3, 0, 1, 2)) + '; turn-round of a tenth, half, whole ' + ', '.join(f'{x:.2f}' for x in o[1][3]) + f'; most pull over the larger of the two {max(t[3] for t in late):.2f}; zone ends z = 1, .5, .2, 0: ' + ', '.join(f'{edge(x[1], x[4]):.0f}' for x in K if x[0] <= 1) + f'; push from 10 kpc to the edge, as a speed: z = 0.2: {step(K, .2):.0f}, z = 0: {step(K, 0.):.0f} km/s', flush=True); np.savez_compressed(OUT / f'two_{tag}.npz', **out)
