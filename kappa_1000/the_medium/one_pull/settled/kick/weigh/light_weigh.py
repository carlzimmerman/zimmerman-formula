"""L of LINE_WEIGH.md: light round lone galaxies. ../../light_settled.py as it stands (WLS1's sums, G1 and G2), with the runs of runs_weigh.py and the light from the runs' own pull (ordinary, cold, the law's extra; the push acts on matter, not on light). python3 -W ignore -B light_weigh.py canonical | alt [<rows>]"""
import pathlib, sys
HW = pathlib.Path(__file__).resolve().parent; HS_ = HW.parents[1]; t = (HS_ / 'light_settled.py').read_text(); WANT = sys.argv[2:]; sys.argv = sys.argv[:2]
def R(a, b):
    global t
    assert t.count(a) == 1, (t.count(a), a); t = t.replace(a, b)
R("/ 'one_pull_settled'; RUN", "/ 'one_pull_settled_weigh'; RUN"); R("SETTLED-MATTER CLOCK'", "CLOCK THAT WEIGHS'"); R("SH = (5.41, 29.)", "SH = (5.41,)"); R("S6 {w}", "L {w}")
R("RUN = {q.stem[5:]: dict(np.load(q)) for q in LS.glob('runs_*.npz')}", "RUN = {q.stem[5:]: dict(np.load(q)) for q in LS.glob('runs_*.npz') if q.stem[5:] not in ('shells', 'off', 'heavy', 'compact_heavy')}; RUN = {n: q for n, q in RUN.items() if any(k.startswith(WHO) for k in q)}")
i, j = t.index("V = {'': {}, "), t.index("B_ = {"); VOTE = {'reading twice as sharp': 'narrow', 'reading half as sharp': 'broad', 'step of the page before': 'before', 'kick 250 km/s': 'v250', 'kick 350 km/s': 'v350', 'gathered near z = 4': 'early', 'gathered near z = 1': 'late', 'twice the clock shells': 'fine'}; BESIDE = {'NO VOTE: without the new push': 'nopush', 'NO VOTE: galaxies as compact as real ones': 'compact', 'NO VOTE: compact, without the new push': 'compact_nopush', "NO VOTE: compact, no such switch (the kick's clock)": 'compact_off', 'NO VOTE: compact, reading twice as sharp': 'compact_narrow', 'NO VOTE: compact, four times the shells': 'compact_shells', 'NO VOTE: inner half compact, outer half spread out': 'mixed', 'NO VOTE: middling size': 'middling', 'NO VOTE: compact, momentum shared': 'compact_share', 'NO VOTE: momentum shared': 'main_share', 'NO VOTE: inner half compact, momentum shared': 'mixed_share', 'NO VOTE: compact, step of the page before': 'compact_before'}
V_ = {'': dict(run='main', own=True), **{n: dict(run=r, own=True) for n, r in {**VOTE, **BESIDE}.items()}, "NO VOTE: as the kick's page weighs it (measured star mass where the place is lit, all matter elsewhere)": dict(run='main'), 'NO VOTE: compact, weighed that way': dict(run='compact')}
t = t[:i] + "V = {n: k for n, k in V_.items() if k['run'] in RUN and (not WANT or k['run'] in WANT or not n)}\n" + t[j:]
R("' not in n)\n        P(f'  [{ft}", "' not in n and 'NO VOTE' not in n)\n        P(f'  [{ft}")
GAP = '''
for n_ in RUN:      # a place counts as lit by the switch and the settled state together
    M_ = np.load(LS / f'more_{n_}.npz')
    for k_ in RUN[n_]:
        if k_ in M_: RUN[n_][k_][:, 4] = M_[k_][:, 4] * M_[k_][:, 6]
def rings(foot, share, lm, run='main', z='02', own=False, _r=rings, **kw):
    if own: return _r(foot, share, lm, run, z, own=True)
    D = RUN[run][f'{foot} {share:g} {lm:.3f} {z}']; rr, gb, gc, X, q, re = D.T; mean = 4 * np.pi / 3 * RHO0 * (1 + ZL[z])**3; r = np.unique(np.r_[np.geomspace(.5, max(re[0], 3.), 600), rr[rr > re[0]]]); al = np.exp(np.interp(np.log(r), np.log(rr), np.log(np.maximum((gb + gc) * KU * rr**2 / G, 1.)))); M = np.where((r <= re[0]) & (np.interp(r, rr, q) > .5), r**2 * pull(10**lm, r, A0K[foot], True) / G, al); k = r < 2e4; return ring(project(r[k], (M - mean * r**3)[k]))
'''
R("V = {n: k for n, k in V_", GAP + "V = {n: k for n, k in V_"); __file__ = str(HS_ / 'light_settled.py'); exec(compile(t, 'light_settled', 'exec'))
