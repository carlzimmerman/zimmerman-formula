"""K6 of LINE_KICK.md: the light of the settled-matter clock with the kick at its edge. ../light_settled.py as it stands (WLS1's sums, G1 and G2), only with the zones of runs_kick.py. python3 -W ignore -B light_kick.py canonical | alt   (add beside: rows with no vote)"""
import pathlib, sys
HK = pathlib.Path(__file__).resolve().parent; t = (HK.parent / 'light_settled.py').read_text()
def R(a, b):
    global t
    assert t.count(a) == 1, (t.count(a), a); t = t.replace(a, b)
R("/ 'one_pull_settled'; RUN", "/ 'one_pull_settled_kick'; RUN"); R("'gathered near z = 4': dict(run='early')", "'HALF the kick (of v_k^2)': dict(run='half'), 'TWICE the kick (of v_k^2)': dict(run='twice'), 'gathered near z = 4': dict(run='early')"); R("SETTLED-MATTER CLOCK'", "SETTLED CLOCK WITH ITS KICK'")
a, b = t.index("B_ = {"), t.index("if MEND: V"); t = t[:a] + "B_ = {'100 times the mean': dict(run='n100'), '500 times the mean': dict(run='n500'), **{f'{v} km/s, no price asked': dict(run=f'alone{v}') for v in (100, 200, 400, 600)}, **{f'{v} km/s, price asked': dict(run=f'wide{v}') for v in (300, 450)}}\nB_ = {n: k for n, k in B_.items() if any(q.startswith(WHO) for q in RUN[k['run']])}      # the grids without a vote are canonical alone, but for the wide ones\n" + t[b:]
R("    for sh in (8., 12., 18.): F.clock(f'{ft} {sh:g} ', ft, sh, run='shares'); nm.append(f'{ft} {sh:g} ')\n", ""); R("for sh in (5.41, 8., 12., 18., 29.)", "for sh in SH")
# where the law stays off inside the zone the pull is ordinary gravity's with all the matter (LINE_KICK, K6): ../light/light.py's rings() with the zone's OUTER edge and the runs' own pull in every gap; with no gap it gives the same number
GAP = '''
def rings(foot, share, lm, run='main', z='02', edge=1., own=False, lump=False, push=True, far=None, bare=False, _r=rings):
    D = RUN[run][f'{foot} {share:g} {lm:.3f} {z}']; rr, gb, gc, X, q, re = D.T; on = np.nonzero(q > .5)[0]; off = (q <= .5) & (np.arange(len(q)) < (on[-1] if len(on) else 0))
    if not off.any() or far is not None or lump: return _r(foot, share, lm, run, z, edge, own, lump, push, far, bare)
    out = (rr[on[-1]] + rr[min(on[-1] + 1, len(rr) - 1)]) / 2 * edge; mean = 4 * np.pi / 3 * RHO0 * (1 + ZL[z])**3; r = np.unique(np.r_[np.geomspace(.5, out, 600), rr[rr > out]]); al = np.exp(np.interp(np.log(r), np.log(rr), np.log(np.maximum((gb + gc) * KU * rr**2 / G, 1.)))); inn = r <= out; law_ = inn & (np.interp(r, rr, q) > .5)
    M = np.where(law_, r**2 * pull(10**lm, r, A0K[foot], push) / G, al)
    if own: M = np.where(inn, np.interp(r, rr, (gb + gc + X) * KU * rr**2 / G), al)
    k = r < 2e4; return ring(project(r[k], (M - mean * r**3)[k]))
'''
R("V = {'': {}, ", GAP + "V = {'': {}, "); __file__ = str(HK.parent / 'light_settled.py'); exec(compile(t, 'light_settled', 'exec'))
