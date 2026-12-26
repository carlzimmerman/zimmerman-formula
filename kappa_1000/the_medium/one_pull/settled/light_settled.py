"""S6 of LINE_SETTLED.md: the light of the settled-matter clock against WLS1's. Uses ../light/light.py as it stands (WLS1's own sums, its averaging, G1 and G2), only with the zones of runs.py. python3 -W ignore -B light_settled.py canonical | alt   (add beside: rows with no vote; add mended: the clock with both repairs)"""
import pathlib, sys
HS = pathlib.Path(__file__).resolve().parent; WHO, BES, MEND = sys.argv[1], 'beside' in sys.argv, 'mended' in sys.argv; __file__ = str(HS.parent / 'light' / 'light.py'); _t = pathlib.Path(__file__).read_text(); sys.argv = ['light.py', 'none']; exec(compile(_t[:_t.index("if __name__ == '__main__' and MODE == 'checks'")], 'light', 'exec'))
LS = HS.parents[3] / '_external_data' / 'one_pull_settled'; RUN = {q.stem[5:]: dict(np.load(q)) for q in LS.glob('runs_*.npz')}
def fill(n, D):
    """a run with no answer: the other footing's run of the same mass (their zones agree to the last digit printed), else the next mass with radii and pulls scaled by mass^(1/3)"""
    LM = D['lm']; sh = sorted({k.split()[1] for k in D if k != 'lm'}); fs = sorted({k.split()[0] for k in D if k != 'lm'})
    for f in fs:
        for s in sh:
            for i, x in enumerate(LM):
                for z in ('02', '0'):
                    k = f'{f} {s} {x:.3f} {z}'
                    if k in D: continue
                    o = [g for g in fs if f'{g} {s} {x:.3f} {z}' in D]
                    if o: D[k] = D[f'{o[0]} {s} {x:.3f} {z}']; print(f'  ({n}: {k} filled from {o[0]})'); continue
                    j = min((j for j in range(len(LM)) if f'{f} {s} {LM[j]:.3f} {z}' in D), key=lambda j: abs(j - i)); c = 10**((x - LM[j]) / 3); D[k] = D[f'{f} {s} {LM[j]:.3f} {z}'] * np.array([c, c, c, c, 1, c]); print(f'  ({n}: {k} filled from log mass {LM[j]:.3f})')
for n_, D_ in RUN.items(): fill(n_, D_)
for D_ in RUN.values():
    for k_ in D_:
        if k_ != 'lm': D_[k_] = D_[k_].copy(); D_[k_][:, 5] = np.maximum(D_[k_][:, 5], 2.)      # a zone that has shut itself off: end it at 2 kpc
V = {'': {}, 'zone ends 0.8 times as far': dict(edge=.8), 'zone ends 1.25 times as far': dict(edge=1.25), 'gathered near z = 4': dict(run='early'), 'gathered near z = 1': dict(run='late'), "the runs' own ordinary matter": dict(own=True), 'nothing outside but the lump': dict(lump=True), 'as at z = 0': dict(z='0'), 'PUSH OFF, zone to 5 Mpc (sabotage)': dict(push=False, far=5000.)}
B_ = {'push off, zone the same': dict(push=False), 'both repairs (stays settled, cold pull counted first)': dict(run='both'), '100 times the mean': dict(run='n100'), '500 times the mean': dict(run='n500'), '1,000 times the mean': dict(run='n1000'), '200 times the mean of its own time': dict(run='own'), "the whole pull's tide": dict(run='pull')}
if MEND: V = {n: dict(kw, run='both') for n, kw in V.items() if 'gathered' not in n}      # its zones: runs.py both
ft = WHO; F = Fd(); m = F.tm(); nm = [f'law {ft}', 'simulated', 'halo by spin, ended']; SH = (5.41, 29.)
for sh in SH:
    for n, kw in (B_ if BES else V).items(): F.clock(f'{ft} {sh:g} {n}', ft, sh, **kw); nm.append(f'{ft} {sh:g} {n}')
if BES:
    F.clock(f'{ft} 5.41 ', ft, 5.41); F.clock(f'{ft} 29 ', ft, 29.); nm += [f'{ft} 5.41 ', f'{ft} 29 ']
    for sh in (8., 12., 18.): F.clock(f'{ft} {sh:g} ', ft, sh, run='shares'); nm.append(f'{ft} {sh:g} ')
F.T['same'] = F.smear(lawlight(lawmass(F.s, ft), ft), lawlight(lawmass(F.s, ft), ft)); nm.append('same'); B = F.sums(nm); r2 = main(B, m, (0, 1)); P(f"[{ft}] K1 both near {r2['near']:.3f} far {r2['far']:.3f} Q {r2['Q']:.2f}; my averaging over WLS1's for the law: " + ' '.join(f'{x:.3f}' for x in tmpl(B, m, (0, 1), ALL, nm.index('same'))))
gh = grade(B, m, 2); P('  ' + line(gh, 'ordinary halo by spin')); P('  ' + line(grade(B, m, 0), 'law to 1 Mpc')); P('  light, rings 45 to 1000 kpc:     ' + ' '.join(f'{a:+.2f}({b:.2f})' for a, b in zip(gh['v'], gh['e'])))
show = lambda g, t: P('    ' + line(g, f'{t:36s}') + ';  rings ' + ' '.join(f'{a:+.2f}' for a in g['y']))
if BES:
    for sh in (5.41, 8., 12., 18., 29.): show(grade(B, m, nm.index(f'{ft} {sh:g} ')), f'cold {sh:g} times')
    for sh in SH:
        P(f'  == cold {sh:g}, no vote'); [show(grade(B, m, nm.index(f'{ft} {sh:g} {n}')), n) for n in B_]
else:
    for sh in SH:
        k = nm.index(f'{ft} {sh:g} '); g = grade(B, m, k); w = word(g); ch = []; P(f'  == cold {sh:g} times the ordinary matter'); show(g, 'SETTLED-MATTER CLOCK'); P(f"      near {g['near']:.2f} of the law's; chi-square less the ordinary halo's {g['chi'] - gh['chi']:+.1f}")
        rows = {'new alone': grade(B, m, k, (0,)), 'old alone': grade(B, m, k, (1,)), 'log star mass below 10.4': grade(B, m, k, cl=(0, 1, 2)), 'log star mass above 10.4': grade(B, m, k, cl=(3, 4, 5)), 'nothing taken off for around': grade(B, m, k, b=0.), 'around counted twice': grade(B, m, k, b=2 * g['r']['b'])}
        for n, sk in (('KiDS alone', SKY[:1]), ('DECADE alone', SKY[1:])): rows[n] = grade(F.sums(nm, skies=sk), m, k)
        for n in V:
            if n: rows[n] = grade(B, m, nm.index(f'{ft} {sh:g} {n}'))
        for n, q in rows.items(): show(q, n); ch += [n] * (word(q) != w and 'sabotage' not in n)
        P(f'  [{ft}, cold {sh:g}] S6 {w}' + (f', FRAGILE: {", ".join(ch)}' if ch else ', no row changes it'))
