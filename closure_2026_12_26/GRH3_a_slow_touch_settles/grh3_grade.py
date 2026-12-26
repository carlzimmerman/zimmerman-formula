"""GRH3 grade (FROZEN_CRITERIA.md section 3). python3 -B grh3_grade.py [N] -> grh3_grade.out / .json. N: only say how many runs are in. Clusters by GWP14B's score.py, groups by its groups.py, unchanged."""
import os, re, sys, json, numpy as np, grh3_run as R; from grh3_run import path, jobs, A0, NS, FEW, ROWS, H
have = lambda J: [os.path.exists(path(j)) for j in J]
if len(sys.argv) > 1: print({w: '%d of %d' % (sum(have(jobs(w))), len(jobs(w))) for w in ('vote', 'rows', 'beside')}); sys.exit()
import model as M, score as SC, groups as GG; LG = []
def say(x=''): print(x); LG.append(x)
def g(f, m, i, r='main'): s = open(path(('g', f, m, i, r))).read(); d = dict(re.findall(r'(\S+?)=(\S+)', s)); return {k: (d[k] if k in ('hist', 'lm', 'r', 'sat', 'satpush', 'rholate', 'rhoearly') else float(d[k])) for k in d}
SC.name = lambda kind, foot, e, v: path(('c', foot, kind, e, v)); GG.fn = lambda v, st, f, e: path(('c', f, 'group%d' % st, e, v))
def clus(f, r='main'): c = {}; [c.__setitem__(e, (SC.CC(r, f, e, 100.), SC.CC(r, f, e, 300.))) for e in (.4, .25, .6)]; return SC.word(c), c
def grp(f, r='main'): z = {e: [GG.miss(r, st, f, e)[0] for st in (1, 2)] for e in (.4, .25)}; ok = {e: min(v) <= .1 and max(v) >= -.1 for e, v in z.items()}; return ('agree' if all(ok.values()) else 'miss'), z
ctext = lambda c: '; '.join(f'{e:g}: {a[0]:+.1f} at 100, {b[0]:+.1f} at 300' for e, (a, b) in c.items()); gtext = lambda z: '; '.join(f'{e:g}: {v[0]:+.3f}, {v[1]:+.3f}' for e, v in z.items()); med = lambda v: float(np.median(v)); num = lambda s: [float(x) for x in s.split(',')]
known = 'KNOWN ANSWERS: 0 FAIL' in open(R.HERE + '/grh3_known.out').read() and 'FAIL' not in open(R.HERE + '/grh3_sat_known.out').read(); OW = json.load(open(R.HERE + '/../../closure_2026_12_24/OWH1_each_halo_keeps_to_itself/owh1.json'))
def touch(f, s):
    q = [json.loads(l) for l in open(R.EXT + f'/sat_{f}_{s}.jsonl')]; C = {x['name']: x for x in q if x['name'] not in OW[f]['left_out']}; b = [n for n in C if C[n]['broken']]; assert len(q) == 26; return ('BREAK' if len(b) >= 5 and len(b) >= len(C) / 4 else 'STRAIN' if len(b) >= 2 else 'ALLOW'), b, C
has = lambda f, s: os.path.exists(R.EXT + f'/sat_{f}_{s}.jsonl') and sum(1 for _ in open(R.EXT + f'/sat_{f}_{s}.jsonl')) == 26; OUT = {}
SR = '20 30 45 60 80 100 R'.split(); sat = lambda f, i, r='main': num(g(f, '6.6e10', i, r)['sat']); spared = lambda v: max(v) <= .1; ft = lambda v: ' '.join('%.3f' % x for x in v)
for f in A0:
    say(f'\n==== {f} ===='); bad = []; Q = {}
    for m in R.MS:
        q = Q[m] = [g(f, m, i) for i in range(12)]; a = sum(x['OK'] == 1 for x in q); b = sum(x['OK'] == 1 for x in q[:6]); ok = a >= 10 and b >= 5; bad += [] if ok or m == '6.6e10' else [f'galaxies of {m} Msun, {a} of 12']
        say(f"{m} Msun: {a} of 12 on the law, {b} of histories 0 to 5: {'HOLDS' if ok else 'does not hold'}{' (the satellites own galaxy, no vote on the law)' if m == '6.6e10' else ''} | worst miss by history {' '.join('%+.3f' % x['worst'] for x in q)} | at R/2 {' '.join('%+.3f' % x['half'] for x in q)} | at R {' '.join('%+.3f' % x['edge'] for x in q)}")
        say(f"      miss at the read radii, middle of 12: {' '.join('%+.3f' % med([num(x['lm'])[k] for x in q]) for k in range(11))} (at {q[0]['r'].replace(',', ' ')} kpc) | inside R: of the kind {med([x['calm'] for x in q]):.3f}, loose {med([x['loose'] for x in q]):.3f}, broken {med([x['broken'] for x in q]):.3f} (largest {max(x['broken'] for x in q):.3f}) | of the kind at 1 to 13 Gyr, middle: {' '.join('%.2f' % med([num(x['hist'])[k] for x in q]) for k in range(len(num(q[0]['hist']))))}")
        o = [('g', f, m, i, 'ordinary') for i in range(12)]
        if all(have(o)): p = [g(f, m, i, 'ordinary') for i in range(12)]; say(f"      ordinary halos from the same starts: {sum(x['OK'] == 1 for x in p)} of 12 on the law (histories 0 to 5, {sum(x['OK'] == 1 for x in p[:6])}); worst {' '.join('%+.3f' % x['worst'] for x in p)} | cold mass of this law over theirs inside 2R {med([x['m2'] / y['m2'] for x, y in zip(q, p)]):.2f}, 3R {med([x['m3'] / y['m3'] for x, y in zip(q, p)]):.2f}")
    V = [sat(f, i) for i in range(12)]; ns = sum(map(spared, V)); so = ns >= 10; bad += [] if so else [f'push on satellites, {ns} of 12']
    say(f"satellites, a galaxy of 6.6e10 Msun: {ns} of 12 histories leave them alone (line 0.10): {'SPARED' if so else 'not spared'} | largest share of the host's push by history {ft(max(v) for v in V)}")
    say('      by place (' + ' '.join(SR) + ' kpc), middle of 12: ' + ft(med([v[k] for v in V]) for k in range(7)) + '; largest: ' + ft(max(v[k] for v in V) for k in range(7)) + '; the push itself, with its threshold, largest: ' + ft(max(num(g(f, '6.6e10', i)['satpush'])[k] for i in range(12)) for k in range(7)))
    tw, tb, C = touch(f, 'main'); bad += [] if tw == 'ALLOW' else ['touch on satellites ' + tw]; a = [x for x in C.values() if 'size' in x]
    say(f"satellites run in the loose charge of these galaxies: broken {len(tb)} of {len(C)} ({', '.join(tb) or 'none'}): {tw}; left out as in OWH1 {', '.join(OW[f]['left_out'])} | touches per bit {min(x['met'] for x in a):.2f} to {max(x['met'] for x in a):.2f}, middle {med([x['met'] for x in a]):.2f}; size over start {min(x['size'] for x in a):.2f} to {max(x['size'] for x in a):.2f}; own charge kept, least {min(x['own'] for x in a):.2f}, middle {med([x['own'] for x in a]):.2f}")
    if has(f, 'five'): t5 = touch(f, 'five'); say(f"row five times that wind: broken {len(t5[1])} ({', '.join(t5[1]) or 'none'}): {t5[0]}")
    for m in ('1e7', '1e8'):
        if all(have([('g', f, m, i, 'main') for i in range(12)])): q = [g(f, m, i) for i in range(12)]; say(f"beside, small galaxies of {m} Msun: {sum(x['OK'] == 1 for x in q)} of 12 on the law, worst {max((x['worst'] for x in q), key=abs):+.3f}; settled at 1 to 13 Gyr, least of 12: {' '.join('%.2f' % min(num(x['hist'])[k] for x in q) for k in range(len(num(q[0]['hist']))))}")
    w, c = clus(f); gw, gz = grp(f); bad += ([] if w == 'FITS' else ['clusters ' + w]) + ([] if gw == 'agree' else ['groups']); say(f'clusters {w}: C in errors (plus: too light) {ctext(c)}'); say(f'groups {gw}: measured over model, dex, gas alone and doubled, {gtext(gz)}')
    say('      share of all charge that has turned and is broken: ' + '; '.join(f"{k} {e:g} {np.load(path(('c', f, k, e, 'main')))['eng'][-1][7]:.2f}" for k in ('XCOP', 'CLASH', 'group1', 'group2') for e in (.4, .25)))
    if all(have([('c', f, k, e, 'ordinary') for e in (.4, .25, .6) for k in ('XCOP', 'CLASH')])): a, b = clus(f, 'ordinary'), grp(f, 'ordinary'); say(f'      ordinary halos: clusters {a[0]}, {ctext(a[1])}; groups {b[0]}, {gtext(b[1])}')
    frag = ['five times the wind'] if has(f, 'five') and touch(f, 'five')[0] != tw else []; main = {m: sum(Q[m][i]['OK'] == 1 for i in FEW) >= 3 for m in ('1e11', '3e11')}
    for r in ROWS + ('nowall',):
        J = [('g', f, m, i, r) for m in ('1e11', '3e11') for i in FEW] + [j for j in R.CL(r) if j[1] == f and r != 'fine'] + [('g', f, '6.6e10', i, r) for i in FEW]
        if not all(have(J)): say(f'row {r}: {sum(have(J))} of {len(J)} runs in'); continue
        t = []; T = [];
        for m in ('1e11', '3e11'): n = sum(g(f, m, i, r)['OK'] == 1 for i in FEW); T += [f'{m}: {n} of 4']; t += [m] if (n >= 3) != main[m] else []
        v = [sat(f, i, r) for i in FEW]; n = sum(map(spared, v)); T += [f'satellites: {n} of 4']; t += ['satellites'] if (n >= 3) != (sum(spared(V[i]) for i in FEW) >= 3) else []
        a, b = ((w, c), (gw, gz)) if r == 'fine' else (clus(f, r), grp(f, r)); t += ['clusters'] * (a[0] != w) + ['groups'] * (b[0] != gw); say(f"row {r}: {', '.join(T)} ({' '.join('%+.3f' % g(f, m, i, r)['worst'] for m in ('1e11', '3e11') for i in FEW)}; largest share {ft(max(x) for x in v)}){'; no clusters or groups in this row' if r == 'fine' else f'; clusters {a[0]} ({ctext(a[1])}); groups {b[0]} ({gtext(b[1])})'}: {'TURNS ' + ', '.join(t) if t else 'stands'}"); frag += [r] * (bool(t) and r in ROWS)
    word = 'NOT EVALUABLE' if not known else 'IT MAKES THE HALOS AND SPARES THE SATELLITES' if not bad else 'ALL BUT ONE' if len(bad) == 1 and 'SHUT' not in bad[0] and 'BREAK' not in bad[0] else 'IT DOES NOT'; OUT[f] = dict(word=word, why=bad, fragile=frag); say(f"WORD {f}: {word}{' (' + '; '.join(bad) + ')' if bad else ''}{', FRAGILE (' + ', '.join(frag) + ')' if frag else ''}, one program")
say('\nGRH3; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(R.HERE + '/grh3_grade.out', 'w').write('\n'.join(LG) + '\n'); json.dump(OUT, open(R.HERE + '/grh3_grade.json', 'w'), indent=0)
