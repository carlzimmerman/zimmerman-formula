"""GRH5 grade (FROZEN_CRITERIA.md section 3). python3 -B grh5_grade.py [N] -> grh5_grade.out / .json. N: only say how many runs are in. Clusters by GWP14B's score.py, groups by its groups.py, unchanged."""
import os, re, sys, json, numpy as np; import grh5_run as R; from grh5_run import path, V, NS, MM, A0; LG = []; OUT = {}
def say(x=''): print(x); LG.append(x)
have = lambda J: sum(os.path.exists(path(j)) for j in J)
if len(sys.argv) > 1: print({w: f'{have(R.jobs(w))} of {len(R.jobs(w))}' for w in ('vote', 'sabotage', 'rows')}); sys.exit()
import model as M, score as SC, groups as GG
def rd(*j): s = open(path(j)).read(); s = s[s.index('RUN'):]; g = lambda k: re.search(rf' {k}=(\S+)', s)[1]; return {**{k: float(g(k)) for k in ('OK', 'worst', 'at', 'small', 'loose', 'broken', 'healed', 'edge')}, 'sat': [float(x) for x in g('sat').split(',')]}
SC.name = lambda kind, foot, e, v: path(('c', foot, kind, e, v)); GG.fn = lambda v, st, f, e: path(('c', f, 'group%d' % st, e, v))
def clus(f, r='main'): c = {e: (SC.CC(r, f, e, 100.), SC.CC(r, f, e, 300.)) for e in (.4, .25, .6)}; return SC.word(c), c
def grp(f, r='main'): z = {e: [float(GG.miss(r, st, f, e)[0]) for st in (1, 2)] for e in (.4, .25)}; return ('agree' if all(min(v) <= .1 and max(v) >= -.1 for v in z.values()) else 'miss'), z
ctext = lambda c: '; '.join(f'{e:g}: {a[0]:+.2f} at 100, {b[0]:+.2f} at 300' for e, (a, b) in c.items()); gtext = lambda z: '; '.join(f'{e:g}: {v[0]:+.3f}, {v[1]:+.3f}' for e, v in z.items()); big = lambda q: max((x['worst'] for x in q), key=abs)
known = 'KNOWN ANSWERS: 0 FAIL' in open(R.HERE + '/grh5_known.out').read() and 'FAIL' not in open(R.HERE + '/grh5_sat_known.out').read(); OW = json.load(open(R.HERE + '/../../closure_2026_12_24/OWH1_each_halo_keeps_to_itself/owh1.json'))
def sats(p, f): S = [json.loads(l) for l in open(R.EXT + p)]; assert len(S) == 26, (p, len(S)); C = [x for x in S if x['name'] not in OW[f]['left_out']]; b = [x['name'] for x in C if x['broken']]; return ('BREAK' if len(b) >= 5 and len(b) >= len(C) / 4 else 'STRAIN' if len(b) >= 2 else 'ALLOW'), b, len(C)
for f in A0:
    say(f'\n==== {f} ===='); bad = []; ran = []; noread = []
    say('mergers')
    for m in MM:
        J = [v for v in V if v[0] == m]; q = {v: rd('m', f, *v, 'main') for v in J}; c = {v: rd('m', f, *v, 'control') for v in J}; use = [v for v in J if c[v]['OK'] == 1]; law = sum(q[v]['OK'] == 1 for v in use); one = sum(q[v]['small'] <= .05 for v in use); br = [v for v in J if q[v]['broken'] > .1]; ran += [f'merger {v}' for v in br]
        ok = len(use) >= 12 and len(use) - law <= 2 and len(use) - one <= 2 and not br; noread += [m] * (len(use) < 12); bad += [] if ok else [f'mergers of {m} Msun: on the law {law}, one halo {one}, of {len(use)}, running away {len(br)}']
        say(f"{m} Msun: on the law {law} of {len(use)}, one halo {one} of {len(use)}, running away {len(br)} of 16, largest broken share {max(x['broken'] for x in q.values()):.3f} (controls on the law {len(use)} of 16): {'HOLDS' if ok else 'does not hold'}")
        for tm in (3.3, 5.9): say(f"    merger at {tm} Gyr, histories 0 3 6 9, share 0.5 then 0.15: miss " + ' '.join('%+.3f' % q[m, i, tm, s]['worst'] for s in (.5, .15) for i in (0, 3, 6, 9)) + ' | at kpc ' + ' '.join('%.0f' % q[m, i, tm, s]['at'] for s in (.5, .15) for i in (0, 3, 6, 9)) + ' | broken ' + ' '.join('%.3f' % q[m, i, tm, s]['broken'] for s in (.5, .15) for i in (0, 3, 6, 9)) + ' | left in the smaller ' + ' '.join('%.4f' % q[m, i, tm, s]['small'] for s in (.5, .15) for i in (0, 3, 6, 9)) + ' | control ' + ' '.join('%+.3f' % c[m, i, tm, s]['worst'] for s in (.5, .15) for i in (0, 3, 6, 9)))
    say('galaxies that do not merge')
    for m in NS:
        q = [rd('g', f, m, i, 'main') for i in range(12)]; a = sum(x['OK'] == 1 for x in q); b = sum(x['OK'] == 1 for x in q[:6]); br = sum(x['broken'] > .1 for x in q); ran += [f'galaxy {m}'] * br; ok = a >= 10 and b >= 5 and not br
        if m != '6.6e10' and not ok: bad.append(f'galaxies of {m} Msun, {a} of 12')
        say(f"{m} Msun: {a} of 12 on the law, {b} of histories 0 to 5, largest broken share {max(x['broken'] for x in q):.3f}: {'HOLDS' if ok else 'does not hold'}{' (the satellites own galaxy, no vote on the law)' if m == '6.6e10' else ''} | {' '.join('%+.3f' % x['worst'] for x in q)}")
        if m == '6.6e10': ns = sum(max(x['sat']) <= .1 for x in q); bad += [] if ns >= 10 else [f'push on satellites, {ns} of 12']; say(f"      push on satellites: {ns} of 12 histories leave them alone, largest share {max(max(x['sat']) for x in q):.3f}: {'SPARED' if ns >= 10 else 'not spared'}")
    for w, p in (('touch on satellites', f'/sat_{f}_main.jsonl'), ('line 5 on satellites', f'/sat_{f}.jsonl')): a, b, n = sats(p, f); bad += [] if a == 'ALLOW' else [f'{w} {a}']; say(f"{w}: broken {len(b)} of {n} ({', '.join(b) or 'none'}): {a}")
    t5 = sats(f'/sat_{f}_five.jsonl', f); say(f"      beside, five times that wind: broken {len(t5[1])} of {t5[2]} ({', '.join(t5[1]) or 'none'}): {t5[0]}")
    w, c = clus(f); gw, gz = grp(f); bad += ([] if w == 'FITS' else ['clusters ' + w]) + ([] if gw == 'agree' else ['groups']); say(f'clusters {w}: C in errors (plus: too light) {ctext(c)}'); say(f'groups {gw}: measured over model, dex, gas alone and doubled, {gtext(gz)}')
    s = [rd(*j) for j in R.SAB if j[1] == f]; ns = sum(x['broken'] > .1 for x in s); kn = known and ns >= 3; say(f"known answer 3, healing off and the chain on: {ns} of 4 mergers of 3e11 Msun run away (broken {' '.join('%.2f' % x['broken'] for x in s)}): {'PASS' if ns >= 3 else 'FAIL'}")
    st = lambda r, m: [rd('m', f, m, i, tm, .5, r) for i in (3, 6, 9) for tm in (3.3, 5.9)]; holds = lambda q: sum(x['OK'] == 1 for x in q) >= 4 and not any(x['broken'] > .1 for x in q); base = {m: holds(st('main', m)) for m in ('1e11', '3e11')}; fr = []
    for r in R.ROWS:
        J = [j for j in R.row(r) if j[1] == f]
        if have(J) < len(J): say(f'row {r}: {have(J)} of {len(J)} runs in'); continue
        t = []; T = []
        for m in base: q = st(r, m); t += [m] * (holds(q) != base[m]); T.append(f"{m} Msun {sum(x['OK'] == 1 for x in q)} of 6 on the law, worst {big(q):+.3f}, broken to {max(x['broken'] for x in q):.3f}")
        if r not in ('fine', 'lowest'): a, b = clus(f, r), grp(f, r); t += ['clusters'] * (a[0] != w) + ['groups'] * (b[0] != gw); T.append(f'clusters {a[0]} ({ctext(a[1])}), groups {b[0]} ({gtext(b[1])})')
        say(f"row {r}: {'; '.join(T)}: {'TURNS ' + ', '.join(t) if t else 'stands'}"); fr += [r] * bool(t)
    word = 'NOT EVALUABLE' if not kn or len(noread) > 1 else 'NOT STOPPED' if ran else 'THE RUNAWAY IS STOPPED AND THE REST HOLDS' if not bad else 'STOPPED, ONE PART MISSES' if len(bad) == 1 and 'BREAK' not in bad[0] else 'STOPPED, AT A PRICE'
    OUT[f] = dict(word=word, why=bad, runaway=ran, fragile=fr); say(f"WORD {f}: {word}{' (' + '; '.join(bad) + ')' if bad else ''}{', FRAGILE (' + ', '.join(fr) + ')' if fr else ''}, one program")
say('\nGRH5; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(R.HERE + '/grh5_grade.out', 'w').write('\n'.join(LG) + '\n'); json.dump(OUT, open(R.HERE + '/grh5_grade.json', 'w'), indent=0)
