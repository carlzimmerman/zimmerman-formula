"""GRH4 grade (FROZEN_CRITERIA.md section 3). python3 -B grh4_grade.py [N] -> grh4_grade.out / .json"""
import os, re, sys, json; import grh4_run as R; from grh4_run import path, V, NS, A0; LG = []; OUT = {}
def say(x=''): print(x); LG.append(x)
def rd(j): s = open(path(j)).read(); return {k: float(re.search(rf' {k}=(\S+)', s)[1]) for k in ('OK', 'worst', 'at', 'small', 'loose')}
have = lambda J: sum(os.path.exists(path(j)) for j in J)
if len(sys.argv) > 1: print({w: f'{have(R.jobs(w))} of {len(R.jobs(w))}' for w in ('vote', 'rows')}); sys.exit()
known = 'KNOWN ANSWERS: 0 FAIL' in open(R.HERE + '/grh4_known.out').read() and 'FAIL' not in open(R.HERE + '/grh4_sat_known.out').read(); OW = json.load(open(R.HERE + '/../../closure_2026_12_24/OWH1_each_halo_keeps_to_itself/owh1.json'))
for f in A0:
    say(f'\n==== {f} ===='); bad = []; noread = []
    for m in NS:
        J = [v for v in V if v[0] == m]; q = {v: rd((f, *v, 'main')) for v in J}; c = {v: rd((f, *v, 'control')) for v in J}; use = [v for v in J if c[v]['OK'] == 1]; law = sum(q[v]['OK'] == 1 for v in use); one = sum(q[v]['small'] <= .05 for v in use); miss = len(use) - min(law, one)
        ok = len(use) >= 12 and len(use) - law <= 2 and len(use) - one <= 2; noread += [m] * (len(use) < 12); bad += [] if ok else [f'{m} Msun: on the law {law}, one halo {one}, of {len(use)}']
        say(f"{m} Msun: on the law {law} of {len(use)}, one halo {one} of {len(use)} (controls on the law {len(use)} of 16): {'HOLDS' if ok else 'does not hold'}")
        for tm in (3.3, 5.9): say(f"    merger at {tm} Gyr, histories 0 3 6 9, share 0.5 then 0.15: miss " + ' '.join('%+.3f' % q[m, i, tm, s]['worst'] for s in (.5, .15) for i in (0, 3, 6, 9)) + ' | left in the smaller ' + ' '.join('%.4f' % q[m, i, tm, s]['small'] for s in (.5, .15) for i in (0, 3, 6, 9)) + ' | control ' + ' '.join('%+.3f' % c[m, i, tm, s]['worst'] for s in (.5, .15) for i in (0, 3, 6, 9)))
    n = [rd((f, *v, 'nobody')) for v in V if v[0] in ('1e10', '1e11') and v[3] == .5]; k4 = [sum(x['OK'] == 0 for x in n[a:a + 8]) for a in (0, 8)]; say(f"known answer 4, nobody goes over: off the law {k4[0]} of 8 at 1e10, {k4[1]} of 8 at 1e11 Msun, up to {max(abs(x['worst']) for x in n):.2f} dex: {'PASS' if min(k4) >= 7 else 'FAIL'}"); kn = known and min(k4) >= 7
    S = [json.loads(l) for l in open(R.EXT + f'/sat_{f}.jsonl')]; assert len(S) == 26; C = [x for x in S if x['name'] not in OW[f]['left_out']]; b = [x['name'] for x in C if x['broken']]; sw = 'BREAK' if len(b) >= 5 and len(b) >= len(C) / 4 else 'STRAIN' if len(b) >= 2 else 'ALLOW'; own = sorted(x['own'] for x in C if 'own' in x); say(f"satellites: broken {len(b)} of {len(C)} ({', '.join(b) or 'none'}): {sw}; own charge kept, least {own[0]:.2f}, middle {own[len(own) // 2]:.2f}"); bad += [] if sw == 'ALLOW' else ['satellites ' + sw]
    fr = []
    for r in list(R.ROW)[3:]:
        J = R.rowjobs(r, f)
        if have(J) < len(J): say(f'row {r}: {have(J)} of {len(J)} runs in'); continue
        T = []; t = []
        for m in ('1e11', '3e11'):
            q = [rd(j) for j in J if j[1] == m]; a = sum(x['OK'] == 1 for x in q); o = sum(x['small'] <= .05 for x in q); base = not any(x.startswith(m) for x in bad); T.append(f"{m} Msun on the law {a}, one {o} of {len(q)}, worst {max((x['worst'] for x in q), key=abs):+.3f}, most left {max(x['small'] for x in q):.3f}"); t += [m] * ((min(a, o) >= len(q) - 1) != base)
        say(f"row {r}: {'; '.join(T)}: {'TURNS ' + ', '.join(t) if t else 'stands'}"); fr += [r] * bool(t)
    w = 'NOT EVALUABLE' if not kn or len(noread) > 1 else 'THE TWO BECOME ONE' if not bad else 'ALL BUT ONE' if len(bad) == 1 and 'BREAK' not in bad[0] else 'THEY DO NOT'; OUT[f] = dict(word=w, why=bad, fragile=fr); say(f"WORD {f}: {w}{' (' + '; '.join(bad) + ')' if bad else ''}{', FRAGILE (' + ', '.join(fr) + ')' if fr else ''}, one program")
say('\nGRH4; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(R.HERE + '/grh4_grade.out', 'w').write('\n'.join(LG) + '\n'); json.dump(OUT, open(R.HERE + '/grh4_grade.json', 'w'), indent=0)
