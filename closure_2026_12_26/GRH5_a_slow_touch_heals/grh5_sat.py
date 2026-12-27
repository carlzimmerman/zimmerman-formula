"""GRH5 part 4: GRH3's satellites (touch of loose charge) and GRH4's (every touch that line 5 allows), both programs read only, in the wind of GRH5's own galaxies of 6.6e10 Msun.
  python3 -W ignore -B grh5_sat.py known | run N   -> _external_data/grh5v/sat_<foot>_{main,five}.jsonl and sat_<foot>.jsonl       Information only; adopts nothing; footings never pooled"""
import os, sys, json, shutil; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); X = HERE + '/../../_external_data/'; EXT = X + 'grh5v'; sys.path[:0] = [HERE + '/../GRH3_a_slow_touch_settles', HERE + '/../GRH4_two_grown_halos_become_one']
import grh3_sat as A, grh4_sat as B; from concurrent.futures import ProcessPoolExecutor, as_completed
A.EXT = EXT; B.EXT = EXT; B.w8.E = EXT; B.w8.BIN = EXT + '/sim'                           # wind(f) reads A.EXT/runs/g_<foot>_6.6e10_<i>_main.txt
Z = [z['name'] for z in A.o.satellites()]
def three(a): return ('three', *A.one(a))
def four(a): return ('four', *B.one(a))
if __name__ == '__main__':
    if not os.path.exists(B.w8.BIN): shutil.copy2(X + 'grh4/sim', B.w8.BIN)
    if sys.argv[1] == 'known':
        O = []
        for f in A.FT:
            S = A.w.load(f, 'main'); n = sorted((x['sec'], k) for k, x in S.items() if 'size' in x and x['met'] > .05)[0][1]; r = A.w.one((f, 'main', Z.index(n)))[1]; bad = [k for k in r if k != 'sec' and r[k] != S[n].get(k)]; O.append(f"{'FAIL' if bad else 'PASS'}  4. OWH1's stored satellite {n}, {f}: {'differs in ' + ', '.join(bad) if bad else 'every number the same'}"); print(O[-1], flush=True)
            old = {json.loads(l)['name']: json.loads(l) for l in open(B.OLD8 + f'/sat_{f}.jsonl')}; n = sorted((x['sec'], k) for k, x in old.items() if 'size' in x and x['met'] > .05)[0][1]; B.w2.NS['BB'] = B.w8.BIN; r = B.w2.one((f, 'joint', Z.index(n)))[1]; bad = [k for k in r if k != 'sec' and r[k] != old[n].get(k)]; O.append(f"{'FAIL' if bad else 'PASS'}  4. OWH8's stored satellite {n}, {f}: {'differs in ' + ', '.join(bad) if bad else 'every number the same'}"); print(O[-1], flush=True)
        open(HERE + '/grh5_sat_known.out', 'w').write('\n'.join(O) + '\nGRH5; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled\n'); sys.exit()
    with ProcessPoolExecutor(int(sys.argv[2])) as ex:
        J = [ex.submit(three, (f, s, i)) for s in ('main', 'five') for f in A.FT for i, n in enumerate(Z) if n not in A.load(f, s)] + [ex.submit(four, (f, 'joint', i)) for f in A.FT for i, n in enumerate(Z) if n not in B.load(f)]
        for x in as_completed(J):
            w, (f, s, i), r = x.result(); open(A.pth(f, s) if w == 'three' else B.pth(f), 'a').write(json.dumps(r) + '\n'); print(w, f, s, r['name'], r.get('size'), 'BROKEN' if r['broken'] else '', flush=True)
    print('done')
