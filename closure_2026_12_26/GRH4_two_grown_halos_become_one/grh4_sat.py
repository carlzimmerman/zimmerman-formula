"""GRH4 part 2: OWH8's satellites (every touch that line 5 allows takes the bit to the Galaxy), its program read only, in GRH3's wind of loose charge.
  python3 -W ignore -B grh4_sat.py known | run N        -> _external_data/grh4/sat_<foot>.jsonl      Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, sys, json, inspect; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); C24 = HERE + '/../../closure_2026_12_24/'; EXT = HERE + '/../../_external_data/grh4'
sys.path[:0] = [C24 + 'OWH8_the_bigger_halo_lies_lower', HERE + '/../GRH3_a_slow_touch_settles']
import owh8_sat as w8, grh3_sat as g3, numpy as np; from concurrent.futures import ProcessPoolExecutor, as_completed
w2 = w8.w2; w8.E, w8.BIN, OLD8 = EXT, EXT + '/sim', w8.E; S = inspect.getsource(w2.one); a = 'rho = lambda r, age: np.interp(r, r0, d0, right=0.)'; assert S.count(a) == 1
S3 = S.replace(a, 'rr, DD = WIND(f); DD = 2. * DD; rho = lambda r, age: np.where(np.asarray(age) < 5, np.interp(r, rr, DD[0]), np.interp(r, rr, DD[1])); H.rho = np.where(H.r <= H.edge, np.interp(H.r, rr, DD.max(0)), 0.)')
NS = vars(w2); NS['WIND'] = g3.wind; exec(S3.replace('def one(a)', 'def one3(a)'), NS)
def pth(f): return EXT + f'/sat_{f}.jsonl'
def load(f): return {json.loads(l)['name']: json.loads(l) for l in open(pth(f))} if os.path.exists(pth(f)) else {}
def one(a): w2.NS['BB'] = w8.BIN; return w2.one3(a)
if __name__ == '__main__':
    Z = [z['name'] for z in w2.o.satellites()]
    if not os.path.exists(w8.BIN): w8.build()
    if sys.argv[1] == 'known':
        O = []
        for f in w2.FT:
            old = {json.loads(l)['name']: json.loads(l) for l in open(OLD8 + f'/sat_{f}.jsonl')}; n = sorted((x['sec'], k) for k, x in old.items() if 'size' in x and x['met'] > .05)[0][1]; w2.NS['BB'] = w8.BIN; r = w2.one((f, 'joint', Z.index(n)))[1]; bad = [k for k in r if k != 'sec' and r[k] != old[n].get(k)]
            O.append(f"{'FAIL' if bad else 'PASS'}  5. OWH8's stored satellite {n}, {f}, in its own wind: {'differs in ' + ', '.join(bad) if bad else 'every number the same'}"); print(O[-1], flush=True)
        open(HERE + '/grh4_sat_known.out', 'w').write('\n'.join(O) + '\nGRH4; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled\n'); sys.exit()
    with ProcessPoolExecutor(int(sys.argv[2])) as ex:
        for x in as_completed([ex.submit(one, (f, 'joint', i)) for f in w2.FT for i, n in enumerate(Z) if n not in load(f)]): (f, s, i), r = x.result(); open(pth(f), 'a').write(json.dumps(r) + '\n'); print(f, r['name'], r.get('size'), 'BROKEN' if r['broken'] else '', flush=True)
    print('done')
