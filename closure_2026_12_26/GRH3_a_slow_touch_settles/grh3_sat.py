"""GRH3 part 4: OWH1's 26 satellites in the wind of what GRH3's own twelve galaxies of 6.6e10 Msun leave loose (FROZEN_CRITERIA.md section 3). OWH1's program, read only.
  python3 -W ignore -B grh3_sat.py known        known answer 7: two of OWH1's stored satellites, in OWH1's own wind, with its own program
  python3 -W ignore -B grh3_sat.py run main,five N        -> _external_data/grh3/sat_<foot>_<set>.jsonl   (needs all of GRH3's galaxies of 6.6e10 Msun)
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, time, re; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(HERE, '..', '..', 'closure_2026_12_24', 'OWH1_each_halo_keeps_to_itself')]
import owh1 as w, numpy as np; from concurrent.futures import ProcessPoolExecutor, as_completed
EXT = os.path.join(HERE, '..', '..', '_external_data', 'grh3'); g, h, b, o, y1, FT = w.g, w.h, w.b, w.o, w.y1, w.FT; SETS = dict(main=2., five=10.)
def wind(f):
    """radii; loose charge, Msun/kpc^3, last 5 Gyr and the 5 before; at each the largest of the twelve histories"""
    A = []
    for i in range(12):
        s = open(f'{EXT}/runs/g_{f}_6.6e10_{i}_main.txt').read(); q = lambda k: [float(x) for x in re.search(k + r'=(\S+)', s)[1].split(',')]; A.append((q('rholate'), q('rhoearly'))); R = float(re.search(r' R=(\S+)', s)[1])
    return np.array([20, 30, 45, 60, 80, 100, R]), np.max(A, 0)
def pth(f, s): return f'{EXT}/sat_{f}_{s}.jsonl'
def load(f, s): return {json.loads(l)['name']: json.loads(l) for l in open(pth(f, s))} if os.path.exists(pth(f, s)) else {}
def one(a):
    """owh1.one with this wind; the push of the host on settled charge is none, as there"""
    f, s, i = a; z = o.satellites()[i]; H = o.Host(f); t0 = time.time(); rr, D = wind(f); D = D * SETS[s]; e = H.edge
    rho = lambda r, age: np.where(np.asarray(age) < 5, np.interp(r, rr, D[0]), np.interp(r, rr, D[1])); H.rho = np.where(H.r <= e, np.interp(H.r, rr, D.max(0)), 0.)
    q = y1.path(z, H, rho, None)
    if q is None: return a, dict(name=z['name'], broken=False, kind='not touched')
    tab, m, T, kind, near = q; hh = np.linalg.norm(tab[:, 8:11], axis=1); I = (H.r > 10) & (H.gc > 0); r = np.where(hh > 0, np.interp(-hh, -H.gc[I], H.r[I]), H.edge); y = np.concatenate([np.cumsum((.5 * (H.gc[1:] + H.gc[:-1]) * np.diff(H.r))[::-1])[::-1], [0]]); t = np.c_[tab, np.interp(r, H.r, y)]
    b.gift = lambda *x: h.A0[f]; d = h.body(z['Ms'], z['Rh'], z['sig'], t, f, N=2000, seed=1, keep=1., uh=1.1 * np.sqrt(h.G * 6.6e10 * h.A0[f]))
    d.update(name=z['name'], kind=kind, met=m, gyr=T, near=near, sec=time.time() - t0, broken=bool(b.broken(d, d['start']))); return a, {x: float('%.5g' % v) if isinstance(v, float) else v for x, v in d.items()}
if __name__ == '__main__':
    Z = [z['name'] for z in o.satellites()]
    if sys.argv[1] == 'known':
        out = []
        for f in FT:
            S = w.load(f, 'main'); n = sorted((x['sec'], k) for k, x in S.items() if 'size' in x and x['met'] > .05)[0][1]; r = w.one((f, 'main', Z.index(n)))[1]; bad = [k for k in r if k != 'sec' and r[k] != S[n].get(k)]
            out.append(f"{'FAIL' if bad else 'PASS'}  7. OWH1's stored satellite {n}, {f}, in OWH1's own wind: size {r['size']}, spread {r['sig']}, touches {r['met']}: {'differs in ' + ', '.join(bad) if bad else 'every number the same'}"); print(out[-1], flush=True)
        open(HERE + '/grh3_sat_known.out', 'w').write('\n'.join(out) + '\nGRH3; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled\n'); sys.exit()
    J = [(f, s, i) for s in sys.argv[2].split(',') for f in FT for i, n in enumerate(Z) if n not in load(f, s)]; t = time.time()
    for f in FT: rr, D = wind(f); print(f, 'loose, Msun/kpc^3, late', ' '.join('%.3g' % x for x in D[0]), '| early', ' '.join('%.3g' % x for x in D[1]), flush=True)
    with ProcessPoolExecutor(int(sys.argv[3])) as ex:
        for x in as_completed([ex.submit(one, j) for j in J]):
            (f, s, i), r = x.result(); open(pth(f, s), 'a').write(json.dumps(r) + '\n'); print(f, s, r['name'], r.get('met'), r.get('size'), 'BROKEN' if r['broken'] else '', flush=True)
    print('done %d runs in %.0f s' % (len(J), time.time() - t))
