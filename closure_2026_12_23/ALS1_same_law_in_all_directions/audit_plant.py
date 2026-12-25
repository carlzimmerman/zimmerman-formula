"""Audit of RFS1 and ALS1, 24 December: effects planted in the RAW line widths, before any cleaning, cutting or choosing, then the whole program run again. python3 -B -W ignore audit_plant.py <case> -> audit_plant_<case>.out"""
from als1_lib import *; import rfs1_lib as R; case = sys.argv[1]; f0, o0 = R.fresh, R.old; pZ, pC = [CLAIM[k][0] for k in CLAIM]; amount = {"none": lambda u, x: 0 * x, "zhou": lambda u, x: np.log10(1 + .37 * (u @ pZ)), "chang": lambda u, x: np.log10(1 + .25 * (u @ pC)), "clock_up": lambda u, x: np.log10(1 + .11 * x), "clock_down": lambda u, x: -np.log10(1 + .11 * x), "crowd": None, "small": lambda u, x: np.log10(1 + .02 * x), "zhou_nocut": lambda u, x: np.log10(1 + .37 * (u @ pZ)), "none_nocut": lambda u, x: 0 * x}[case]
def put(D_):
    for d in D_.values():
        u = B.unit(d.ra, d.dec); D0 = np.asarray(cmb(d.ra, d.dec, d.cz)) / 70; D = np.maximum(D0 * 10 ** mapratio(d.ra, d.dec, D0 * 70), 5.); x = (vel(u, D) ** 2).sum(1) / 3.6e5; f = 10 ** (.22 * (amount(u, x) if amount else -.1 * crowd(d.ra, d.dec, D0, d.cz.values, arcmin=1., dv=300.)))
        for c in ("W", "W20", "W50"):
            if c in d: d[c] = d[c] * f
    return D_
R.fresh, R.old = lambda: put(f0()), lambda: put(o0()); Q = R.sets(cut=3. if 'nocut' not in case else 30.); o = []
for p in (pZ, pC): o.append(solve(*table_(Q, lambda q: [q.u @ p, q.y])[:2])[0] * np.log(10))
b, qy = solve(*table_(Q, main)[:2]); w0 = np.mean(np.abs(np.concatenate([q.e for q in Q])) > 2.99); say(f"{case:10s} D along Zhou {o[0]:+.3f}, along Chang {o[1]:+.3f}; speed b {b:+.4f} (beta {beta(b):+.3f}); crowding slope {qy:+.4f}; share of misses at the pull-in line {w0:.3f}"); save(f"audit_plant_{case}.out")
