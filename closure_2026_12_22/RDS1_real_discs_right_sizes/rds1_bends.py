"""RDS1 step 3: every bend the fits need, at the right sizes. python3 -B rds1_bends.py <foot> <h> -> _external_data/rds1/bends_<foot>_<h>.npz, one line per halo in rds1_bends_<foot>_<h>.out. Reads no measured warp.
Halos: table = Desmond and Ferreira's; c1 to c5 = the counted halo times TTG1's five amounts; t0.7, t0.5, t0.35 = the table's halo thinned at unchanged size; size08, mass2 = table's halo with discs 0.8 times as large, own mass x 2."""
from rds1_lib import *; import time; t0 = time.time(); foot, h = sys.argv[1], float(sys.argv[2]); O = open(os.path.join(HERE, f"rds1_bends_{foot}_{h}.out"), "w"); out = {}
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
Bo = np.load(ED + "/bend.npz"); Mc, Rc, rc = counted(); J = [("table", M0, R0, rs0, {})] + [(f"c{j+1}", a * Mc, Rc, rc, {}) for j, a in enumerate(AMOUNT[foot])] + [(f"t{s}", s * M0, R0, rs0, {}) for s in (0.7, 0.5, 0.35)] + [("size08", M0, R0, rs0, dict(sz=0.8)), ("mass2", M0, R0, rs0, dict(ms=2.0))]; q3 = lambda v: np.percentile(v, [16, 50, 84])
P(f"{foot}, height {h}: R_d {q3(size(KAP[h])).round(2)} kpc, q {q3(qof(foot, Mb, size(KAP[h]))).round(2)}; counted cold mass over the table's halo mass {q3(Mc/M0).round(2)}")
for nm, M, R2, rs, kw in J:
    out[f"top|{nm}"] = largest(Mb * kw.get("ms", 1), size(KAP[h] / kw.get("sz", 1)), M, R2, rs)
    for g in (0.5, 1.0):
        b = bends(foot, h, g, M, R2, rs, **kw); out.update({f"{nm}|{g}|{k}": v for k, v in b.items()}); P(f"{nm:7s} slope {g}: w1 per 1e-12 m/s^2, median: rigid {np.median(b['rigid'])*1e-12:.2e} live 1 {np.median(b['live1'])*1e-12:.2e} live 2 {np.median(b['live2'])*1e-12:.2e}; over SYN14's stored bend: rigid {np.median(b['rigid']/Bo[f'{foot}|{g}|rigid']):.2f}, live 1 {np.median(b['live1']/Bo[f'{foot}|{g}|live']):.2f}; not balanced {np.sum(~b['ok1'])}, {np.sum(~b['ok2'])}; not finite {np.sum(~np.isfinite(b['live1']+b['live2']+b['rigid']))}")
np.savez(os.path.join(XD, f"bends_{foot}_{h}.npz"), **out); P(f"[{time.time()-t0:.0f} s]")
