"""RGS1: why SYN15 without a reach limit reads 10.0 here and 10.7 in SDA1 (canonical). SDA1 took its noise classes from ONE forecast (h 0.2) for all three sizes; here each fit ranks its own forecast (criteria). With SDA1's choice its number must come back. Run after the real fits. python3 -B rgs1_classes.py -> rgs1_classes.out"""
from rgs1_lib import *
O = open(HERE + "/rgs1_classes.out", "w"); bad = 0
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
for foot, v in (("canonical", (10.7, 0.0313, 0.0485)), ("alt", (11.1, 0.0305, 0.0468))):
    L = Lane(foot); np = L.np; Z = np.load(f"{SC}/fc_syn15_{foot}.npz"); g = lambda h: [Z[f"0|{h}|{x}"] for x in "Fsk"]; F0, _, k0 = g(0.2); r0 = np.digitize(np.abs(F0), np.percentile(np.abs(F0[k0]), [75, 95, 99])); best = []
    for h in HS: F, s, k = g(h); L.g["bins"] = r0; A, er, ef = L.g["fit"](L.w, L.e, F, s, k, 1000, np.random.default_rng(23))[:3]; best.append(((0.55 - A) / max(er, ef), A, max(er, ef), h))
    d, A, E, h = min(best); ok = abs(d - v[0]) < 0.3; bad += not ok; P(f"{'PASS' if ok else 'FAIL'} {foot}: with SDA1's classes {d:.1f} errors (A {A:+.4f} +- {E:.4f}, height {h}); SDA1 {v[0]} (A {v[1]:+.4f} +- {v[2]:.4f})")
sys.exit(bool(bad))
