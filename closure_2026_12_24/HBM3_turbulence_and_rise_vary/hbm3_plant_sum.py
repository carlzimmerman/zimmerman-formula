import json, glob, os, numpy as np
W = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../_external_data/hbm3"); R = [json.load(open(f)) for f in sorted(glob.glob(W + "/plant_*.json"))]; T = np.array([r["truth"]["D"] for r in R]); P = np.array([r["post"]["D"] for r in R]); b = P[:, 2] - T; sd = np.array([r["sd"] for r in R])
for r, x in zip(R, b): print(f"sky {r['k']:2d} n {r['n']} true {r['truth']['D']:+.1f} read {r['post']['D'][2]:+.3f} [{r['post']['D'][0]:+.3f}, {r['post']['D'][4]:+.3f}] off {x:+.3f} | " + " ".join(f"{k} {r['truth'][k]:.2f}->{r['post'][k][2]:.2f}" for k in ("sig", "ts", "rt", "tr", "f", "s", "q0")) + f" drift {r['diag']['drift']:.2f}")
i68 = np.mean((P[:, 1] <= T) & (T <= P[:, 3])); i95 = np.mean((P[:, 0] <= T) & (T <= P[:, 4])); m = b.mean(); sp = b.std(ddof=1)
for d in (0, -.5): print(f"true {d}: mean off {b[T == d].mean():+.3f}")
print(f"CONTROL 1: {len(R)} skies, mean off {m:+.3f} +- {sp/len(b)**.5:.3f}, spread {sp:.3f}, own error {np.median(sd):.3f}, extra scatter {max(sp**2-np.median(sd)**2,0)**.5:.3f}; in 68 {i68:.2f}, in 95 {i95:.2f} -> {'PASS' if abs(m) <= .05 and .4 <= i68 <= .95 else 'FAIL'}")
