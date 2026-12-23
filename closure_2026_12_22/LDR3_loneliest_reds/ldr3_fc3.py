#!/usr/bin/env python3
"""LDR3 addendum A2 forecast of the final look: the law must beat EVERY one of thirteen halo relations (halo_line_check/), not one simulation. Invented skies only. python3 -B ldr3_fc3.py <truth: law or a source> <samples> [error of the halos' level, 0.15] -> one line. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import sys; from ldr3_fair import *; import ldr3_fair as F
def every(y, C, f, sl=SA):
    r = {s: fair(y, C, f, sh=0., sl=sl, line=l) for s, l in SRC.items()}; D = min(j["D"] for j in r.values()); pl = next(iter(r.values()))["pl"]; ph = max(j["ph"] for j in r.values()); return ("NEITHER" if pl < .01 and ph < .01 else "ONE CURVE OF THE LAW" if D >= 9 and pl > .01 else "ORDINARY HALOS' LINE" if D <= -9 and ph > .01 else "CANNOT TELL"), D, pl, ph, r
if __name__ == "__main__":
    tr, nm = sys.argv[1].replace("_", " "), sys.argv[2]; sl = float(sys.argv[3]) if len(sys.argv) > 3 else SA; mem = {}; _s = F.simline; F.simline = lambda n, f, no="0": mem.setdefault((n, f, no), _s(n, f, no)); K = json.load(open(os.path.join(T3, "ka.json"))); K["E"] = (np.array(K["D"]) / 4.3).tolist(); C = {n: np.array(K[n]) for n in nm}; rng = np.random.default_rng(11); w, D = {}, []; f = "canonical"
    for _ in range(400):
        no = "0" if tr == "law" else rng.choice(["0", "0.1"]); u = rng.normal(0, [.05 if tr == "law" else sl, SB]); y = {}
        for n in nm:
            if tr == "law": m = np.array([np.log(.76), 0.])
            else: t = int(no == "0.1"); m = F.simline("D" if n == "E" else n, f, no)[0] + np.array([np.log(SRC[tr][2] / SRC["UniverseMachine"][2]), SRC[tr][t] - SRC["UniverseMachine"][t]])
            y[n] = u + rng.multivariate_normal(m, C[n])
        r = every(y, C, f, sl); w[r[0]] = w.get(r[0], 0) + 1; D.append(r[1])
    print(f"{'+'.join(nm):8s} level error {sl:.2f} truth {tr:20s} worst D {np.median(D):+6.1f} [{np.percentile(D, 16):+.1f}, {np.percentile(D, 84):+.1f}]  " + ", ".join(f"{k} {v / 4:.1f} %" for k, v in sorted(w.items(), key=lambda x: -x[1])), flush=True)
