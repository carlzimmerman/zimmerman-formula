"""SKM1 information (POST HOC, written after the word was read; no word): which KEEP systems block the best keys."""
import json, math, itertools, numpy as np, os
HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "skm1.json")))
EXP = [-2, -1, -0.5, 0, 0.5, 1, 2]
K = [k for k in itertools.product(EXP, EXP, EXP) if k != (0, 0, 0)]
out = []
for f in ("canonical", "alt"):
    S = d["footings"][f]["systems"]
    L = np.array([[math.log10(s["A"]), math.log10(s["B"]), math.log10(s["C"])] for s in S])
    LX = np.einsum("kj,ij->ki", np.array(K, float), L)
    lab = np.array([s["lab"] for s in S]); sw, kp = lab == "SWEEP", lab == "KEEP"
    m = LX[:, sw].min(1) - LX[:, kp].max(1)
    out.append(f"--- {f}")
    for i in np.argsort(-m)[:5]:
        thr = LX[i, sw].min()
        blk = [(S[j]["name"], S[j]["kind"], round(float(LX[i, j] - thr), 3)) for j in np.where(kp)[0] if LX[i, j] >= thr]
        kinds = {}
        for _, kd, _ in blk: kinds[kd] = kinds.get(kd, 0) + 1
        out.append(f"  key {' '.join(f'{n}^{e:g}' for n, e in zip('ABC', K[i]) if e)}: margin {m[i]:+.3f}; KEEP systems at or above the lowest SWEEP: {len(blk)} {kinds}")
        out.append("     " + ", ".join(f"{n} ({kd}, +{v})" for n, kd, v in sorted(blk, key=lambda x: -x[2])[:8]))
    sws = [(S[j]["name"], [round(float(x), 2) for x in L[j]]) for j in np.where(sw)[0]]
    out.append(f"  SWEEP systems log (A, B, C): {sws}")
open(os.path.join(HERE, "skm1_blockers_info.out"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
