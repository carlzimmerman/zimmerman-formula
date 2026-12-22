"""WGH1 step 6: the word at mu_K 0 (and no slow fall) for every row of section 6, readings (i) and (ii). python3 -B wgh1_rows.py -> wgh1_rows.out"""
from wgh1_score import *
if __name__ == "__main__":
    J = json.load(open(HERE + "/wgh1_real.json")); J.pop("ring"); z = np.load(OUTD + "/score.npz"); D, p = z["D"], np.log(z["p"]); lp = p - p[:, :, :1]; K = [(f, "main", m, J[r]["alpha"]) for r in J for f, m in (("canonical", None), ("canonical", 0), ("alt", 0))]; L = []; W = {f: [] for f in FT}
    with ProcessPoolExecutor(6) as ex: q = np.log(np.array(list(ex.map(fc, K))).reshape(len(J), 3, 13, 4))
    for ir, (r, v) in enumerate(J.items()):
        a, s = .5 * math.log(v["alpha"]), .5 * v["total"] / v["alpha"]; N = [score(D[0, k, 0], D[0, k, 1], np.zeros(4), a, s) for k in SD]; t = f"{r:24s} alpha {v['alpha']:.2f} +- {v['total']:.2f}: no slow fall {max(N[0], np.mean(N[1:])):.2f}"
        for i, f in enumerate(FT):
            w = np.array([min([score(D[x, k, 0], D[x, k, 1], lp[i, 0, 1, k], a, s) for x in range(len(DR))] + [score(D[0, k, 0], D[0, k, 1], lp[i, x, 1, k], a, s) for x in range(1, len(FR))] + [score(D[0, k, 0], D[0, k, 1], q[ir, 1 + i, k] - q[ir, 0, k], a, s)]) for k in SD]); m = min(w[0], w[1:].mean()); W[f].append(word(m)); t += f"; {f} mu_K 0: published {w[0]:.2f}, twelve {w[1:].mean():.2f} -> {word(m)}"
        L.append(t)
    for f in FT: c = sum(x != W[f][0] for x in W[f][1:]); L.append(f"{f}: the word at mu_K 0 changes in {c} of {len(W[f]) - 1} rows -> {'FRAGILE' if c > (len(W[f]) - 1) / 2 else 'not fragile'}")
    print("\n".join(L)); open(HERE + "/wgh1_rows.out", "w").write("\n".join(L) + "\n")
