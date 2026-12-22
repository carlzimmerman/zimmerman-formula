#!/usr/bin/env python3
"""LDR3 addendum A1 forecast: what B, C and the new companions D can say together, and with the rest of the sky E (as D, 4.3 times as many pairs). Invented skies only. python3 -B ldr3_fc2.py -> ldr3_fc2.out, tmp/ka.json (D added). kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from ldr3_judge import *; import ldr3_judge as J
if __name__ == "__main__":
    O = []; P = lambda s: (print(s), O.append(s)); P(__doc__.split("python3")[0]); K = json.load(open(os.path.join(T3, "ka.json"))); K["D"] = mockcov("D").tolist(); json.dump(K, open(os.path.join(T3, "ka.json"), "w")); C = {n: np.array(K[n]) for n in "BCD"}; q = mocks("D", "law"); P(f"sample D: planted level 0.76 and slope 0 in {len(q)} skies: back {np.exp(q[:, 0].mean()):.3f} and {q[:, 1].mean():+.2f} +- {q[:, 1].std() / len(q) ** .5:.2f}; scatter of one sky {q[:, 0].std():.2f} in ln level, {q[:, 1].std():.2f} in slope")
    for no in ("0", "0.1"): q = mocks("D", "halo", no); h, _ = simline("D", "canonical", no); P(f"   skies drawn from simulated halos, {no} dex: {np.exp(q[:, 0].mean()):.3f} and {q[:, 1].mean():+.2f} +- {q[:, 1].std() / len(q) ** .5:.2f}; the whole simulated sample {np.exp(h[0]):.3f} and {h[1]:+.2f}")
    _s = J.simline; mem = {}
    def sl(n, f, no="0", **k): return mem.setdefault((n, f, no, str(k)), _s("D" if n == "E" else n, f, no, **k))
    J.simline = sl; C["E"] = C["D"] / 4.3; rng = np.random.default_rng(8)
    for nm in ("BCD", "BCDE", "E"):
        for tr, no in (("law", "0"), ("halo", "0"), ("halo", "0.1")):
            w, D = {}, []
            for _ in range(1500):
                u = rng.normal(0, [SA if tr == "halo" else .05, SB]); y = {n: u + rng.multivariate_normal([np.log(.76), 0.] if tr == "law" else sl(n, "canonical", no)[0], C[n]) for n in nm}; r = judge(y, C, "canonical"); w[r["word"]] = w.get(r["word"], 0) + 1; D.append(r["D"])
            P(f"   {'+'.join(nm):8s} truth {tr + (' ' + no + ' dex' if tr == 'halo' else ''):13s} D {np.median(D):+6.1f} [{np.percentile(D, 16):+.1f}, {np.percentile(D, 84):+.1f}]  " + ", ".join(f"{k} {v / 15:.1f} %" for k, v in sorted(w.items(), key=lambda x: -x[1])))
    open(os.path.join(H3, "ldr3_fc2.out"), "w").write("\n".join(O) + "\n")
