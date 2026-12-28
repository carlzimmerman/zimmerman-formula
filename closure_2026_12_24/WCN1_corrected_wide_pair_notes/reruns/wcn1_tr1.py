#!/usr/bin/env python3
"""DR4TR1's gamma on skies with hidden stars (GEX1, clue 6), with the catalogue's cut on fast pairs added to its own cuts; nothing else changed, same seeds.
  python3 -B wcn1_tr1.py run k0 k1    skies -> _external_data/wcn1/tr1     (the audit made 20 with the same lines; copied to _external_data/wcn1/tr1_audit)
  python3 -B wcn1_tr1.py read         -> wcn1_tr1.json, wcn1_tr1.out
Information only: adopts nothing. DR4TR1's word stays NO WORD (three of its checks failed). Footings never pooled."""
import sys; sys.dont_write_bytecode = True
import glob, json, os
import numpy as np
import wcn1_cut as W
HERE = W.HERE; TR1 = os.path.join(W.ROOT, "closure_2026_12_03", "DR4TR1_hidden_triples_forward_model"); F = ("canonical", "alt"); REG = {"canonical": (1.1375, .0475, .0629), "alt": (1.1575, .0487, .0572)}
if sys.argv[1] == "run":
    sys.path.insert(0, TR1)
    import tr1_gamma as X
    old = X.Mk.cut_mask
    def allowed(o, s):
        d = o["pm1"] - o["pm2"]; dmu = np.maximum(np.hypot(d[:, 0], d[:, 1]), 1e-12); e = np.sqrt(d[:, 0] ** 2 * (s["pmra_error1"] ** 2 + s["pmra_error2"] ** 2) + d[:, 1] ** 2 * (s["pmdec_error1"] ** 2 + s["pmdec_error2"] ** 2)) / dmu
        with np.errstate(invalid="ignore"): return dmu < .44428 * np.where(s["phot_g_mean_mag2"] < s["phot_g_mean_mag1"], o["p2"], o["p1"]) ** 1.5 * o["th"] ** -.5 + 2 * e
    X.Mk.cut_mask = lambda o, s, d: old(o, s, d) & allowed(o, s); k0, k1 = sys.argv[2:4]; sys.argv = ["x", "--scr", os.path.join(W.BIG, "tr1"), "--pops", "C", "--k0", k0, "--k1", k1, "--nproc", "2"]; X.main(); sys.exit()
rd = lambda d: {os.path.basename(f): json.load(open(f)) for f in sorted(glob.glob(os.path.join(W.BIG, d, "gam_k*.json")))}
A, M, J, out = rd("tr1_audit"), rd("tr1"), {}, []
def P(s): print(s); out.append(s)
same = [all(M[k][u][p]["g"] == A[k][u][p]["g"] for u in ("250", "shell") for p in ("H0", "C")) for k in M if k in A]; J["skies"] = len(A); J["remade_and_equal"] = [len(same), int(sum(same))]; P(f"{len(A)} skies of the audit; {len(same)} made again here, {sum(same)} of them equal")
R = json.load(open(os.path.join(TR1, "tr1_results.json")))
for u, name in (("250", "under 250 pc"), ("shell", "250 to 500 pc")):
    for f in F:
        S = {p: [x for x in A.values() if p in x[u]] for p in ("C", "HI")}; q = lambda x, p: x[u][p]["g"]["full"][f]; g = np.array([q(x, "C") for x in S["C"]]); d, h = (np.array([q(x, p) - q(x, "H0") for x in S[p]]) for p in ("C", "HI"))
        r = dict(newton=float(np.mean([q(x, "H0") for x in S["C"]])), central=[float(d.mean()), float(d.std(ddof=1) / len(d) ** .5), len(d)], high=[float(h.mean()), float(h.std(ddof=1) / len(h) ** .5), len(h)])
        if u == "250": r["above_fit"] = (REG[f][0] - g.mean()) / REG[f][1]; r["above_total"] = (REG[f][0] - g.mean()) / REG[f][2]
        J[f"{u}_{f}"] = r; P(f"{name}, {f}: hidden stars move gamma by {r['central'][0]:+.3f} +- {r['central'][1]:.3f} (central), {r['high'][0]:+.3f} +- {r['high'][1]:.3f} (high, {r['high'][2]} skies)" + (f"; the pairs lie {r['above_fit']:.1f} fit errors, {r['above_total']:.1f} total errors above the central skies" if u == "250" else ""))
json.dump(J, open(os.path.join(HERE, "wcn1_tr1.json"), "w"), indent=1); open(os.path.join(HERE, "wcn1_tr1.out"), "w").write("\n".join(out) + "\n")
