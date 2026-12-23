"""Could redder = heavier stars do it? Star mass per light given an extra slope s with g-r, FASHI discs, canonical."""
import sys, os, json; sys.dont_write_bytecode = True
UP = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for d in ("GSH1_gas_share_of_equal_discs", "DSC2_line_width_ladder", "DSC1_disc_ladder_fair_halos", "APF1_apertif_fresh_outer_speeds"): sys.path.insert(0, os.path.join(UP, d))
import gsh1 as S, numpy as np
print("colour slope already in the star masses:", json.load(open(os.path.join(UP, "APF1_apertif_fresh_outer_speeds", "apf1_light.json")))["fr"])
t0 = S.sample(lean=False); T = dict(np.load(S.B.OUT)); key = {(round(float(a), 6), round(float(b), 6), round(float(c), 4)): n for n, (a, b, c) in enumerate(zip(T["msS"], T["mhi"] + S.HE, T["D"]))}
j = np.array([key[(round(float(a), 6), round(float(b), 6), round(float(c), 4))] for a, b, c in zip(t0["ms"], t0["mg"], t0["D"])]); gr = T["gr"][j]; lR = np.log10(np.maximum(T["a50"][j] * t0["D"] * 1e3 / 206265, .1))
def fit(y, cols, mb):
    b = np.floor((mb - 8.5) / .25).astype(int); w = np.ones(len(y))
    for _ in range(20):
        c = np.maximum(np.bincount(b, w), 1e-12); q = lambda a: a - (np.bincount(b, w * a) / c)[b]; A = np.stack([q(z) for z in (*cols, mb)], 1); yy = q(y); p = np.linalg.solve((A.T * w) @ A, (A.T * w) @ yy); e = yy - A @ p; sc = 1.4826 * np.median(abs(e)); w = np.minimum(1, 1.5 * sc / np.maximum(abs(e), 1e-9))
    return p[:len(cols)]
for s in (0, .2, .4, .8, 1.2, 1.6):
    t = dict(t0); t["ms"] = t0["ms"] + s * (gr - .6); t["mb"] = np.log10(10 ** t["ms"] + 10 ** t["mg"]); t["x"] = t["mg"] - t["ms"] - S.mid(np.clip(t["mb"], 8.5, 11.5)); v = t["v"] + S.J["lean"] * t["x"]; k = np.isfinite(lR) & np.isfinite(gr) & (t["mb"] > 9) & (t["mb"] < 11.5)
    for m, a0 in (("law", S.P.A0["canonical"]), ("moster", None)):
        y = v - S.fore(t, m, a0); a = fit(y[k], (t["x"][k],), t["mb"][k]); b = fit(y[k], (t["x"][k], lR[k], gr[k]), t["mb"][k]); print(f"extra slope {s:.1f} {m:7s} n {k.sum()} gas share alone {a[0]:+.3f} | with size, colour: gas share {b[0]:+.3f}, size {b[1]:+.3f}, colour {b[2]:+.3f} | middle miss {np.median(y[k]):+.3f}", flush=True)
