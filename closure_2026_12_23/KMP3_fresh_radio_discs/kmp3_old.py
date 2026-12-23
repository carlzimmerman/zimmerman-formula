"""KMP3 step 0, on discs ALREADY READ (KMP1B's two samples): what are the discs that turn far too slow, and which property makes them commoner in crowds? No fresh disc is touched.
python3 -B -W ignore kmp3_old.py -> kmp3_old.out"""
import os, sys, numpy as np, pandas as pd
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, os.path.join(TOP, "closure_2026_12_22", "KMP1B_blind_crowding")); import b_samples as B, b_lib as L; from scipy.spatial import cKDTree
OUT = []
def say(*a): t = " ".join(map(str, a)); print(t, flush=True); OUT.append(t)
if __name__ == "__main__":
    a = B.atlas(); tree = cKDTree(B.unit(a.ra, a.dec)); q = lambda *k: 0; F, A = B.fashi(a, tree, log=q), B.alfalfa(a, tree, log=q); big = L.Big()
    f = pd.read_csv(B.P("_external_data/fashi_dr2_2026_10_18/fashi_dr2.csv")).set_index("fashi_id"); m = f.loc[F.id]; F["off"] = 206265 * np.linalg.norm(B.unit(m.ra.values, m.dec.values) - B.unit(F.ra, F.dec), axis=1); F["ellk"] = F.ell
    p = [l.split("\t")[:3] for l in open(B.P("real_research/data/alfalfa_a100_positions.tsv")) if not l.startswith("#") and l.strip()][:5]; say("ALFALFA positions head", p[:2])
    for d in (F, A): d["size"] = np.log10(d.d26 * d.D); d["conc"] = np.log10(np.clip(d.rr / (30 * d.d26), .02, 2)); d["shape"] = np.clip(np.log10(np.maximum(d.W20, 1) / d.W), 0, .6); d["sers"] = np.clip(d.sersic, .3, 6)
    for nm, d, tel in (("FASHI", F, "F"), ("ALFALFA", A, "A")):
        P = L.Prep(d, tel, L.A0["canonical"], big, cut=1e9); u = P.use; z = P.u_[u]; y = P.y[u]; d = P.d[u].reset_index(drop=True); hi = y > np.quantile(y, 2 / 3); lo = y < np.quantile(y, 1 / 3); slow = z < -2; say(f"\n{nm}: {len(z)} discs; far too slow {slow.mean():.3f} (crowded third {slow[hi].mean():.3f}, empty third {slow[lo].mean():.3f}); far too fast {(z > 2).mean():.3f}")
        for c in ["mb", "x", "gr", "sers", "size", "conc", "shape", "inc", "snr", "D", "W", "lms", "lmhi"] + (["off"] if "off" in d else []):
            v = d[c].values.astype(float); ok = np.isfinite(v); e = np.quantile(v[ok], [0, .2, .4, .6, .8, 1]); k = np.clip(np.digitize(v, e[1:-1]), 0, 4); say(f"   {c:6s} fifths at {np.round(e[1:-1], 2).tolist()}: far too slow " + " ".join(f"{slow[ok & (k == i)].mean():.3f}" for i in range(5)) + f"   crowded less empty in each fifth " + " ".join(f"{slow[ok & (k == i) & hi].mean() - slow[ok & (k == i) & lo].mean():+.3f}" for i in range(5)) + f"   goes with y: {np.corrcoef(v[ok], y[ok])[0, 1]:+.2f}")
        mt = d.morph.astype(str); say("   shape class: " + ", ".join(f"{t} {int((mt == t).sum())}: slow {slow[mt == t].mean():.3f}" for t in mt.unique()))
    open(HERE + "/kmp3_old.out", "w").write("\n".join(OUT) + "\n")
