#!/usr/bin/env python3
"""RAW11 information rows (FROZEN_CRITERIA.md section 6; DEPARTURES.md D7). Sets no word.
(1) Isolation rows on our own raw stack at CENTRAL-D, each graded (GRADE-S) against its own model built with ISO1's
    build(): f20, f30 (CFG96 flags, ISO1 info counts), HF230 (LTP1's host-free mask, SLS1's counts, as HFG1).
(2) D7: the gate's sample W10 against a model whose neighbour term uses W10's own recount (ISO1's iso1_nb_iso.npz)
    instead of SLS1's counts (which ISO1 showed are the host-free lenses' counts).
  nice -n 17 python3 -I -B raw11_info.py     -> raw11_info.out / .json
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import os, sys, json, time, math
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
# grader and data helpers from raw11_grade.py (definitions only: everything before its K-model2 block, then its cell helpers)
GSRC = open(os.path.join(HERE, "raw11_grade.py")).read()
part1 = GSRC[:GSRC.index("# ---------------- K-model2")]
part2 = GSRC[GSRC.index("def load_stage(label):"):GSRC.index("for f in FOOTS:\n    fi = FOOTS.index(f); d = float(")]
GNS = {"__file__": os.path.join(HERE, "raw11_grade.py"), "__name__": "raw11_grade_lib"}
exec(compile(part1 + "\n" + part2, "raw11_grade.py", "exec"), GNS)
grade_S, show, jk_cov, reps_of, NPATCH = GNS["grade_S"], GNS["show"], GNS["jk_cov"], GNS["reps_of"], GNS["NPATCH"]
GNS["LOG"] = LOG
# ISO1 build
src = open(ISO).read(); cut = src.index("# ---------------- reproduction with the old inputs (main mode only)")
I3 = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO, "main"]; exec(compile(src[:cut], ISO, "exec"), I3); sys.argv = _a
FL = np.load(os.path.join(DATA, "cfg96_isoflags.npz")); dmin = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"]
SETS = {"W10, own-recount a1 (D7)": (os.path.join(ISOD, "iso1_nb_iso.npz"), np.ones(181477, bool)),
        "f20": (os.path.join(ISOD, "iso1_nb_f20.npz"), FL["f20"].astype(bool)),
        "f30": (os.path.join(ISOD, "iso1_nb_f30.npz"), FL["f30"].astype(bool)),
        "HF230": (I3["OLD_NB"], dmin >= 230.0)}
RES = dict(lane="RAW11", stage="info", rows={})
for lab in ("K1000", "LEGACY"):
    S = np.load(os.path.join(HERE, "raw", f"raw11_stage_{lab}.npz")); V = [str(x) for x in S["VARS"]]; v = V.index("A|0.2|pt|none")
    lb, rb, lp, rp, KG = S["lbin"], S["rbin"], S["patch"], S["rpatch"], float(S["KG2SUN"])
    def grp(arr, bins, patches, sel):
        ok = (bins >= 0) & sel; idx = bins[ok] * NPATCH + patches[ok]; out = np.zeros((arr.shape[0], 4 * NPATCH, 15))
        for k in range(arr.shape[0]):
            for j in range(15): out[k, :, j] = np.bincount(idx, weights=arr[k][ok][:, j], minlength=4 * NPATCH)
        return out.reshape(arr.shape[0], 4, NPATCH, 15)
    SR = grp(S["Rn"][v], rb, rp, np.ones(len(rb), bool)); NRp = np.bincount(rb * NPATCH + rp, minlength=4 * NPATCH).reshape(4, NPATCH).astype(float)
    for name, (nbp, mask) in SETS.items():
        NS = I3["build"](nbp, mask if name != "W10, own-recount a1 (D7)" else None)
        SL = grp(S["L"][v], lb, lp, mask); NLp = np.bincount(lb[(lb >= 0) & mask] * NPATCH + lp[(lb >= 0) & mask], minlength=4 * NPATCH).reshape(4, NPATCH).astype(float)
        ST = dict(SL={"x": SL}, SR={"x": SR}, NLp=NLp, NRp=NRp, KG=KG)
        reps = GNS["cell_reps"](ST, "x", True, True); C = jk_cov(reps); d = reps[0]
        for f in GNS["FOOTS"]:
            outs, _ = NS["corner_set"]("B", f, 3, "R6cX"); g = grade_S(outs["CENTRAL"], d, C)
            RES["rows"][f"{lab}|{name}|{f}"] = dict(lenses=int(mask.sum()), grade=g)
            show(f"[{lab}|{f}] {name} ({int(mask.sum()):,} lenses) CENTRAL-D x own CENTRAL model", g)
        P(f"  [{time.time() - T0:.0f} s]")
P("Information only; sets no word. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
RES["log"] = LOG
json.dump(RES, open(os.path.join(HERE, "raw11_info.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (float(o) if isinstance(o, (np.floating, np.integer)) else str(o)))
open(os.path.join(HERE, "raw11_info.out"), "w").write("\n".join(LOG) + "\n")
