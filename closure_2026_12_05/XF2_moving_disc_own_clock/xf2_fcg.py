#!/usr/bin/env python3
"""XF2 section 8 (information only): FCG2's member-offset prediction for L-ACT with the computed retained fractions in
place of total loss beyond R_A.

FCG2's own fcg2.py (closure_2026_12_05/FCG2_group_member_test_independent_review, read-only) is exec'd up to its variants
block plus its plant block, which gives PD1's grader, the KT2017 geometry, the member / non-member data test and its
movers_in() (the cell definitions). The partial plant below is this lane's own: at an L-ACT moved point
    g_pred = g_N + f (g_law - g_N),   exact-field term T kept (tmode 2) or scaled by f (tmode 1),
with f the H-start f* (grid A) interpolated linearly in log10(r/R_A) between 1, 3, 10, 30 R_A (clamped) and linearly in
log10 gpar between the footing's cells (cells within 10 % in gpar averaged; clamped), gpar = R_A / (2 Rdisk) as FCG2.
Known answer first: f = 0 reproduces fcg2.json's L-ACT D in all 180 cells per footing to 1e-9.

  python3 -B xf2_fcg.py -> xf2_fcg.out, xf2_fcg.json
POST HOC, information only: changes no row or gate word and adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
"""
import os, sys, io, json, math, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
FCG2D = os.path.join(REPO, "closure_2026_12_05", "FCG2_group_member_test_independent_review")
L = []
def Pp(s=""): print(s, flush=True); L.append(str(s))
Pp("XF2 section 8: member offset with computed retained fractions. POST HOC, information only; adopts nothing. kappa = 1/2 and 5.41 FITTED.")
src = open(os.path.join(FCG2D, "fcg2.py")).read()
cA = src.index("# ------------------------------------------------------------------ variants")
p0 = src.index("# ------------------------------------------------------------------ plants"); p1 = src.index('P("\\n=== cells')
ns = {"__file__": os.path.join(HERE, "fcg2_prefix_exec.py"), "__name__": "fcg2_prefix"}           # same depth: its ROOT is the repo; it writes nothing unless a KA fails
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cA] + "\n" + src[p0:p1], os.path.join(FCG2D, "fcg2.py"), "exec"), ns)
assert all(ns["KA"].values()), "FCG2's known answers failed in the exec'd prefix"
GALS, IDX, parts, svals, nnD, X_of, DT, movers_in, CELLS, meta = (ns[k] for k in ("GALS", "IDX", "parts", "svals", "nnD", "X_of", "DT", "movers_in", "CELLS", "meta"))
FOOTS = ("canonical", "alt"); PRIMARY = ns["PRIMARY"]
FJ = json.load(open(os.path.join(FCG2D, "fcg2.json")))
FST = json.load(open(os.path.join(HERE, "xf2_fstar.json"))) if os.path.exists(os.path.join(HERE, "xf2_fstar.json")) else None
XR = np.log10([1.0, 3.0, 10.0, 30.0]); RK = ["1RA", "3RA", "10RA", "30RA"]


def table(f, which):
    rows = sorted(((v["gpar"], [v["fA"][k] if which == "core_kept" else (v["core_removed"][k] if v["core_removed"][k] is not None else v["fA"][k]) for k in RK]) for v in FST[f].values()), key=lambda x: x[0])
    groups = []
    for gp, fv in rows:
        if groups and gp <= groups[-1][0][-1] * 1.10: groups[-1][0].append(gp); groups[-1][1].append(fv)
        else: groups.append(([gp], [fv]))
    return np.log10([np.mean(g) for g, _ in groups]), np.array([np.mean(fv, axis=0) for _, fv in groups])


def fret_fn(f, which):
    if which == "zero":
        return lambda gp, x: np.zeros_like(x)
    lg, F = table(f, which)
    def fr(gp, x):
        fcol = np.array([np.interp(math.log10(gp), lg, F[:, j]) for j in range(4)])
        return np.interp(np.log10(np.maximum(x, 1e-6)), XR, fcol) if which != "zero" else np.zeros_like(x)
    return fr


def plant_partial(f, n, mask, tmode, k0, st, fr):
    i = IDX[n]; q = GALS[i]; p = parts(i, f)
    gN = 10 ** p["lg_N"][:, k0]; gl = 10 ** p["lg_law"][:, k0]; T = p["T"][:, k0]
    gp = st["RA"] / (2 * meta(n)["Rdisk"]); x = q["R"] / st["RA"]; fv = fr(gp, x)
    pred = np.log10(gN + fv * (gl - gN)) + (T if tmode == 2 else fv * T)
    lun = np.log10(gl) + T
    return np.where(mask, q["GO"] * 10 ** (pred - lun), q["GO"]), fv


def pred_D(f, mv, info, tmode, fr):
    d = DT[f]; sm = d["sm"].copy(); nm = d["nm_m"]; xm = X_of(nm, ["x"]); xn = X_of(d["nm_n"], ["x"]); fvals = []
    for j, n in enumerate(nm):
        if n in mv and mv[n].any():
            k0 = d["km"][j]; GO, fv = plant_partial(f, n, mv[n], tmode, k0, info[n], fr); sm[j] = svals(IDX[n], f, GO)[0]; fvals += list(fv[mv[n]])
    return nnD(sm, xm, d["sn"], xn)[0], fvals


OUT = dict(note="POST HOC, information only; adopts nothing", ka={}, cells={}, summary={})
Pp("\n=== known answer: f = 0 reproduces fcg2.json's L-ACT D in every cell ===")
for f in FOOTS:
    fz = fret_fn(f, "zero"); mx = 0.0
    for cell in CELLS:
        mv, info = movers_in(f, cell, "L-ACT"); D0, _ = pred_D(f, mv, info, cell[4], fz)
        mx = max(mx, abs(D0 - FJ["cells"][f]["|".join(("L-ACT",) + tuple(str(c) for c in cell))]["D"]))
    OUT["ka"][f] = dict(max_abs_diff=mx, ok=bool(mx <= 1e-9))
    Pp(f"  [{f}] max |D(f=0) - fcg2.json| over 180 cells {mx:.2e} -> {'PASS' if mx <= 1e-9 else 'FAIL'}")
if FST is None:
    Pp("no xf2_fstar.json yet: known answer only.")
elif not all(v["ok"] for v in OUT["ka"].values()):
    Pp("KNOWN ANSWER FAILED: no prediction is reported.")
else:
    for f in FOOTS:
        Dm, sd = FJ["primary"][f]["D"], FJ["primary"][f]["sd"]
        lg, F = table(f, "core_kept")
        Pp(f"\n[{f}] measured D {Dm:+.4f} +- {sd:.4f}; f table (log10 gpar -> f at 1, 3, 10, 30 R_A): " + "; ".join(f"{10 ** a:.3f}: {np.round(b, 3).tolist()}" for a, b in zip(lg, F)))
        for which in ("core_kept", "core_removed"):
            fr = fret_fn(f, which); Ds = {}; fall = []
            for cell in CELLS:
                mv, info = movers_in(f, cell, "L-ACT"); D, fv = pred_D(f, mv, info, cell[4], fr); Ds["|".join(str(c) for c in cell)] = D; fall += fv
            arr = np.array(list(Ds.values())); sep = int(np.sum(np.abs(arr - Dm) > 2 * sd)); pk = "|".join(str(c) for c in PRIMARY)
            Dtot = FJ["cells"][f]["|".join(("L-ACT",) + tuple(str(c) for c in PRIMARY))]["D"]
            OUT["cells"][f"{f}|{which}"] = Ds
            OUT["summary"][f"{f}|{which}"] = dict(primary=Ds[pk], primary_total_loss=Dtot, primary_sep=bool(abs(Ds[pk] - Dm) > 2 * sd), primary_sigmas=(Dm - Ds[pk]) / sd,
                                                 range=[float(arr.min()), float(arr.max())], sep2=sep, n=len(arr), sep2_total_loss=FJ["summary"][f]["L-ACT"]["sep2"],
                                                 f_moved_points=dict(median=float(np.median(fall)) if fall else None, p10=float(np.percentile(fall, 10)) if fall else None, p90=float(np.percentile(fall, 90)) if fall else None))
            s = OUT["summary"][f"{f}|{which}"]
            Pp(f"  {which:12s}: primary cell predicted D {s['primary']:+.4f} (total loss {Dtot:+.4f}); {s['primary_sigmas']:.1f} sd from the measurement -> "
               f"{'SEPARATED' if s['primary_sep'] else 'NOT SEPARATED'}; over 180 cells D in [{s['range'][0]:+.3f}, {s['range'][1]:+.3f}], separated at 2 sd in {sep} "
               f"(total loss: {s['sep2_total_loss']}); retained f at the moved points: median {s['f_moved_points']['median']}, 10-90 % [{s['f_moved_points']['p10']}, {s['f_moved_points']['p90']}]")
    he5 = all(OUT["summary"][f"{f}|core_kept"]["primary_sep"] for f in FOOTS)
    OUT["HE5"] = he5; Pp(f"\nHE5 (the primary-cell prediction stays separated on both footings): {'HIT' if he5 else 'MISS'}")
Pp("POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
json.dump(OUT, open(os.path.join(HERE, "xf2_fcg.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "xf2_fcg.out"), "w").write("\n".join(L) + "\n")
