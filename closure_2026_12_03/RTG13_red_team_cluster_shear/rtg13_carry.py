#!/usr/bin/env python3
"""RTG13 carry (FROZEN_CRITERIA.md section 3): the stated uncertainties of the named carriers, each at +-1 sigma, combined in
quadrature (no source gives a covariance), carried through ZN4's own statistic Z = (A - pred) / s for G-OUT-M3, per footing,
per cell (f* 0.034 / 0.0615, h 0.672 / 0.686). ZN4's line (ZN1 FROZEN_CRITERIA "Shear: X74's 15 cluster keys, both h, |Z| <= 2"):
the key sits under the line at an f* iff |Z| <= 2 in both h cells.

Inputs (read only): this lane's re-run of ZN4's grader (cache_jobs/, rtg13_grade.py: BASE gas +0.005, GASP +0.022, GASM -0.012),
ZN4's committed zn4_results.json (twin check), M3A1's committed m3a1_results.json (its per-cell sizes in A units, run through
ZN4's grader text), and X7's committed per-cluster npz (SI check). Writes rtg13_carry.out and rtg13_carry.json here.

Readings:
  SHIFT (primary, the frozen wording "each at +-1 sigma"): every carrier moved by 1 sigma in the direction that lowers the miss,
        the moves combined in quadrature, Delta = sqrt(sum d_i^2); Z_shift = (A - pred - k Delta) / s, ZN4's own s.
  WIDEN (reported): Z_wide = (A - pred) / sqrt(s^2 + (k Delta)^2), the record's "with systematics" form (M3A1's Z_tot).
Sets:
  STRICT   carriers with a stated 1-sigma (or a stated sigma-like range) in the record or the source paper.
  GENEROUS STRICT plus carriers whose stated size is a bracket, an upper-end range or a measured central shift, each taken
           at its full stated size as if it were 1 sigma (red-team side). The word is read on GENEROUS.
Twin: k = 0 must reproduce ZN4's +4.41; k = 10 must move the word.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; never PASSES."""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); RB = os.path.join(REPO, "rebuild_2026_10_22")
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
FS = ("0.034", "0.0615"); HH = ("h0672", "h0686"); FEET = ("canonical", "alt")
CJ = os.path.join(HERE, "cache_jobs")
J = {(n, f): json.load(open(os.path.join(CJ, f"{n}_{f}.json"))) for n in ("BASE", "GASP", "GASM") for f in FS}
ZN4 = json.load(open(os.path.join(RB, "ZN4_cluster_resolution", "zn4_results.json")))["runs"]
M3 = json.load(open(os.path.join(RB, "M3A1_outer_key_audit", "m3a1_results.json")))
EFF = M3["effects"]; ZT = M3["Ztot"]
KEY = "G-OUT-M3"
def cell(n, f, ft, h): return J[(n, f)]["cells"][ft][h][KEY]

P("RTG13 carry: G-OUT-M3 (ZN4, GS4's measured gas +0.005), stated carrier uncertainties at +-1 sigma, quadrature; kappa = 1/2 and 5.41 FITTED; footings never pooled")
# ------------------------------------------------------------------ K0: the re-run reproduces ZN4's committed numbers
P("\nK0 re-run of ZN4's grader (canonical; ZN4 grades canonical only) against zn4_results.json")
k0 = 0.0
for f in FS:
    for h in HH:
        a = cell("BASE", f, "canonical", h); b = ZN4[f"f* {f}, gas +0.005"]["cells"][h][KEY]
        d = max(abs(a[q] - b[q]) for q in ("meas", "pred", "s", "Z")); k0 = max(k0, d)
        P(f"  f* {f} {h}: re-run A {a['meas']:.6f} pred {a['pred']:.6f} s {a['s']:.6f} Z {a['Z']:+.4f} | ZN4 Z {b['Z']:+.4f} | max |d| {d:.1e}")
K0 = k0 <= 1e-9; P(f"  K0 {'PASS' if K0 else 'FAIL'} (line 1e-9)")
P("  alt footing (same run, never pooled): " + "; ".join(f"f* {f} {h} Z {cell('BASE', f, 'alt', h)['Z']:+.4f} (A {cell('BASE', f, 'alt', h)['meas']:.4f}, pred {cell('BASE', f, 'alt', h)['pred']:.4f})" for f in FS for h in HH))

# ------------------------------------------------------------------ carriers, sizes in A units per cell
# Stated sources (quoted in RESULT.md):
WLB = {"z0.24": math.sqrt(0.007 ** 2 + 0.045 ** 2 + 0.02 ** 2), "z0.42": math.sqrt(0.011 ** 2 + 0.056 ** 2 + 0.02 ** 2)}  # Kleinebreil+24 Tab. 4 delta_b1,2 and the 2 % floor
WLB_USE = max(WLB.values())          # M3's median z 0.30 lies between; the larger is taken (red-team side)
SIG_M = 0.02                          # record's provisional ceiling (M3A1), >= every per-bin KiDS-1000 sigma_m quoted (0.010-0.017)
TWOH = 0.11                           # DR6: native two-halo 3-11 % of the prediction; the upper end is taken
def sizes(f, ft, h):
    b = cell("BASE", f, ft, h); A, pr, s = b["meas"], b["pred"], b["s"]; kc = f"{f}|{h}"; sc = cell("BASE", f, "canonical", h)["s"]
    # the gas scale moves both the measured A (its reference template carries the gas) and pred, so its effect is read on Z
    # itself and carried in A-equivalent units, |dZ| x s, the larger of the two directions (as M3A1 converts its dZ terms)
    gp, gm = cell("GASP", f, ft, h)["Z"] - b["Z"], cell("GASM", f, ft, h)["Z"] - b["Z"]
    d = {}
    # STRICT
    d["gas (X-ray gas-mass calibration, GS4 +-0.017 dex)"] = ("S", max(abs(gp), abs(gm)) * s)
    d["gas slope beyond R500 (OG1 range)"] = ("S", ZT[kc]["slope"])
    d["zoom seed (ZN4 bootstrap 16-84)"] = ("S", ZT[kc]["seed"])
    d["shear calibration m (2 %)"] = ("S", SIG_M * A)
    d["photo-z, n(z) shift (SOM_cov sigma)"] = ("S", ZT[kc]["nz"])
    d["PSF leakage, per-tile (X7 bracket)"] = ("S", abs(EFF["C4e"]["dZ"][kc]) * sc)
    d["cross-shear and R-R excess (X7, in s already)"] = ("S", 0.0)
    # GENEROUS additions (full stated size taken as 1 sigma)
    d["miscentring (offsets x0 / x2 bracket)"] = ("G", max(abs(EFF["MC0"]["Z"][kc] - cell("BASE", f, "canonical", h)["Z"]),abs(EFF["MC2"]["Z"][kc] - cell("BASE", f, "canonical", h)["Z"])) * sc)
    zb1 = EFF["C4a1"]["Z"][kc]; Ab1 = pr / (1 - zb1 * s / A)        # multiplicative: s keeps its fractional size
    d["boost / member dilution (B applied vs B = 1 bracket)"] = ("G", abs(Ab1 - A))
    d["two-halo term (DR6 native size, upper end 11 % of pred)"] = ("G", TWOH * pr)
    d["triaxiality, projection, hydro (Kleinebreil+24 delta_b1,2 + 2 % floor, mass->A 1:1)"] = ("G", WLB_USE * A)
    d["random subtraction (C4d extended randoms, measured shift)"] = ("G", abs(EFF["C4d"]["dZ"][kc]) * sc)
    return A, pr, s, d
def comb(d, sets): return math.sqrt(sum(v * v for (c, v) in d.values() if c in sets))
def zs(A, pr, s, D, k): return (A - pr - k * D) / s
def zw(A, pr, s, D, k): return (A - pr) / math.sqrt(s * s + (k * D) ** 2)
def word(zcells):
    # zcells[f][h]; the miss is one-sided (data above form B): it falls below ZN4's line at an f* iff Z <= 2 in both h cells
    # (a shift that carries Z past -2 has also crossed the line; reading |Z| here would call an overshoot a fail).
    # NOT DECIDED (RED TEAM) iff the miss falls below the line at either graded f*.
    under = {f: all(zcells[f][h] <= 2 for h in HH) for f in FS}
    return ("NOT DECIDED (RED TEAM)" if any(under.values()) else "FAILS"), under
RES = {"K0": K0, "WLB": WLB, "cells": {}, "words": {}, "twin": {}}
for ft in FEET:
    P(f"\n=== footing {ft} ===")
    for f in FS:
        for h in HH:
            A, pr, s, d = sizes(f, ft, h); DS = comb(d, ("S",)); DG = comb(d, ("S", "G"))
            P(f"  f* {f} {h}: A {A:.4f} pred {pr:.4f} s {s:.4f} miss A-pred {A - pr:+.4f} Z {zs(A, pr, s, 0, 0):+.3f}; need {A - pr - 2 * s:+.4f} in A to reach the line")
            for k_, (c, v) in d.items(): P(f"      [{c}] {k_}: {v:.4f} in A ({v / s:.2f} in Z)")
            r = dict(A=A, pred=pr, s=s, sizes={k_: v for k_, (c, v) in d.items()}, sets={k_: c for k_, (c, v) in d.items()}, D_strict=DS, D_gen=DG,
                     Z0=zs(A, pr, s, 0, 0), shift_strict=zs(A, pr, s, DS, 1), shift_gen=zs(A, pr, s, DG, 1), wide_strict=zw(A, pr, s, DS, 1), wide_gen=zw(A, pr, s, DG, 1),
                     shift_gen_10=zs(A, pr, s, DG, 10), wide_gen_10=zw(A, pr, s, DG, 10), shift_strict_10=zs(A, pr, s, DS, 10), wide_strict_10=zw(A, pr, s, DS, 10),
                     k_flip_shift_gen=(A - pr - 2 * s) / DG, k_flip_wide_gen=math.sqrt(max(((A - pr) / 2) ** 2 - s * s, 0)) / DG, k_flip_shift_strict=(A - pr - 2 * s) / DS, k_flip_wide_strict=math.sqrt(max(((A - pr) / 2) ** 2 - s * s, 0)) / DS)
            RES["cells"][f"{ft}|{f}|{h}"] = r
            P(f"      Delta strict {DS:.4f}, generous {DG:.4f} | SHIFT strict {r['shift_strict']:+.3f}, generous {r['shift_gen']:+.3f} | WIDEN strict {r['wide_strict']:+.3f}, generous {r['wide_gen']:+.3f} | miss reaches the line at k = {r['k_flip_shift_gen']:.2f} (shift) / {r['k_flip_wide_gen']:.2f} (widen) x stated, generous; {r['k_flip_shift_strict']:.2f} / {r['k_flip_wide_strict']:.2f}, strict")
    for lab, key in (("SHIFT generous (primary)", "shift_gen"), ("SHIFT strict", "shift_strict"), ("WIDEN generous", "wide_gen"), ("WIDEN strict", "wide_strict")):
        zc = {f: {h: RES["cells"][f"{ft}|{f}|{h}"][key] for h in HH} for f in FS}; w, u = word(zc); RES["words"][f"{ft}|{lab}"] = w
        P(f"  {ft} {lab}: {w}; under the line at f* 0.034 {u['0.034']}, at f* 0.0615 {u['0.0615']}; worst-to-easiest cell " + ", ".join(f"{zc[f][h]:+.2f}" for f in FS for h in HH))
    # twin
    for kk in (0, 1, 10):
        for lab, fn in (("SHIFT generous", zs), ("WIDEN generous", zw), ("SHIFT strict", zs), ("WIDEN strict", zw)):
            dk = "D_gen" if "generous" in lab else "D_strict"
            zc = {f: {h: fn(RES['cells'][f'{ft}|{f}|{h}']['A'], RES['cells'][f'{ft}|{f}|{h}']['pred'], RES['cells'][f'{ft}|{f}|{h}']['s'], RES['cells'][f'{ft}|{f}|{h}'][dk], kk) for h in HH} for f in FS}
            w, u = word(zc); RES["twin"][f"{ft}|{lab}|k{kk}"] = dict(word=w, Z={f"{f}|{h}": zc[f][h] for f in FS for h in HH})
            P(f"  TWIN {ft} {lab} k = {kk:>2}: {w}; Z " + ", ".join(f"{zc[f][h]:+.3f}" for f in FS for h in HH))
# twin lines
t0 = all(abs(RES["twin"][f"{ft}|SHIFT generous|k0"]["Z"]["0.034|h0672"] - ZN4["f* 0.034, gas +0.005"]["cells"]["h0672"][KEY]["Z"]) <= 1e-9 for ft in ("canonical",))
t0b = abs(round(RES["twin"]["canonical|SHIFT generous|k0"]["Z"]["0.034|h0672"], 2) - 4.41) < 1e-9
t10 = all(RES["twin"][f"{ft}|{lab}|k10"]["word"] != RES["twin"][f"{ft}|{lab}|k1"]["word"] for ft in FEET for lab in ("SHIFT generous", "WIDEN generous", "SHIFT strict", "WIDEN strict"))
RES["twin_ok"] = dict(zero_reproduces=t0 and t0b, ten_moves=t10)
P(f"\nTWIN at zero reproduces ZN4's +4.41 (canonical, f* 0.034, h 0.672, |d| <= 1e-9 and rounds to +4.41): {'PASS' if (t0 and t0b) else 'FAIL'}")
P(f"TWIN at 10x moves the word in every reading and footing: {'PASS' if t10 else 'FAIL'}")

# ------------------------------------------------------------------ SI check (independent of the grader's template ratio)
P("\nSI check: M3's measured OUTER stack from X7's committed per-cluster npz, in kg m^-2, against ZN4's shape at M3's median (DR6's stated side values)")
MSUN = 1.98847e30; PC = 3.0856775814913673e16; KGM2 = MSUN / PC ** 2
Z_ = np.load(os.path.join(RB, "X7_cluster_core_significance", "x7_measure_percluster.npz"), allow_pickle=False)
hk = list(Z_["hkeys"]); EDG = np.logspace(np.log10(0.15), np.log10(3.0), 9); RC = np.sqrt(EDG[1:] * EDG[:-1])
mg = Z_["Mgas500"]; q1, q2 = np.quantile(mg, [1 / 3, 2 / 3]); sel = mg > q2
P(f"  tercile edges of catalogue MGAS500: {q1:.3e}, {q2:.3e} Msun (X7 README states 7.37e12 and 1.73e13); M3 N {int(sel.sum())}")
SIC = {}
for h in HH:
    i = hk.index(h); D = Z_["D"][sel, i, :]; E = Z_["E"][sel, i, :]; B = np.where(Z_["den_r"][sel, i, :] > 0, Z_["den"][sel, i, :] / np.where(Z_["den_r"][sel, i, :] > 0, Z_["den_r"][sel, i, :], 1), 1.0)
    W = np.where((E > 0) & (E < 1e8), 1 / E ** 2, 0.0)
    rng = np.random.default_rng(20261203); n = D.shape[0]; row = []
    for j in (6, 7):
        DB = D[:, j] * B[:, j]; mu = float((W[:, j] * DB).sum() / W[:, j].sum())
        bs = [float((W[ix, j] * DB[ix]).sum() / W[ix, j].sum()) for ix in rng.integers(0, n, (2000, n))]; se = float(np.std(bs, ddof=1))
        row.append((RC[j], mu, se))
    # ZN4's shape at M3's median, DR6 README line 22: 41.5, 25.8, 14.6 Msun/pc^2 at 1.42, 2, 3 Mpc (side values, log-log interpolation)
    Rm = np.array([1.42, 2.0, 3.0]); Dm = np.array([41.5, 25.8, 14.6]); mod = lambda r: float(np.exp(np.interp(np.log(r), np.log(Rm), np.log(Dm))))
    out = []
    for (r, mu, se) in row:
        m_ = mod(r); out.append(dict(R=r, meas=mu, se=se, model=m_, ratio=mu / m_, d_SI=(mu - m_) * KGM2, se_SI=se * KGM2, z=(mu - m_) / se))
        P(f"  {h} R {r:.3f} Mpc: measured {mu:.2f} +- {se:.2f} Msun/pc^2 = {mu * KGM2:.4e} +- {se * KGM2:.1e} kg m^-2; ZN4 shape (DR6 side value) {m_:.2f} Msun/pc^2 = {m_ * KGM2:.4e} kg m^-2; ratio {mu / m_:.2f}; difference {(mu - m_) * KGM2:+.3e} kg m^-2 ({(mu - m_) / se:+.2f} bootstrap sigma)")
    wsum = sum(1 / o["se"] ** 2 for o in out); rat = sum(o["ratio"] / o["se"] ** 2 for o in out) / wsum
    zc_ = sum(((o["meas"] - o["model"]) / o["se"]) for o in out) / math.sqrt(2)
    SIC[h] = dict(bins=out, ratio_w=rat, z_combined_indep_bins=zc_); P(f"  {h}: inverse-variance mean ratio measured / ZN4 shape {rat:.2f} (grader's A / pred {cell('BASE', '0.034', 'canonical', h)['meas'] / cell('BASE', '0.034', 'canonical', h)['pred']:.2f}); two bins combined as independent, Z {zc_:+.2f}")
RES["SI"] = SIC; RES["SI_unit"] = dict(kg_m2_per_Msun_pc2=KGM2)
# headline arithmetic in SI-consistent form
b = cell("BASE", "0.034", "canonical", "h0672"); P(f"  headline arithmetic: (A - pred) / s = ({b['meas']:.6f} - {b['pred']:.6f}) / {b['s']:.6f} = {(b['meas'] - b['pred']) / b['s']:+.4f}; rise needed in pred {(b['meas'] - 2 * b['s'] - b['pred']):+.4f} = {(b['meas'] - 2 * b['s']) / b['pred'] - 1:+.1%} (M3A1 states +0.284, +27.3%)")
json.dump(RES, open(os.path.join(HERE, "rtg13_carry.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "rtg13_carry.out"), "w").write("\n".join(OUT) + "\n")
