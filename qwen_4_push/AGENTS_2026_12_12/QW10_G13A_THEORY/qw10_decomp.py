#!/usr/bin/env python3
"""QW10_G13A_THEORY decomposition: reads qw10_cells.json (the chain) and the record's own committed
G13a cells, builds the exact decomposition of FROZEN_CRITERIA.md §7, the factor table, the required
share, and the word.

Writes QW10_G13A_THEORY_results.json and qw10_decomp.out.
    PYTHONHASHSEED=0 OMP_NUM_THREADS=1 python3 qw10_decomp.py
kappa = 1/2 and X FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
CRIT = "31155124ad"
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

CELLS = json.load(open(os.path.join(HERE, "qw10_cells.json")))
C = CELLS["cells"]; VAR = CELLS["variants"]
ZN4 = json.load(open(os.path.join(REPO, "rebuild_2026_10_22", "ZN4_cluster_resolution", "zn4_results.json")))
ESHJ = json.load(open(os.path.join(REPO, "closure_2026_11_19", "ESH1_erass1_independent_shear_outer", "esh1_results.json")))
BAR = 2 * 0.027826037           # 2 sL, the frozen closure bar (criteria §4)
L0 = None

def comb(vname, h, fs=0.034):
    """ESH1's inverse-variance combination of the three z bins (criteria §4, ESH1 comb())."""
    gs = [C[f"{vname}|{fs}|{h}|{s}"] for s in ("H_z1", "H_z2", "H_z3")]
    v = np.array([g["out"]["L"] for g in gs]); s = np.array([g["out"]["sL"] for g in gs])
    w = 1 / s ** 2; m = float((w * v).sum() / w.sum()); sm = float(1 / math.sqrt(w.sum()))
    return m, sm, m / sm

# ---------------------------------------------------------------- K0 / K1: the record's own numbers
P(f"QW10_G13A_THEORY decomposition: criteria {CRIT}; the record's chain, its four conventions, one at a time")
K0 = {}
for sname in ("H_z1", "H_z2", "H_z3", "H_all63"):
    for h in (0.672, 0.686):
        mine = C[f"BASE|0.034|{h}|{sname}"]["out"]["L"]
        rec = ESHJ["sets"][sname]["cells"][f"canonical|0.034|{h}"]["out"]["L"]
        K0[f"{sname}|{h}"] = dict(mine=mine, record=rec, d=mine - rec)
for h in (0.672, 0.686):
    m, sm, z = comb("BASE", h)
    rec = ESHJ["HZ_combined"]["formB"][f"canonical|0.034|{h}"]["L"]
    K0[f"HZ|{h}"] = dict(mine=m, record=rec["v"], d=m - rec["v"], sL=sm, sL_record=rec["s"], Z=z, Z_record=rec["Z"])
K0max = max(abs(v["d"]) for v in K0.values())
P(f"K0 reproduction of ESH1's committed cells and H-Z combined: max |d| {K0max:.2e}  "
  f"(H-Z h0672 {K0['HZ|0.672']['mine']:+.9f} vs {K0['HZ|0.672']['record']:+.9f}; h0686 {K0['HZ|0.686']['mine']:+.9f} vs {K0['HZ|0.686']['record']:+.9f})")
L0 = K0["HZ|0.672"]["mine"]; L0b = K0["HZ|0.686"]["mine"]

# K1: the record's G13a cells and the member-fraction shift (V2), from ZN4's committed JSON
K1 = {}
for h in ("h0672", "h0686"):
    c = ZN4["runs"]["f* 0.034, gas +0.005"]["cells"][h]
    z3 = (c["G-OUT-M3"]["meas"] - c["G-OUT-M3"]["pred"]) / c["G-OUT-M3"]["s"]
    zall = (c["G-OUT-Mall"]["meas"] - c["G-OUT-Mall"]["pred"]) / c["G-OUT-Mall"]["s"]
    r3 = math.log10(c["G-OUT-M3"]["meas"] / c["G-OUT-M3"]["pred"])
    rall = math.log10(c["G-OUT-Mall"]["meas"] / c["G-OUT-Mall"]["pred"])
    trend_d = math.log10(c["G-OUT-M3"]["meas"] / c["G-OUT-Mall"]["meas"]); trend_p = math.log10(c["G-OUT-M3"]["pred"] / c["G-OUT-Mall"]["pred"])
    K1[h] = dict(M3=dict(meas=c["G-OUT-M3"]["meas"], pred=c["G-OUT-M3"]["pred"], s=c["G-OUT-M3"]["s"], Z=z3, ratio=r3),
                 Mall=dict(meas=c["G-OUT-Mall"]["meas"], pred=c["G-OUT-Mall"]["pred"], s=c["G-OUT-Mall"]["s"], Z=zall, ratio=rall),
                 dM=r3 - rall, trend_data=trend_d, trend_model=trend_p, trend_residual=trend_d - trend_p,
                 Z_recomputed_M3=z3, Z_stored_M3=c["G-OUT-M3"]["Z"], Z_recomputed_Mall=zall, Z_stored_Mall=c["G-OUT-Mall"]["Z"])
    P(f"K1 {h}: G-OUT-M3 Z {z3:+.6f} (stored {c['G-OUT-M3']['Z']:+.6f}); log10(meas/pred) M3 {r3:+.6f} Mall {rall:+.6f}; "
      f"member-fraction shift dM {K1[h]['dM']:+.6f} dex; tercile trend data {trend_d:+.6f} vs model {trend_p:+.6f}")
dM = K1["h0672"]["dM"]

# ---------------------------------------------------------------- the variant table
FAM = {"BASE": "baseline", "V1": "V1 share", "V3q": "V3 projection/h-cell", "V3qi": "V3 projection/h-cell", "V3los": "V3 projection/h-cell",
       "V3misc": "V3 projection/h-cell", "V3rs": "V3 projection/h-cell", "V4notail": "V4 continuation",
       "V4native": "V4 continuation", "V4iso": "V4 continuation", "V4track": "V4 continuation",
       "V4track541": "V4 continuation", "Vg005s": "gas bracket", "Vg111": "gas bracket", "VX7": "share sensitivity",
       "MAXFAV": "joint envelope", "MAXFAVg111": "joint envelope + excluded gas"}
RECORD_FIXED = {"BASE": True, "V1": True, "V3q": False, "V3qi": False, "V3los": True, "V3misc": True, "V3rs": True,
                "V4notail": True, "V4native": True, "V4iso": True, "V4track": True, "V4track541": True,
                "Vg005s": True, "Vg111": True, "VX7": False, "MAXFAV": False, "MAXFAVg111": False}
def comb_anc(vname, h, fs=0.034):
    gs = [C[f"{vname}|{fs}|{h}|{s}"] for s in ("H_z1", "H_z2", "H_z3")]
    v = np.array([g["ancL"] for g in gs]); s = np.array([g["anc_sL"] for g in gs])
    w = 1 / s ** 2; return float((w * v).sum() / w.sum()), float(1 / math.sqrt(w.sum())), float((w * v).sum() / w.sum() / (1 / math.sqrt(w.sum())))
TABLE = []
for v in VAR:
    m672, sL672, z672 = comb(v, 0.672); m686, sL686, z686 = comb(v, 0.686)
    a672, sa672, za672 = comb_anc(v, 0.672); a686, sa686, za686 = comb_anc(v, 0.686)
    TABLE.append(dict(variant=v, label=VAR[v]["label"], subs=VAR[v]["subs"], family=FAM[v], record_fixed=RECORD_FIXED[v],
                      L672=m672, sL672=sL672, Z672=z672, L686=m686, sL686=sL686, Z686=z686, dL672=m672 - L0, dL686=m686 - L0b,
                      L_anc672=a672, sL_anc672=sa672, Z_anc672=za672, L_anc686=a686, sL_anc686=sa686, Z_anc686=za686,
                      closes=bool(abs(m672) <= BAR and abs(m686) <= BAR)))
P("")
P(f"the table (primary cell = H-Z combined, canonical, f* 0.034; bar |L| <= 2 sL = {BAR:.9f} in both h cells)")
P(f"  {'variant':11s} {'L_out':>10s} {'Z':>6s} {'dL':>10s} {'L_anc':>10s} {'Z_anc':>6s} {'L_out(686)':>10s} {'closes':>6s}  family")
for r in TABLE:
    P(f"  {r['variant']:11s} {r['L672']:+10.6f} {r['Z672']:+6.2f} {r['dL672']:+10.6f} {r['L_anc672']:+10.6f} {r['Z_anc672']:+6.2f} {r['L686']:+10.6f} {str(r['closes']):>6s}  {r['family']}")

FS61 = {}
P("")
P("beside: the same cells at f* 0.0615 (secondary; the row reads at f* 0.034)")
for v in ("BASE", "V1", "V4track541", "MAXFAV"):
    m, s, z = comb(v, 0.672, 0.0615); m6, s6, z6 = comb(v, 0.686, 0.0615)
    FS61[v] = dict(L672=m, sL672=s, Z672=z, L686=m6, Z686=z6, dL672=m - comb("BASE", 0.672, 0.0615)[0])
    P(f"  {v:11s} f* 0.0615: L_out {m:+.6f} (Z {z:+.2f}) at h 0.672, {m6:+.6f} (Z {z6:+.2f}) at h 0.686; dL vs BASE {FS61[v]['dL672']:+.6f}")

# ---------------------------------------------------------------- the factor table and the required share
F_req = 10 ** L0
X0 = CELLS["X_chain"]
factors = [
    ("fitted share 5.41 / chain 5.271456 (Mfair and f_c)", CELLS["X_fitted"] / X0, "closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md 481a170ed3"),
    ("(1+5.41)/(1+5.271456), the R200-side normalisation", (1 + CELLS["X_fitted"]) / (1 + X0), "same"),
    ("10^(+0.005), GS4's measured eRASS1 gas scale", 10 ** 0.005, "rebuild_2026_10_22/GS4_pointed_gas_offset/README.md 05008dbd16"),
    ("10^(+0.022), GS4 measured + 1 SE", 10 ** 0.022, "same"),
    ("10^(+0.092), the hydrostatic-free gas bracket (ZN3's job)", 10 ** 0.092, "rebuild_2026_10_22/ZN4_cluster_resolution/README.md beb7848376"),
    ("10^(+0.111), X-COP's gas scale (GS4 excludes it at > 5 SE)", 10 ** 0.111, "rebuild_2026_10_22/GS4_pointed_gas_offset/README.md 05008dbd16"),
    ("1.0615/1.034, the two f* cells", 1.0615 / 1.034, "qwen_4_push/AGENTS_2026_12_11/BRIEF.md"),
    ("0.686/0.672, the two h cells", 0.686 / 0.672, "PREREG_OPEN_ROWS.md c80879dc2c §1(b)"),
]
FAC = [dict(what=w, factor=float(f), dex=float(math.log10(f)), source=s) for w, f, s in factors]
bestfix = max(FAC, key=lambda r: r["factor"])
P("")
P(f"the factor the model's outer DeltaSigma needs: F_req = 10^L0 = {F_req:.6f}   (L0 = {L0:+.9f})")
P(f"  {'record-fixed factor':64s} {'value':>8s} {'dex':>8s}   gap to F_req")
for r in FAC:
    P(f"  {r['what']:64s} {r['factor']:8.4f} {r['dex']:+8.4f}   x{F_req/r['factor']:.4f} ({math.log10(F_req/r['factor']):+.4f} dex)")
P(f"  largest record-fixed factor: {bestfix['factor']:.4f} ({bestfix['what']}); required {F_req:.4f}; gap x{F_req/bestfix['factor']:.4f} = {math.log10(F_req/bestfix['factor']):+.4f} dex")
# share sensitivity: three points (X chain, 5.41, 7.0) -> slope per decade and per ln
Xs = [X0, CELLS["X_fitted"], 7.0]; Ls = [L0, [r for r in TABLE if r["variant"] == "V1"][0]["L672"], [r for r in TABLE if r["variant"] == "VX7"][0]["L672"]]
s1 = (Ls[1] - Ls[0]) / math.log10(Xs[1] / Xs[0]); s2 = (Ls[2] - Ls[1]) / math.log10(Xs[2] / Xs[1])
slope_dec = 0.5 * (s1 + s2); slope_ln = slope_dec / math.log(10.0); agree = abs(s1 - s2) / abs(slope_dec)
X_req_bar = X0 * 10 ** ((BAR - L0) / slope_dec)
X_req_zero = X0 * 10 ** ((0.0 - L0) / slope_dec)
r_track = [r for r in TABLE if r["variant"] == "V4track541"][0]
X_req_bar_track = CELLS["X_fitted"] * 10 ** ((BAR - r_track["L672"]) / slope_dec)
X_req_bar_both = max(X0 * 10 ** ((BAR - L0) / slope_dec), X0 * 10 ** ((BAR - L0b) / slope_dec))
X_req_zero_both = max(X0 * 10 ** ((0.0 - L0) / slope_dec), X0 * 10 ** ((0.0 - L0b) / slope_dec))
X_req_bar_track_both = max(CELLS["X_fitted"] * 10 ** ((BAR - r_track["L672"]) / slope_dec), CELLS["X_fitted"] * 10 ** ((BAR - r_track["L686"]) / slope_dec))
X_req_zero_track_both = max(CELLS["X_fitted"] * 10 ** ((0.0 - r_track["L672"]) / slope_dec), CELLS["X_fitted"] * 10 ** ((0.0 - r_track["L686"]) / slope_dec))
P("")
P(f"share sensitivity dL/dlog10X: {s1:+.4f} (5.271456->5.41) and {s2:+.4f} (5.41->7.0); adopted {slope_dec:+.4f} per decade "
  f"(= {slope_ln:+.4f} per ln X), disagreement {agree:.2%}")
P(f"required share (per h cell, h 0.672 / h 0.686): native shape X = {X_req_bar:.3f} / "
  f"{X0*10**((BAR-L0b)/slope_dec):.3f} to reach the bar, {X_req_zero:.3f} / {X0*10**((0.0-L0b)/slope_dec):.3f} for a zero offset; "
  f"fair-share tracking X = {X_req_bar_track:.3f} / {CELLS['X_fitted']*10**((BAR-r_track['L686'])/slope_dec):.3f} to reach the bar")
P(f"required share in BOTH h cells (the frozen bar): X = {X_req_bar_both:.3f} native, {X_req_bar_track_both:.3f} tracking; "
  f"zero offset {X_req_zero_both:.3f} native, {X_req_zero_track_both:.3f} tracking; fitted 5.41, chain {X0:.6f}")

# ---------------------------------------------------------------- the paths (exact additive decomposition)
def get(v): return [r for r in TABLE if r["variant"] == v][0]
P1 = [("BASE", L0), ("V1", get("V1")["L672"]), ("MAXFAV", get("MAXFAV")["L672"]), ("MAXFAVg111", get("MAXFAVg111")["L672"])]
PATH = dict(steps=[], start=L0, end=P1[-1][1])
for (a, la), (b, lb) in zip(P1[:-1], P1[1:]):
    PATH["steps"].append(dict(frm=a, to=b, d=lb - la))
PATH["sum"] = sum(s["d"] for s in PATH["steps"]); PATH["residual"] = PATH["end"]; PATH["closed"] = abs(PATH["end"]) <= BAR
P("")
P("exact decomposition along the most favourable record-permitted path (each step a computed cell, so the sum is exact):")
for s in PATH["steps"]:
    P(f"  {s['frm']:10s} -> {s['to']:10s}  d {s['d']:+.6f} dex")
P(f"  sum of steps {PATH['sum']:+.6f}; endpoint {PATH['end']:+.6f} (= L0 + sum, d {L0+PATH['sum']-PATH['end']:+.1e}); "
  f"residual {PATH['residual']:+.6f} dex = {PATH['residual']/0.027826037:+.2f} sigma_L; bar {BAR:.6f}")

# ---------------------------------------------------------------- the gate-side reading (no |Z| mapping printed)
GATE = {}
for h in ("h0672", "h0686"):
    k = K1[h]; meas, pred, s = k["M3"]["meas"], k["M3"]["pred"], k["M3"]["s"]
    pred_need = meas - 2 * s
    GATE[h] = dict(meas=meas, pred=pred, s=s, Z=k["M3"]["Z"], pred_needed=pred_need, factor_needed=pred_need / pred,
                   cold_excess=pred - 1.0, factor_on_cold=(pred_need - 1.0) / (pred - 1.0))
    P(f"gate bridge {h}: meas {meas:.6f}, pred {pred:.6f}, s {s:.6f}, Z {k['M3']['Z']:+.6f}; |Z| <= 2 needs pred >= {pred_need:.6f} "
      f"= x{pred_need/pred:.4f} on the model's outer amplitude ({GATE[h]['factor_on_cold']:.2f} x on its (pred-1) excess)")
P("  (no mapped |Z| is printed: the grader's denominator is the law-lensed baryon profile with the record's EFE table, which this lane does not build;")
P("   criteria §8 is not reached because no variant qualifies. The exact recomputation is the named open step.)")

# ---------------------------------------------------------------- the word
qual = [r for r in TABLE if r["closes"] and r["record_fixed"]]
near = [r for r in TABLE if r["closes"] and not r["record_fixed"]]
best_single = min([r for r in TABLE if r["record_fixed"] and r["variant"] not in ("BASE",)], key=lambda r: r["L672"])
WORD = "OFFSET-EXPLAINED" if qual else "OFFSET-IRREDUCIBLE"
P("")
P(f"qualifying variants (one normalization, record-fixed value, |L| <= {BAR:.6f} in both h cells): {[r['variant'] for r in qual] or 'NONE'}")
P(f"variants that close but are not record-fixed: {[r['variant'] for r in near] or 'NONE'}")
P(f"WORD: {WORD}")
P(f"  best single record-fixed variant: {best_single['variant']} at L {best_single['L672']:+.6f} (residual {best_single['L672']/0.027826037:+.2f} sigma_L), "
  f"moves the offset by {best_single['dL672']:+.6f} dex of {L0:+.6f}")
P(f"  joint envelope MAXFAV: L {get('MAXFAV')['L672']:+.6f} ({get('MAXFAV')['L672']/0.027826037:+.2f} sigma_L); with X-COP's gas scale: "
  f"{get('MAXFAVg111')['L672']:+.6f} ({get('MAXFAVg111')['L672']/0.027826037:+.2f} sigma_L)")
P(f"  the four families, most favourable single value each: share {get('V1')['dL672']:+.6f} (the 5.41 share);")
P(f"    member-fraction: {dM:+.6f} in the direction that makes the offset LARGER on the 326-member stack (so it contributes 0 to closure);")
P(f"    projection/h-cell: best {get('V3los')['dL672']:+.6f} (LOS 3.5 Mpc); q two-sided {get('V3q')['dL672']:+.6f} (q:=1) / {get('V3qi')['dL672']:+.6f} (q:=1/q), both worse than the record's own q; "
  f"h-cell span {L0b-L0:+.6f};")
P(f"    continuation: best {get('V4track541')['dL672']:+.6f} (fair-share tracking at 5.41); the r > x_edge R200 tail itself: "
  f"{get('V4notail')['dL672']:+.6f} (no tail), {get('V4native')['dL672']:+.6f} (r^-2.65), {get('V4iso')['dL672']:+.6f} (r^-2).")
b = get("BASE")
P(f"  the offset is a LEVEL, not an outer-continuation effect: L_anc {b['L_anc672']:+.6f} (Z {b['Z_anc672']:+.2f}) vs L_out {b['L672']:+.6f} (Z {b['Z672']:+.2f}); "
  f"the data/model factor is {10**b['L_anc672']:.3f} at 0.5-1.4 Mpc and {10**b['L672']:.3f} at 1.9-3.05 Mpc")

RES = dict(lane="QW10_G13A_THEORY", criteria=CRIT, wave="2026-12-12", bar=dict(sL=0.027826037, two_sL=BAR),
           cells=C, variants=VAR, sets=CELLS["sets"], fc=CELLS["Fc"], diag=CELLS["diag"], inputs=CELLS["inputs"],
           footing_maxrel=CELLS["footing_maxrel"],
           L0=dict(h0672=L0, h0686=L0b), k0=K0, k0_max_abs_d=K0max, k1=K1, dM=dM, table=TABLE,
           factors=dict(F_req=F_req, rows=FAC, best_record=bestfix),
           share=dict(points=[dict(X=x, L=l) for x, l in zip(Xs, Ls)], slope_dec=slope_dec, slope_ln=slope_ln,
                      s1=s1, s2=s2, disagree=agree, X_req_bar=X_req_bar, X_req_zero=X_req_zero, X_req_bar_track=X_req_bar_track,
                      X_req_bar_both=X_req_bar_both, X_req_zero_both=X_req_zero_both,
                      X_req_bar_track_both=X_req_bar_track_both, X_req_zero_track_both=X_req_zero_track_both,
                      X_fitted=CELLS["X_fitted"], X_chain=X0),
           fs61=FS61, path=PATH, gate=GATE, verdict=dict(word=WORD, qualifying=[r["variant"] for r in qual], closing_not_fixed=[r["variant"] for r in near],
                                              best_single=best_single["variant"], best_single_L=best_single["L672"],
                                              maxfav=get("MAXFAV")["L672"], maxfav_g111=get("MAXFAVg111")["L672"],
                                              rule="a variant qualifies iff one named change, a value already printed in a committed record file, and |L| <= 2 sL in both h cells"))
json.dump(RES, open(os.path.join(HERE, "QW10_G13A_THEORY_results.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "qw10_decomp.out"), "w").write("\n".join(OUT) + "\n")
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
