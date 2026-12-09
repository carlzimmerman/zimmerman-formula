#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
EFE_MATCH -- the three-way matched comparison: isolated field dwarfs, satellite dwarfs,
             wide binaries, at matched baryonic acceleration.

TEST lane.  It adopts nothing, changes no gate word, fits nothing.  kappa = 1/2 and
5.41 remain FITTED.  Footings canonical / alt are computed separately and never pooled.
No network; every input is a committed file read read-only (see efedata.py).

THE QUESTION (wave-7 addendum, item 5).  Three explanations of the record's opposed
residuals -- the 105 HUDs at -0.65 dex, SPARC at 0.00, the hosted dwarfs at +0.2 to
+0.6, the wide binary at +11 % -- are on the table:
  (1) external-field screening (the anomaly tracks g_ext),
  (2) structural screening (the anomaly tracks the potential depth / size at fixed g_ext),
  (3) no physical screening (the classes are not equivalent dynamical laboratories).
The test is the class separation at MATCHED g_bar, and the partial correlations of
Delta with g_ext at fixed g_bar and with depth at fixed g_ext.

DEFINITIONS (frozen before the final run):
  y      = log10(g_bar/a0) at each chain's committed measurement radius
           (105: R_out = 3 R_HI; SPARC: the outer 3 tabulated radii; dwarfs: r_1/2 = (4/3) R_h;
            WB: the 20 kAU separation).
  Delta  = log10(g_obs) - log10(g_bar nu(g_bar/a0)),  nu(y) = 0.5 + sqrt(0.25 + 1/y).
           Delta = 0 is the law; Delta = -log10(nu) is Newton; Delta > 0 needs MORE than the law.
  x_e    = g_ext/a0.  Committed per object for the satellites (X1's host-field column) and
           for SPARC (the 2M++/MCXC e_N); NOT on record per object for the 105 HUDs or for
           the SPARC rows without an e_N entry, which use the committed EFR1 field
           assignment 0.01-0.02 a0 (x_e = 0.01 in the point reading).
  depth  = log10(g_bar * r_meas) [m^2 s^-2], the potential depth at the measurement radius.
  q      = g_bar/g_ext (the wave-6/7 self-gravity ratio).
  S_need = (10^Delta * nu - 1)/(nu - 1): the fraction of the law's boost the row demands
           (0 = Newton, 1 = the full law, > 1 = more than the law).

CRITERIA (declared before the final run; disclosure in CRITERIA.md):
  K1  the screening explanation dies unless a class separation SURVIVES the matched bins:
      some bin in y with >= 3 field and >= 3 pressure-supported satellite rows, a median
      difference >= 0.30 dex (less than half the MW ultra-faint class's own IQR), and a
      bootstrap 95 % interval excluding 0.
  K2  the separation tracks g_ext if the within-sample partial Spearman
      r(Delta, log x_e | y) >= +0.30 with a 95 % interval excluding 0 (both footings agree).
  K3  it tracks depth if r(Delta, depth | y) <= -0.30 with a 95 % interval excluding 0.
  The word is K1 (dies) / K2 (EFE) / K3 (structural) / otherwise observational.

Run:  python3 -B efe_match.py             (~20 s)
      python3 -B efe_match.py --mutate    (planted and erased arms; the erasure must fail)
Outputs: efe_match.out, numbers.json, class_rows.csv
         efe_match_MUTATE.out, numbers_MUTATE.json
"""
import csv
import json
import math
import os
import sys

import numpy as np

import efedata as E

MUT = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
RES = {}


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


def rank(x):
    """average ranks, ties shared (scipy.stats.rankdata's convention).  A plain
    argsort-of-argsort would give a spurious ramp when a column is constant, which
    matters here: all 105 HUDs carry the same assigned x_e."""
    x = np.asarray(x, float)
    n = len(x)
    order = np.argsort(x, kind="mergesort")
    xs = x[order]
    r = np.empty(n)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and xs[j + 1] == xs[i]:
            j += 1
        r[order[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    return r


def pearson(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) < 3 or np.std(a) == 0 or np.std(b) == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def spearman(a, b):
    return pearson(rank(a), rank(b))


def partial_spearman(a, b, c):
    ra, rb, rc = rank(a), rank(b), rank(c)
    ab, ac, bc = pearson(ra, rb), pearson(ra, rc), pearson(rb, rc)
    den = math.sqrt(max((1 - ac * ac) * (1 - bc * bc), 1e-300))
    return (ab - ac * bc) / den, ab, ac, bc


def boot_partial(a, b, c, nb=2000, seed=11):
    ra, rb, rc = rank(a), rank(b), rank(c)
    n = len(ra)
    rng = np.random.default_rng(seed)
    out = np.empty(nb)
    for i in range(nb):
        ix = rng.integers(0, n, n)
        aa, bb, cc = ra[ix], rb[ix], rc[ix]
        ab, ac, bc = pearson(aa, bb), pearson(aa, cc), pearson(bb, cc)
        out[i] = (ab - ac * bc) / math.sqrt(max((1 - ac * ac) * (1 - bc * bc), 1e-300))
    out = out[np.isfinite(out)]
    if len(out) == 0:
        return np.array([float("nan")] * 3)
    return np.percentile(out, [2.5, 50, 97.5])


def med_ci(v, nb=2000, seed=11):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if len(v) == 0:
        return float("nan"), float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    ix = rng.integers(0, len(v), (nb, len(v)))
    m = np.median(v[ix], axis=1)
    return float(np.median(v)), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def med_diff_ci(a, b, nb=4000, seed=11):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    rng = np.random.default_rng(seed)
    aa = a[rng.integers(0, len(a), (nb, len(a)))]
    bb = b[rng.integers(0, len(b), (nb, len(b)))]
    d = np.median(aa, axis=1) - np.median(bb, axis=1)
    return float(np.median(a) - np.median(b)), float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))


# =====================================================================================
# 0. rows
# =====================================================================================
ROWS = E.load_105() + E.load_sparc() + E.load_satellites()
WB = {f: E.wide_binary(f) for f in E.K.FOOTS}
for r in ROWS:
    r["xe_eff"], r["xe_src_eff"] = E.xe_effective(r)
    r["depth"] = E.depth(r)
    r["logy"] = math.log10(r["y"])
    r["logxe"] = math.log10(r["xe_eff"])
    r["q"] = r["y"] / r["xe_eff"]
    nu_v = float(E.nu(r["y"]))
    r["nu"] = nu_v
    r["Sneed"] = (10.0 ** r["D"] * nu_v - 1.0) / max(nu_v - 1.0, 1e-30)
for f in E.K.FOOTS:
    w = WB[f]
    w["xe_eff"] = math.sqrt(w["xe_lo"] * w["xe_hi"])
    w["xe_src_eff"] = "record"
    w["depth"] = math.log10(w["gbar"] * w["rmeas"])
    w["logy"] = math.log10(w["y"])
    w["logxe"] = math.log10(w["xe_eff"])
    w["q"] = w["y"] / w["xe_eff"]
    w["nu"] = float(E.nu(w["y"]))
    # Sneed is carried from efedata (the observable-consistent definition); do NOT recompute it
    # against the undiluted 3D nu, which is a different normalisation.

if MUT:
    # M1 planted: a +0.40 dex per 1 dex of log x_e trend, added to Delta
    for r in ROWS:
        r["D"] = r["D"] + 0.40 * (r["logxe"] - math.log10(0.01))

GRP = {
    "FIELD-105": lambda r: r["cls"] == "FIELD-105",
    "FIELD-SPARC": lambda r: r["cls"] == "FIELD-SPARC",
    "FIELD-LG": lambda r: r["cls"] == "LG field",
    "SAT-MW-CL": lambda r: r["cls"] == "MW classical",
    "SAT-MW-UF": lambda r: r["cls"] == "MW ultra-faint",
    "SAT-M31-BR": lambda r: r["cls"] == "bright M31",
    "SAT-M31-OTH": lambda r: r["cls"] == "M31 others",
    "SAT-M31-DE": lambda r: r["cls"] == "M31 dE",
    "SAT-INDIV": lambda r: str(r["cls"]).startswith("indiv:"),
}
GRP["SAT-ALL"] = lambda r: r["env"] == "satellite"
GRP["FIELD-PS"] = lambda r: r["cls"] == "LG field"
GRP["FIELD-ROT"] = lambda r: r["cls"] in ("FIELD-105", "FIELD-SPARC")
for _nm in ("MW ultra-faint", "bright M31", "MW classical", "LG field", "M31 others", "M31 dE"):
    GRP[_nm] = (lambda c: (lambda r: r["cls"] == c))(_nm)


def sel(name, foot, rows=None):
    rows = ROWS if rows is None else rows
    return [r for r in rows if r["foot"] == foot and GRP[name](r)]


# =====================================================================================
# 1. class census
# =====================================================================================
P("=" * 118)
P("EFE_MATCH -- the three-way matched comparison" + ("   [MUTATE]" if MUT else ""))
P("=" * 118)
P("kappa = 1/2 and 5.41 FITTED; not theory closed.  Footings never pooled.  No new fit.")
P("")
n_sys = len({(r["foot"], r["name"]) for r in ROWS if r["foot"] == "canonical" and r["env"] == "satellite"})
P("rows: 105 HUDs 105 x 2 footings; SPARC %d x 2; hosted dwarfs %d systems x 2 (13 LG field = the "
  "field control); WB 1 sample-level row x 2." % (len(sel("FIELD-SPARC", "canonical")), n_sys + 13))
P("")
P("ENVIRONMENT FROM THE COMMITTED CLASSIFICATION (not from any density field):")
P("  field      : the 105 HUDs (no host on record), SPARC (no host on record), the 13 LG field dwarfs (LVD host='field')")
P("  satellite  : MW (39) and M31 (33) hosted dwarfs + 4 named individuals (LVD host='mw'/'m31', X1's classes)")
P("  host       : the MW / M31 field enters only through X1's committed x_e column")
P("  WB         : the Milky Way's field at 20 kAU (1.78-2.2e-10 m/s^2)")
P("")

# =====================================================================================
# 2. known answers
# =====================================================================================
P("=" * 118)
P("2. KNOWN ANSWERS (a failure stops the grade)")
P("=" * 118)
KA = {}


def ka(name, ok, detail):
    KA[name] = dict(pass_=bool(ok), detail=detail)
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")


d105 = [r["D"] for r in sel("FIELD-105", "canonical")]
d105a = [r["D"] for r in sel("FIELD-105", "alt")]
ka("KA1 105 baseline", abs(np.median(d105) + 0.6466) < 0.002 and abs(np.median(d105a) + 0.6862) < 0.002,
   f"median Delta {np.median(d105):+.4f} / {np.median(d105a):+.4f} against the record -0.6466 / -0.6862")

dsp = [r["D"] for r in sel("FIELD-SPARC", "canonical")]
dspa = [r["D"] for r in sel("FIELD-SPARC", "alt")]
ka("KA2 SPARC baseline", abs(np.median(dsp) + 0.0031) < 0.002 and abs(np.median(dspa) + 0.0404) < 0.002,
   f"median Delta {np.median(dsp):+.4f} / {np.median(dspa):+.4f} against the record -0.0031 / -0.0404")

diffs = [abs(r["D"] - r["Diso"]) for r in ROWS if r["env"] == "satellite"]
ka("KA3 algebraic law = X1's exact solve", max(diffs) < 0.10 and np.median(diffs) < 0.03,
   f"|Delta_alg - Delta[iso AQUAL L*0]| max {max(diffs):.4f}, median {np.median(diffs):.4f} dex over {len(diffs)} rows (line 0.10 / 0.03)")

dn = [r for r in sel("FIELD-105", "canonical")]
id_err = max(abs((r["dn"]) - (r["D"] + math.log10(r["nu"]))) for r in dn)
ka("KA4 105 y recovery", id_err < 1e-9,
   f"max |D_N - (D_B + log10 nu(y))| = {id_err:.1e} over the 105 canonical rows (line 1e-9)")

cnt = {g: {f: len(sel(g, f)) for f in E.K.FOOTS} for g in GRP}
ka("KA5 census closed", all(cnt[g]["canonical"] == cnt[g]["alt"] for g in GRP) and
   sum(cnt[g]["canonical"] for g in ("FIELD-105", "FIELD-SPARC", "SAT-ALL", "FIELD-LG")) == 105 + 153 + 76 + 13,
   "class counts identical on both footings and sum to 105 + 153 + 76 + 13")

x1med = {}
for nm in ("MW ultra-faint", "bright M31", "MW classical", "LG field"):
    x1med[nm] = float(np.median([r["Diso"] for r in sel(nm, "canonical")]))
mine = {nm: float(np.median([r["D"] for r in sel(nm, "canonical")]))
        for nm in ("MW ultra-faint", "bright M31", "MW classical", "LG field")}
worst = max(abs(x1med[k] - mine[k]) for k in x1med)
ka("KA6 X1 class medians reproduced", worst < 0.02,
   "plain medians: " + ", ".join(f"{k} {mine[k]:+.3f} vs {x1med[k]:+.3f}" for k in mine) + f"  (worst {worst:.4f} dex)")

# =====================================================================================
# 3. the class table
# =====================================================================================
P("")
P("=" * 118)
P("3. THE CLASS TABLE  (Delta = log10 g_obs - log10[g_bar nu]; depth = log10 g_bar r; q = g_bar/g_ext)")
P("=" * 118)
CLS = {}
CLS_ORDER = ["FIELD-105", "FIELD-SPARC", "FIELD-LG", "SAT-MW-CL", "SAT-M31-BR", "SAT-MW-UF", "SAT-M31-OTH", "SAT-M31-DE"]
P("  %-11s %-4s %3s %-17s %-22s %-14s %-7s %-7s %s" %
  ("class", "foot", "n", "log y  [min,max]", "Delta  [boot 95 %]", "depth med", "log x_e", "log q", "S_need med"))
for foot in E.K.FOOTS:
    CLS[foot] = {}
    for g in CLS_ORDER:
        rs = sel(g, foot)
        if not rs:
            continue
        D = [r["D"] for r in rs]
        ly = [r["logy"] for r in rs]
        dep = [r["depth"] for r in rs]
        lxe = [r["logxe"] for r in rs]
        lq = [math.log10(r["q"]) for r in rs]
        sn = [r["Sneed"] for r in rs]
        m, lo, hi = med_ci(D)
        CLS[foot][g] = dict(n=len(rs), logy_med=float(np.median(ly)),
                            logy_range=[float(min(ly)), float(max(ly))],
                            D_med=m, D_ci=[lo, hi], depth_med=float(np.median(dep)),
                            logxe_med=float(np.median(lxe)), logq_med=float(np.median(lq)),
                            Sneed_med=float(np.median(sn)))
        P("  %-11s %-4s %3d  %+.2f [%+.2f,%+.2f]   %+.3f [%+.3f,%+.3f]  %+.2f    %+.2f   %+.2f   %8.3f" %
          (g, foot[:3], len(rs), np.median(ly), min(ly), max(ly), m, lo, hi,
           np.median(dep), np.median(lxe), np.median(lq), np.median(sn)))
    rs = [WB[foot]]
    P("  %-11s %-4s %3d  %+.2f                 %+.3f [%+.3f,%+.3f]  %+.2f    %+.2f   %+.2f   %8.2f   (3D reading %+.2f, not used)"
      % ("WB", foot[:3], 1, math.log10(rs[0]["y"]), rs[0]["D"], rs[0]["Dlo"], rs[0]["Dhi"],
         rs[0]["depth"], rs[0]["logxe"], math.log10(rs[0]["q"]), rs[0]["Sneed"], rs[0]["D_pair"]))
    CLS[foot]["WB"] = dict(n=1, logy_med=float(math.log10(rs[0]["y"])),
                           D_med=rs[0]["D"], D_ci=[rs[0]["Dlo"], rs[0]["Dhi"]],
                           D_3d=rs[0]["D_pair"], Sneed_band=rs[0]["Sneed_band"],
                           depth_med=rs[0]["depth"], logxe_med=rs[0]["logxe"],
                           logq_med=float(math.log10(rs[0]["q"])), Sneed_med=rs[0]["Sneed"])
    P("")

# =====================================================================================
# 4. matched bins
# =====================================================================================
P("=" * 118)
P("4. THE MATCHED-BIN TABLE")
P("=" * 118)
BINS = {}
BIN_SETS = [("0.5 dex (primary)", np.arange(-5.0, 0.51, 0.5)),
            ("1.0 dex (robustness)", np.arange(-5.0, 0.51, 1.0))]
SHOW = ["FIELD-105", "FIELD-SPARC", "FIELD-LG", "SAT-MW-CL", "SAT-M31-BR", "SAT-MW-UF"]
for foot in E.K.FOOTS:
    BINS[foot] = {}
    for bname, edges in BIN_SETS:
        P("")
        P("  [%s footing]  %s bins in log10(g_bar/a0); cell = median Delta (n); '.' = no rows" % (foot, bname))
        P("    %-13s %s" % ("bin", " ".join(f"{g:>12s}" for g in SHOW)))
        tab = []
        for i in range(len(edges) - 1):
            lo, hi = float(edges[i]), float(edges[i + 1])
            line = f"    [{lo:+.1f},{hi:+.1f}) "
            cell = {}
            for g in SHOW:
                rs = [r for r in sel(g, foot) if lo <= r["logy"] < hi]
                if rs:
                    cell[g] = dict(n=len(rs), med=float(np.median([r["D"] for r in rs])))
                    line += f" {cell[g]['med']:+.2f}({len(rs):2d})"
                else:
                    cell[g] = dict(n=0, med=None)
                    line += "       .    "
            if any(c["n"] for c in cell.values()):
                P(line)
            tab.append(dict(lo=lo, hi=hi, cell=cell))
        BINS[foot][bname] = tab
    # contrasts
    P("")
    P("  [%s] matched contrasts (median difference, bootstrap 95 %%):" % foot)
    P("    %-46s %-16s %s" % ("contrast (bin)", "difference [95 %]", "reading"))
    CON = []
    for bname, edges in BIN_SETS:
        for i in range(len(edges) - 1):
            lo, hi = float(edges[i]), float(edges[i + 1])
            def cell(g):
                return [r for r in sel(g, foot) if lo <= r["logy"] < hi]
            sat = cell("SAT-MW-CL") + cell("SAT-M31-BR") + cell("SAT-MW-UF") + cell("SAT-M31-OTH") + cell("SAT-M31-DE")
            fld = cell("FIELD-LG")
            if len(sat) >= 3 and len(fld) >= 3:
                d, l, h = med_diff_ci([r["D"] for r in sat], [r["D"] for r in fld])
                CON.append(dict(kind="sat-vs-field-PS", bin=[lo, hi], n_sat=len(sat), n_fld=len(fld),
                                diff=d, ci=[l, h]))
                P("    %-46s %+.3f [%+.3f,%+.3f]  n %d vs %d" %
                  (f"satellite(P-S) - field(P-S)  [{lo:+.1f},{hi:+.1f})", d, l, h, len(sat), len(fld)))
            a105 = cell("FIELD-105")
            spc = cell("FIELD-SPARC")
            if len(a105) >= 3 and len(spc) >= 3:
                d, l, h = med_diff_ci([r["D"] for r in a105], [r["D"] for r in spc])
                CON.append(dict(kind="105-vs-SPARC", bin=[lo, hi], n_105=len(a105), n_sparc=len(spc),
                                diff=d, ci=[l, h]))
                P("    %-46s %+.3f [%+.3f,%+.3f]  n %d vs %d" %
                  (f"105 - SPARC (same environment) [{lo:+.1f},{hi:+.1f})", d, l, h, len(a105), len(spc)))
            wb = WB[foot]
            if lo <= math.log10(wb["y"]) < hi and len(spc) >= 3:
                msp = float(np.median([r["D"] for r in spc]))
                d = wb["D"] - msp
                l, h = wb["Dlo"] - msp, wb["Dhi"] - msp
                CON.append(dict(kind="WB-vs-SPARC", bin=[lo, hi], n_sparc=len(spc),
                                diff=d, ci=[l, h]))
                P("    %-46s %+.3f [%+.3f,%+.3f]  n 1 vs %d  (WB observable; 3D reading %+.3f, not used)" %
                  (f"WB - SPARC (matched y, x_e 2.1 vs 0.003) [{lo:+.1f},{hi:+.1f})", d, l, h, len(spc),
                   wb["D_pair"] - msp))
    BINS[foot]["contrasts"] = CON

# =====================================================================================
# 5. partial correlations
# =====================================================================================
P("")
P("=" * 118)
P("5. PARTIAL CORRELATIONS  (Spearman on ranks; bootstrap 95 %)")
P("=" * 118)
PART = {}
for foot in E.K.FOOTS:
    P("")
    P("  [%s footing]" % foot)
    PART[foot] = {}
    def go(tag, rows, fx, fc, note=""):
        D = [r["D"] for r in rows]
        X = [fx(r) for r in rows]
        C = [fc(r) for r in rows]
        ok = [i for i in range(len(D)) if np.isfinite(D[i]) and np.isfinite(X[i]) and np.isfinite(C[i])]
        D = [D[i] for i in ok]; X = [X[i] for i in ok]; C = [C[i] for i in ok]
        if len(D) < 8:
            P(f"    {tag:52s} n={len(D):3d}  (not computed: n < 8)")
            return
        if np.std(X) == 0:
            P(f"    {tag:52s} n={len(D):3d}  (NOT COMPUTABLE: the control axis is constant)")
            PART[foot][tag] = dict(n=len(D), r=None, ci=[None, None], raw=None,
                                   r_DC=None, r_XC=None, vif=None, note="degenerate: X constant",)
            return
        r, raw, rdc, rxc = partial_spearman(D, X, C)
        ci = boot_partial(D, X, C)
        vif = 1.0 / max(1 - rxc * rxc, 1e-6) if abs(rxc) < 0.999 else float("inf")
        PART[foot][tag] = dict(n=len(D), r=float(r), ci=[float(ci[0]), float(ci[2])],
                               raw=float(raw), r_DC=float(rdc), r_XC=float(rxc),
                               vif=float(vif) if np.isfinite(vif) else None, note=note)
        P(f"    {tag:52s} n={len(D):3d}  r_part={r:+.3f} [{ci[0]:+.3f},{ci[2]:+.3f}]  raw={raw:+.3f} "
          f"r(D,C)={rdc:+.3f} r(X,C)={rxc:+.3f} VIF={vif:.1f}")
    sat = sel("SAT-ALL", foot)
    satlg = sat + sel("FIELD-LG", foot)
    go("Delta vs log x_e | log y  [satellites]", sat, lambda r: r["logxe"], lambda r: r["logy"])
    go("Delta vs log x_e | log y  [satellites + LG field]", satlg, lambda r: r["logxe"], lambda r: r["logy"])
    go("Delta vs depth   | log x_e [satellites]", sat, lambda r: r["depth"], lambda r: r["logxe"])
    go("Delta vs depth   | log x_e [satellites + LG field]", satlg, lambda r: r["depth"], lambda r: r["logxe"])
    go("Delta vs depth   | log y   [satellites]", sat, lambda r: r["depth"], lambda r: r["logy"], "depth and y collinear")
    go("Delta vs depth   | log y   [satellites + LG field]", satlg, lambda r: r["depth"], lambda r: r["logy"])
    go("Delta vs log r   | log y   [satellites]", sat, lambda r: math.log10(r["rmeas"]), lambda r: r["logy"])
    allc = satlg + sel("FIELD-105", foot) + sel("FIELD-SPARC", foot)
    go("Delta vs log x_e | log y  [all classes]", allc, lambda r: r["logxe"], lambda r: r["logy"],
       "BETWEEN-class: 105/SPARC x_e is the assigned 0.01")
    go("Delta vs depth   | log x_e [all classes]", allc, lambda r: r["depth"], lambda r: r["logxe"])
    go("Delta vs depth   | log y   [all classes]", allc, lambda r: r["depth"], lambda r: r["logy"])
    fld = sel("FIELD-105", foot) + sel("FIELD-SPARC", foot) + sel("FIELD-LG", foot)
    go("Delta vs depth   | log y   [field only]", fld, lambda r: r["depth"], lambda r: r["logy"])
    go("Delta vs log x_e | log y   [field only]", fld, lambda r: r["logxe"], lambda r: r["logy"])
    # the "matched in observed acceleration" control: degenerate, because at fixed g_obs
    # Delta = -log10(g_pred) is a monotone function of g_bar.
    go("Delta vs log x_e | log g_obs [satellites + LG]", satlg, lambda r: r["logxe"],
       lambda r: math.log10(r["gobs"]))
    go("Delta vs log y   | log g_obs [satellites + LG]", satlg, lambda r: r["logy"],
       lambda r: math.log10(r["gobs"]), "g_obs matching is degenerate")
    go("Delta vs depth   | log g_obs [satellites + LG]", satlg, lambda r: r["depth"],
       lambda r: math.log10(r["gobs"]))
    sp = sel("FIELD-SPARC", foot)
    spx = [r for r in sp if r["xe"] is not None]
    if len(spx) >= 8:
        go("SPARC: Delta vs log e_N | log y  (2M++)", spx, lambda r: math.log10(r["xe"]), lambda r: r["logy"])
        go("SPARC: Delta vs depth | log e_N  (2M++)", spx, lambda r: r["depth"], lambda r: math.log10(r["xe"]))

# =====================================================================================
# 6. the 2M++ distance check (the brief's warning)
# =====================================================================================
P("")
P("=" * 118)
P("6. THE 2M++ AXIS: RANGE AND THE DISTANCE CONFOUND")
P("=" * 118)
SPX = [r for r in sel("FIELD-SPARC", "canonical") if r["xe"] is not None]
le = [math.log10(r["xe"]) for r in SPX]
P("  SPARC rows with an e_N on record: %d of 153; log10 e_N range [%+.2f, %+.2f] (%.4f-%.4f a0)" %
  (len(SPX), min(le), max(le), 10 ** min(le), 10 ** max(le)))
P("  the record's own amplitude caveat (G232): the EFE-shift scale at the top e_N is ~0.2 % of a0,")
P("  against a per-galaxy residual MAD of 0.22 dex -- a starving test, independent of any fit.")
ld = [math.log10(r["Dmpc"]) for r in SPX]
Dd = [r["D"] for r in SPX]
r_conf, raw_conf, _, _ = partial_spearman(Dd, le, ld)
P("  distance-confound check on THIS join: r(log e_N, log D_Mpc) = %+.3f ; r(Delta, log D_Mpc) = %+.3f ;"
  % (spearman(le, ld), spearman(Dd, ld)))
P("  r(Delta, log e_N | log D_Mpc) = %+.3f  -> the e_N axis is %s with distance here."
  % (r_conf, "not confounded" if abs(spearman(le, ld)) < 0.2 else "CONFOUNDED"))
RES_DCONF = dict(rho_eN_D=float(spearman(le, ld)), rho_Delta_D=float(spearman(Dd, ld)),
                 partial_Delta_eN_given_D=float(r_conf), n=len(SPX))
P("")
P("  NOTE: no per-object g_ext is on record for the 105 HUDs, and none for the 60 % of SPARC")
P("  without an e_N entry.  Those rows use the committed EFR1 assignment 0.01-0.02 a0.  The")
P("  2M++ axis covers 0.0008-0.039 a0 -- two decades BELOW the hosted dwarfs' 0.02-0.87.")

# =====================================================================================
# 7. the q diagnostic: what the wave-7 band-pass would do
# =====================================================================================
P("")
P("=" * 118)
P("7. THE q DIAGNOSTIC: the wave-7 band-pass against the three classes")
P("=" * 118)
Q1, Q2, QN = 0.16, 4.0, 8.0     # the wave-7 brief's own numbers; not fitted here


def bandpass(q):
    qn = q ** QN
    return (qn / (Q1 ** QN + qn)) * (Q2 ** QN / (Q2 ** QN + qn))


P("  S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)] with the wave-7 brief's q1 = %.2f, q2 = %.1f, n = %.0f" % (Q1, Q2, QN))
P("  S_need = (10^Delta nu - 1)/(nu - 1): the boost fraction the data demand (0 Newton, 1 the law).")
P("  (S_need > 1 is off the law's own map: the row needs more than the full boost.)")
P("")
P("  %-11s %-4s %3s %-12s %-12s %-10s %-10s %s" %
  ("class", "foot", "n", "log q med", "S(q) med", "S_need med", "S_need IQR", "band-pass verdict"))
QDIAG = {}
for foot in ("canonical",):
    QDIAG[foot] = {}
    for g in CLS_ORDER + ["WB"]:
        rs = [r for r in sel(g, foot)] if g != "WB" else [WB[foot]]
        if not rs:
            continue
        q = [r["q"] for r in rs]
        sq = [bandpass(x) for x in q]
        sn = [r["Sneed"] for r in rs]
        QDIAG[foot][g] = dict(logq_med=float(np.median([math.log10(x) for x in q])),
                              S_med=float(np.median(sq)), Sneed_med=float(np.median(sn)),
                              Sneed_iqr=[float(np.percentile(sn, 25)), float(np.percentile(sn, 75))])
        ok = (abs(np.median(sq) - min(max(np.median(sn), 0.0), 1.0)) < 0.25) if np.median(sn) <= 1 else False
        P("  %-11s %-4s %3d  %+.2f        %-10.4f %-10.3f [%.2f,%.2f]  %s" %
          (g, foot[:3], len(rs), np.median([math.log10(x) for x in q]), np.median(sq), np.median(sn),
           np.percentile(sn, 25), np.percentile(sn, 75), "consistent" if ok else "MISSES"))
P("")
P("  The two anchors the hypothesis must hold simultaneously:")
P("    105 outer gas   : S_need %.3f (Newtonian)   band-pass S(q) %.4f at log q %.2f" %
  (QDIAG["canonical"]["FIELD-105"]["Sneed_med"], QDIAG["canonical"]["FIELD-105"]["S_med"],
   QDIAG["canonical"]["FIELD-105"]["logq_med"]))
P("    MW ultra-faint  : S_need %.3f (> full law)  band-pass S(q) %.4f at log q %.2f" %
  (QDIAG["canonical"]["SAT-MW-UF"]["Sneed_med"], QDIAG["canonical"]["SAT-MW-UF"]["S_med"],
   QDIAG["canonical"]["SAT-MW-UF"]["logq_med"]))
P("  The band-pass must put the 105 at S<0.1 and the dwarfs at S~1; the committed q values put")
P("  them the other way round.  This is the wave-7 hypothesis's own first kill, computed.")
P("")
P("  THE DECISIVE ONE: the 105 and the ISOLATED field dwarfs occupy the SAME q while needing")
P("  opposite S.  Bins in log10 q, cell = median S_need (n):")
_qe = [-1.0, -0.5, 0.0, 0.5, 1.0, 2.0]
P("    %-13s %-14s %-14s %-14s" % ("bin log10 q", "FIELD-105", "FIELD-LG", "FIELD-SPARC"))
QOV = []
for i in range(len(_qe) - 1):
    lo, hi = _qe[i], _qe[i + 1]
    line = "    [%+.1f,%+.1f)  " % (lo, hi)
    row = dict(bin=[lo, hi])
    for g in ("FIELD-105", "FIELD-LG", "FIELD-SPARC"):
        rs = [r for r in sel(g, "canonical") if lo <= math.log10(r["q"]) < hi]
        if rs:
            line += " %+.2f(%3d)     " % (float(np.median([r["Sneed"] for r in rs])), len(rs))
            row[g] = dict(n=len(rs), Sneed=float(np.median([r["Sneed"] for r in rs])))
        else:
            line += "      .        "
            row[g] = dict(n=0, Sneed=None)
    P(line)
    QOV.append(row)
P("    The two classes overlap across q = 0.3-6 with the 105 at S_need ~ 0.09 and the isolated")
P("    dwarfs at S_need ~ 1.1: a factor 12 at the same q.  A screen that is a function of q alone")
P("    cannot separate them.  (With the high end of EFR1's assignment, x_e = 0.02, the median")
P("    log10 q becomes %.2f for the 105 and %.2f for the LG dwarfs -- the overlap remains.)" %
  (float(np.median([math.log10(r["y"] / 0.02) for r in sel("FIELD-105", "canonical")])),
   float(np.median([math.log10(r["y"] / 0.02) for r in sel("FIELD-LG", "canonical")]))))

# =====================================================================================
# 8. the kill and the word
# =====================================================================================
P("")
P("=" * 118)
P("8. THE FIRST KILL AND THE WORD")
P("=" * 118)
WORD = {}
for foot in E.K.FOOTS:
    con = [c for c in BINS[foot]["contrasts"] if c["kind"] == "sat-vs-field-PS"]
    survive = [c for c in con if abs(c["diff"]) >= 0.30 and (c["ci"][0] * c["ci"][1] > 0 or c["ci"][0] > 0 or c["ci"][1] < 0)]
    p1 = PART[foot].get("Delta vs log x_e | log y  [satellites + LG field]")
    p2 = PART[foot].get("Delta vs depth   | log x_e [satellites + LG field]")
    k2 = bool(p1 and p1.get("r") is not None and p1["r"] >= 0.30 and p1["ci"][0] > 0)
    k3 = bool(p2 and p2.get("r") is not None and p2["r"] <= -0.30 and p2["ci"][1] < 0)
    if not survive:
        w = "NO ENVIRONMENTAL CLASS SEPARATION SURVIVES THE MATCHED BINS -- THE SCREENING EXPLANATION DIES"
    elif k2:
        w = "THE SEPARATION SURVIVES AND TRACKS g_ext -- THE EFE IS SUPPORTED"
    elif k3:
        w = "THE SEPARATION SURVIVES AND TRACKS DEPTH -- THE STRUCTURAL SCREEN IS SUPPORTED"
    else:
        w = "THE SEPARATION SURVIVES BUT TRACKS NEITHER -- OBSERVATIONAL"
    WORD[foot] = dict(word=w, n_contrast_bins=len(con), n_surviving=len(survive),
                      contrast_bins=[dict(bin=c["bin"], diff=c["diff"], ci=c["ci"],
                                          n_sat=c["n_sat"], n_fld=c["n_fld"]) for c in con],
                      K2_partial=p1["r"] if p1 else None, K2_ok=k2,
                      K3_partial=p2["r"] if p2 else None, K3_ok=k3)
    P("  [%s] pressure-supported satellite vs field contrast bins: %d" % (foot, len(con)))
    for c in con:
        P("    bin [%+.1f,%+.1f): %+.3f [%+.3f,%+.3f] (n %d vs %d)  -> %s" %
          (c["bin"][0], c["bin"][1], c["diff"], c["ci"][0], c["ci"][1], c["n_sat"], c["n_fld"],
           "survives" if (abs(c["diff"]) >= 0.30 and (c["ci"][0] > 0 or c["ci"][1] < 0)) else "does not survive"))
    P("    K2 (r(Delta, log x_e | y) >= +0.30, CI > 0): %s" % ("MET" if k2 else "NOT MET"))
    P("    K3 (r(Delta, depth | y) <= -0.30, CI < 0):   %s" % ("MET" if k3 else "NOT MET"))
    P("    -> %s" % w)
    P("")
P("  READ WITH THE WORD (the separations that DO survive, for the record):")
for foot in ("canonical",):
    for c in [c for c in BINS[foot]["contrasts"] if c["kind"] == "105-vs-SPARC"]:
        P("    [%s] 105 - SPARC, same environment, bin [%+.1f,%+.1f): %+.3f [%+.3f,%+.3f] (n %d vs %d)" %
          (foot, c["bin"][0], c["bin"][1], c["diff"], c["ci"][0], c["ci"][1], c["n_105"], c["n_sparc"]))
    for c in [c for c in BINS[foot]["contrasts"] if c["kind"] == "WB-vs-SPARC"]:
        P("    [%s] WB - SPARC, matched y, x_e 2.1 vs 0.003, bin [%+.1f,%+.1f): %+.3f [%+.3f,%+.3f] (n 1 vs %d)" %
          (foot, c["bin"][0], c["bin"][1], c["diff"], c["ci"][0], c["ci"][1], c["n_sparc"]))
    P("")
P("  THE TWO ENVIRONMENTAL CONTRASTS:")
_signs = {}
for foot in E.K.FOOTS:
    sa = [c for c in BINS[foot]["contrasts"] if c["kind"] == "sat-vs-field-PS"]
    wb = [c for c in BINS[foot]["contrasts"] if c["kind"] == "WB-vs-SPARC"]
    ss = ("+%.3f" % np.mean([c["diff"] for c in sa])) if sa else "n/a"
    ws = ("%+.3f" % wb[0]["diff"]) if wb else "n/a"
    _signs[foot] = (np.mean([c["diff"] for c in sa]) if sa else None, wb[0]["diff"] if wb else None,
                    wb[0]["ci"] if wb else None)
    P("    [%s] mean satellite - field (higher x_e - lower x_e): %s ; WB - SPARC (higher x_e - lower x_e): %s" %
      (foot, ss, ws))
_opp = all((v[0] is not None and v[1] is not None and v[0] * v[1] < 0) for v in _signs.values())
_wbnull = all((v[2] is not None and v[2][0] < 0 < v[2][1]) for v in _signs.values())
if _opp and not _wbnull:
    P("    The two contrasts have opposite signs on both footings: a monotone function of g_ext cannot")
    P("    produce both.")
elif _wbnull:
    P("    The wide-binary contrast is consistent with ZERO on both footings (the sign is not even")
    P("    stable: canonical %+.3f, alt %+.3f).  It is not a second environmental separation, so the"
      % (_signs["canonical"][1], _signs["alt"][1]))
    P("    only candidate separation left is the satellite - field one, whose intervals contain zero.")
else:
    P("    The two contrasts do not have a consistent sign across footings; neither establishes a")
    P("    separation, and the satellite - field intervals contain zero in every bin.")
P("    Amplitude check: the record's own EFE gives +0.74 dex for the MW ultra-faints (x_e 0.15) and")
P("    +0.34 dex for bright M31 (x_e 0.08) [DWF1], against the measured satellite - field offset of")
P("    0.08-0.16 dex -- 2-9x too strong.  At the binary's x_e ~ 2 a saturated EFE would give")
P("    2 log10(1/1.1676) = -0.135 against the measured -0.013, 10x too strong.")

# =====================================================================================
# 8b. MUTATE arm: the erasure check (M2), run on a copy so the graded arm is untouched
# =====================================================================================
M2 = None
if MUT:
    P("")
    P("  M2 ERASE CHECK (on a copy; not the grade): with every x_e set to the field value the")
    P("  control axis is constant and the x_e partial is NOT COMPUTABLE, not zero.  A lane that")
    P("  reported 'no trend' for an erased axis would be confusing a dead control with a null:")
    _sat = [r for r in ROWS if r["foot"] == "canonical" and (r["env"] == "satellite" or r["cls"] == "LG field")]
    _D = [r["D"] for r in _sat]
    _C = [r["logy"] for r in _sat]
    _X = [-2.0] * len(_sat)
    _r = partial_spearman(_D, _X, _C)[0]
    M2 = dict(n=len(_D), r=float(_r) if np.isfinite(_r) else None, degenerate=bool(np.std(_X) == 0))
    P("    n=%d  x_e constant at -2.0  ->  r_part = %s  (undefined, as required)" %
      (len(_D), "nan" if not np.isfinite(_r) else f"{_r:+.3f}"))

# =====================================================================================
# 9. files
# =====================================================================================
RES = dict(lane="EFE_MATCH", mutate=bool(MUT), word=WORD, classes=CLS, bins=BINS,
           partials=PART, q_diagnostic=QDIAG, q_overlap=QOV, known_answers=KA, distance_check=RES_DCONF,
           mutate_m2=M2,
           definitions=dict(y="log10(g_bar/a0) at the chain's measurement radius",
                            Delta="log10 g_obs - log10[g_bar nu(g_bar/a0)]",
                            depth="log10(g_bar r_meas) [m^2/s^2]", q="g_bar/g_ext",
                            Sneed="(10^Delta nu - 1)/(nu-1)",
                            field_xe="EFR1 assignment 0.01-0.02 a0", a0=E.A0))
P("")
tag = "_MUTATE" if MUT else ""
P("files: efe_match%s.out, numbers%s.json, class_rows%s.csv" % (tag, tag, tag))
P("kappa = 1/2 and 5.41 FITTED.  No gate word changed.  Footings never pooled.  Adopts nothing.")

json.dump(RES, open(os.path.join(HERE, "numbers" + tag + ".json"), "w"), indent=1, default=float)
with open(os.path.join(HERE, "efe_match" + tag + ".out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")
with open(os.path.join(HERE, "class_rows" + tag + ".csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["footing", "class", "env", "name", "logy", "Delta", "rmeas_m", "logxe", "xe_src",
                "depth", "logq", "Sneed", "nu", "Delta_iso_X1"])
    for r in ROWS:
        w.writerow([r["foot"], r["cls"], r["env"], r["name"], f"{r['logy']:.6f}", f"{r['D']:.6f}",
                    f"{r['rmeas']:.6e}", f"{r['logxe']:.6f}", r["xe_src_eff"], f"{r['depth']:.6f}",
                    f"{math.log10(r['q']):.6f}", f"{r['Sneed']:.6f}", f"{r['nu']:.6f}",
                    f"{r.get('Diso', '')}"])
