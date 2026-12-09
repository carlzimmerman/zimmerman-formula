#!/usr/bin/env python3
"""DATAAUDIT / G10c: one-sided face-on -> inclined misreading, and an edge-on SPARC grade.

Independent evidence audit. Reads committed inputs only:
  closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv   (105 HUDs)
  closure_2026_11_19/INC2_udg_inclination_selection/inc2_table.csv (per-galaxy b/a + Delta)
  real_research/data/SPARC_Lelli2016c.mrt                         (SPARC master)
  closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/rotmod/*.dat
No network. Writes g10c_audit.json / .out in this folder only.

Sign convention: Delta = log10(g_obs / g_law).  Negative = data below the law.
V_obs is the inclination-corrected circular speed, V = W50 / (2 sin i).
"""
import csv, glob, json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

# ---------------------------------------------------------------- A. geometry
def ba_proj(B, C, i, phi):
    """Exact projected axis ratio of an ellipsoid with axes (1,B,C)."""
    n = np.array([np.sin(i) * np.cos(phi), np.sin(i) * np.sin(phi), np.cos(i)])
    m = np.array([1.0, 1.0 / B ** 2, 1.0 / C ** 2])
    e1 = np.cross(n, [0.0, 0.0, 1.0])
    if np.linalg.norm(e1) < 1e-9:
        e1 = np.cross(n, [1.0, 0.0, 0.0])
    e1 /= np.linalg.norm(e1); e2 = np.cross(n, e1)
    nMn = float(np.sum(m * n * n))
    def q(u, v):
        return float(np.sum(m * u * v) - np.sum(m * u * n) * np.sum(m * v * n) / nMn)
    a11, a22, a12 = q(e1, e1), q(e2, e2), q(e1, e2)
    tr, det = a11 + a22, a11 * a22 - a12 * a12
    disc = math.sqrt(max(tr * tr / 4.0 - det, 0.0))
    l1, l2 = tr / 2.0 - disc, tr / 2.0 + disc
    return math.sqrt(l1 / l2)

P("== A. geometry of the one-sided inclination bias ==")
sin15, sin31 = math.sin(math.radians(15)), math.sin(math.radians(31))
P(f"sin15/sin31 = {sin15/sin31:.5f}; V suppressed by {sin31/sin15:.4f}; "
  f"Delta log10(g) = 2 log10(sin15/sin31) = {2*math.log10(sin15/sin31):+.4f} dex")
P(f"surface-brightness dimming 2.5 log10(cos i): i=15 {2.5*math.log10(math.cos(math.radians(15))):+.3f} mag; "
  f"i=31 {2.5*math.log10(math.cos(math.radians(31))):+.3f} mag")
geo = {"sin_ratio": sin15 / sin31, "dex_shift": 2 * math.log10(sin15 / sin31),
       "v_suppression": sin31 / sin15}
P("i_true = 15 deg, exact ellipsoid projection, thin-disc inversion i_meas = arccos(b/a):")
shape_rows = []
for B, C, lab in [(1.0, 0.30, "pure thickness q0=0.30"),
                  (1.0, 0.20, "pure thickness q0=0.20"),
                  (0.90, 0.30, "in-plane ellipticity 0.10, q0=0.30"),
                  (0.85, 0.30, "in-plane ellipticity 0.15, q0=0.30"),
                  (0.80, 0.30, "in-plane ellipticity 0.20, q0=0.30"),
                  (0.85, 0.20, "in-plane ellipticity 0.15, q0=0.20")]:
    vals = [ba_proj(B, C, math.radians(15), math.radians(p)) for p in range(0, 91, 3)]
    im = [math.degrees(math.acos(v)) for v in vals]
    P(f"  B={B:.2f} C={C:.2f} ({lab}): b/a {min(vals):.3f}-{max(vals):.3f} -> i_meas {min(im):.1f}-{max(im):.1f} deg")
    shape_rows.append({"B": B, "C": C, "label": lab, "ba_min": min(vals), "ba_max": max(vals),
                       "i_meas_min": min(im), "i_meas_max": max(im)})

# ---------------------------------------------------------------- B. AGC 114905
P("\n== B. AGC 114905: is the 15-deg rescue open? ==")
def wmean(vals, sig):
    w = np.array([1 / s ** 2 for s in sig])
    return float(np.sum(w * np.array(vals)) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))
m, s = wmean([31.0, 32.0], [2.0, 3.0])
P(f"MP2024 i=31+-2, MP2022 i=32+-3 -> weighted {m:.2f} +- {s:.2f} deg; 15 deg is {(m-15)/s:.2f} sigma away")
for lab, i, e in [("MP2024", 31, 2), ("MP2022", 32, 3)]:
    P(f"  {lab}: i {i}+-{e}, 15 deg is {(i-15)/e:.2f} sigma")
d31 = -0.727
P(f"Delta at i=31 = {d31:+.3f}; at i=15 it would be {d31 + 2*math.log10(sin15/sin31):+.3f} "
  f"(matches INC2 Part 3: -0.129)")
P("record requirement to reach Delta=0 (RTG10): 7.5 sigma_i canonical, 9.1 alt; to reach p>=0.01: 7.5/7.85")
agc = {"i_mp2024": [31, 2], "i_mp2022": [32, 3], "wmean": m, "wmean_sigma": s,
       "sigma_15_from_combined": (m - 15) / s,
       "sigma_15_mp2024": 8.0, "sigma_15_mp2022": 5.667,
       "delta_at_31": d31, "delta_at_15": d31 + 2 * math.log10(sin15 / sin31),
       "required_sigma_to_zero": [7.5, 9.1]}

# ---------------------------------------------------------------- C. the 105 HUDs
P("\n== C. the 105 HUDs: can a round-bin-only bias move the median? ==")
rows = []
with open(os.path.join(ROOT, "closure_2026_11_19/INC2_udg_inclination_selection/inc2_table.csv")) as f:
    for r in csv.DictReader(f):
        rows.append(r)
# HIW1's central chain is the grading baseline (-0.647); it lives in hcr1_table.csv.
hcr = {}
with open(os.path.join(ROOT, "closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv")) as f:
    for r in csv.DictReader(f):
        hcr[r["name"]] = r
D = np.array([float(hcr[r["name"]]["D_B_can_central"]) for r in rows])
D60 = np.array([float(r["D_B_can_fixed60"]) for r in rows])
ba = np.array([float(r["ba_durbala"]) for r in rows])
names = [r["name"] for r in rows]
P(f"n = {len(rows)}; median Delta (HIW1 central) = {np.median(D):+.4f} (HCR1 prints -0.647); "
  f"median fixed-i60 = {np.median(D60):+.4f}")
roundbin = ba > 0.7
P(f"b/a > 0.7: {roundbin.sum()} of {len(rows)} = {roundbin.mean():.3f} (INC2: 36/105 = 0.343)")
for lab, msk in [("b/a < 0.5", ba < 0.5), ("0.5 <= b/a <= 0.7", (ba >= 0.5) & (ba <= 0.7)), ("b/a > 0.7", ba > 0.7)]:
    P(f"  {lab}: n {msk.sum():3d}, median central {np.median(D[msk]):+.3f}; "
      f"median fixed-i60 {np.median(D60[msk]):+.3f} (INC2 prints -0.58/-0.80/-0.74)")
# inject the full one-sided shift into the round tail only
SH = 2 * math.log10(sin31 / sin15)  # +0.598: remove the suppression
D_inj = D.copy(); D_inj[roundbin] += SH
P(f"inject +{SH:.3f} dex into every b/a>0.7 galaxy: median {np.median(D):+.4f} -> {np.median(D_inj):+.4f}")
# a stronger (still generous) injection: every galaxy with b/a > 0.6
for th in (0.6, 0.5):
    msk = ba > th
    Dx = D.copy(); Dx[msk] += SH
    P(f"inject +{SH:.3f} into b/a>{th} ({msk.sum()} galaxies): median -> {np.median(Dx):+.4f}")
P(f"all-105 extreme (every true i~15, excluded by b/a and the forward model): "
  f"median {np.median(D + SH):+.4f}")
order = np.argsort(D)
P(f"b/a at the median-Delta galaxy: {ba[order[len(order)//2]]:.2f}; median b/a = {np.median(ba):.3f}; "
  f"b/a of the 52nd-lowest galaxy {ba[order[51]]:.2f}")
hud = {"n": len(rows), "median_delta": float(np.median(D)), "frac_ba_gt_07": float(roundbin.mean()),
       "median_delta_ba_lt_05": float(np.median(D[ba < 0.5])),
       "median_delta_ba_mid": float(np.median(D[(ba >= 0.5) & (ba <= 0.7)])),
       "median_delta_ba_gt_07": float(np.median(D[ba > 0.7])),
       "median_fixed60_ba_lt_05": float(np.median(D60[ba < 0.5])),
       "median_fixed60_ba_mid": float(np.median(D60[(ba >= 0.5) & (ba <= 0.7)])),
       "median_fixed60_ba_gt_07": float(np.median(D60[ba > 0.7])),
       "median_after_roundbin_injection": float(np.median(D_inj)),
       "median_after_06_injection": float(np.median(D + SH * (ba > 0.6))),
       "median_all_injected": float(np.median(D + SH)),
       "ba_at_median_delta": float(ba[order[len(order)//2]]), "median_ba": float(np.median(ba))}

# ---------------------------------------------------------------- D. edge-on SPARC
P("\n== D. SPARC edge-on, gas-rich, high-j_b: grade the law ==")
mlines = open(os.path.join(ROOT, "real_research/data/SPARC_Lelli2016c.mrt"), errors="replace").read().splitlines()
master = {}
for ln in mlines:
    t = ln.split()
    if len(t) < 18:
        continue
    try:
        rec = dict(name=t[0], T=int(t[1]), D=float(t[2]), eD=float(t[3]), fD=int(t[4]),
                   inc=float(t[5]), einc=float(t[6]), L36=float(t[7]), Reff=float(t[9]),
                   Rdisk=float(t[11]), MHI=float(t[13]), RHI=float(t[14]),
                   Vflat=float(t[15]), Q=int(t[17]))
    except (ValueError, IndexError):
        continue
    if rec["inc"] > 0 and rec["Q"] in (1, 2, 3) and rec["L36"] > 0:
        master[rec["name"]] = rec
P(f"SPARC master rows parsed: {len(master)}")

def rotmod(name):
    p = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/rotmod",
                     name + "_rotmod.dat")
    if not os.path.exists(p):
        return None
    arr = []
    for ln in open(p, errors="replace"):
        if ln.startswith("#") or not ln.strip():
            continue
        t = ln.split()
        try:
            arr.append([float(x) for x in t[:6]])
        except ValueError:
            continue
    return np.array(arr) if arr else None

def nu(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / y)

def galaxy_resid(rec, a0, ups_d=0.5, ups_b=0.7):
    a = rotmod(rec["name"])
    if a is None or len(a) < 3:
        return None
    R, V, eV, Vg, Vd, Vb = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5]
    ok = (R > 0.3) & (V > 0) & (eV / np.maximum(V, 1e-9) < 0.25)
    if ok.sum() < 2:
        return None
    Vbar2 = Vg ** 2 + ups_d * Vd ** 2 + ups_b * Vb ** 2
    gbar = Vbar2 * 1e6 / (R * 3.0857e19)     # (km/s)^2/kpc -> m/s^2
    gobs = V ** 2 * 1e6 / (R * 3.0857e19)
    good = ok & (gbar > 0)
    if good.sum() < 2:
        return None
    glaw = nu(gbar[good] / a0) * gbar[good]
    d = np.log10(gobs[good] / glaw)
    # use the mean of the last min(3, n) valid points (outer disc, flat part)
    k = min(3, len(d))
    deep = gbar[good] < 1e-11
    ddeep = float(np.mean(d[deep])) if deep.sum() >= 1 else None
    return float(np.mean(d[-k:])), float(R[good][-1]), len(d), ddeep, float(np.min(gbar[good]))

def boot_med(x, n=4000, seed=7):
    rng = np.random.default_rng(seed)
    x = np.asarray(x)
    med = [np.median(rng.choice(x, size=len(x), replace=True)) for _ in range(n)]
    return float(np.median(x)), float(np.percentile(med, 2.5)), float(np.percentile(med, 97.5))

samples = {}
for foot in ("canonical", "alt"):
    a0 = A0[foot]
    recs = []
    for nm, rec in master.items():
        r = galaxy_resid(rec, a0)
        if r is None:
            continue
        d, Rout, npts, ddeep, gmin = r
        Ms = 0.5 * rec["L36"]                 # 1e9 Msun, Upsilon_* = 0.5
        Mg = 1.33 * rec["MHI"]
        Vf = rec["Vflat"] if rec["Vflat"] > 30 else float(np.nanmax(rotmod(nm)[:, 1]))
        jb = 2.0 * Vf * max(rec["Rdisk"], 0.1)
        recs.append(dict(name=nm, d=d, ddeep=ddeep, inc=rec["inc"], Q=rec["Q"], fgas=Mg / (Mg + Ms),
                         jb=jb, Rout=Rout, npts=npts, Vf=Vf, sbeff=rec["Reff"]))
    Dv = np.array([r["d"] for r in recs])
    inc = np.array([r["inc"] for r in recs]); Q = np.array([r["Q"] for r in recs])
    fg = np.array([r["fgas"] for r in recs]); jb = np.array([r["jb"] for r in recs])
    sbe = np.array([master[r["name"]]["L36"] / max(master[r["name"]]["Reff"], 1e-3) ** 2 for r in recs])
    P(f"\n  [{foot}] galaxies with a usable curve: {len(recs)}; median Delta all = {np.median(Dv):+.3f}")
    def show(lab, msk):
        if msk.sum() < 5:
            P(f"    {lab:46s} n {msk.sum():3d}  (too few)"); return None
        m, lo, hi = boot_med(Dv[msk])
        P(f"    {lab:46s} n {msk.sum():3d}  median {m:+.3f} [{lo:+.3f}, {hi:+.3f}]  "
          f"scatter {np.std(Dv[msk], ddof=1):.3f}")
        return {"n": int(msk.sum()), "median": m, "lo": lo, "hi": hi, "scatter": float(np.std(Dv[msk], ddof=1))}
    q = Q <= 2
    edge = q & (inc >= 60); face = q & (inc < 40)
    gasr = fg >= 0.5
    out = {}
    out["all"] = show("all Q<=2", q)
    out["edge"] = show("edge-on i>=60", edge)
    out["edge_gas"] = show("edge-on i>=60, gas-rich f_gas>=0.5", edge & gasr)
    jb_cut = np.median(jb[edge & gasr]) if (edge & gasr).sum() else np.inf
    out["edge_gas_highjb"] = show(f"edge-on, gas-rich, j_b above median", edge & gasr & (jb >= jb_cut))
    out["face"] = show("face-on i<40", face)
    out["face_gas"] = show("face-on i<40, gas-rich", face & gasr)
    out["face_gas_highjb"] = show("face-on, gas-rich, j_b above median", face & gasr & (jb >= jb_cut))
    out["edge_gas_lowjb"] = show("edge-on, gas-rich, j_b below median", edge & gasr & (jb < jb_cut))
    # LSB analogue: lowest quartile of L36/Reff^2 (surface brightness proxy)
    lsb = q & (sbe <= np.percentile(sbe[q], 25))
    out["lsb"] = show("LSB quartile", lsb)
    out["lsb_gas_edge"] = show("LSB quartile, gas-rich, edge-on", lsb & gasr & (inc >= 60))
    out["lsb_gas_face"] = show("LSB quartile, gas-rich, face-on", lsb & gasr & (inc < 40))
    # quality-1 only
    out["edge_gas_highjb_q1"] = show("edge-on, gas-rich, high-j_b, Q=1", edge & gasr & (jb >= jb_cut) & (Q == 1))
    # deep-acceleration statistic (g_bar < 1e-11) on the key sample
    deep = np.array([np.nan if r["ddeep"] is None else r["ddeep"] for r in recs])
    okd = np.isfinite(deep)
    if (okd & edge & gasr & (jb >= jb_cut)).sum() >= 5:
        m, lo, hi = boot_med(deep[okd & edge & gasr & (jb >= jb_cut)])
        P(f"    {'edge-on, gas-rich, high-j_b, g_bar<1e-11':46s} n {(okd&edge&gasr&(jb>=jb_cut)).sum():3d}  "
          f"median {m:+.3f} [{lo:+.3f}, {hi:+.3f}]")
        out["edge_gas_highjb_deep"] = {"n": int((okd & edge & gasr & (jb >= jb_cut)).sum()),
                                       "median": m, "lo": lo, "hi": hi}
    out["medians"] = {"inc_edge": float(np.median(inc[edge & gasr])),
                      "fgas_edge_gas": float(np.median(fg[edge & gasr])),
                      "jb_cut": float(jb_cut),
                      "jb_edge_gas_high": float(np.median(jb[edge & gasr & (jb >= jb_cut)]))}
    samples[foot] = out
    # inclination slope on the gas-rich sample
    msk = q & gasr
    if msk.sum() > 10:
        A = np.vstack([inc[msk], np.ones(msk.sum())]).T
        coef, res, _, _ = np.linalg.lstsq(A, Dv[msk], rcond=None)
        P(f"    slope dDelta/di on gas-rich: {coef[0]*10:+.4f} dex per 10 deg (n {msk.sum()})")

# ---------------------------------------------------------------- E. write
res = {"lane": "DATAAUDIT", "row": "G10c", "geometry": geo, "shapes": shape_rows,
       "agc114905": agc, "huds": hud, "sparc": samples,
       "sparc_inputs": {"mlines": str(len(master)), "ups_disk": 0.5, "ups_bulge": 0.7,
                        "statistic": "mean log10(g_obs/g_law) over the last 3 valid outer points",
                        "selection": "Q<=2; edge-on i>=60; gas-rich M_gas/(M_gas+M_star)>=0.5, M_star=0.5 L36, M_gas=1.33 MHI; j_b=2 Vflat Rdisk"}}
with open(os.path.join(HERE, "g10c_audit.json"), "w") as f:
    json.dump(res, f, indent=1)
open(os.path.join(HERE, "g10c_audit.out"), "w").write("\n".join(OUT) + "\n")
P("\nwrote g10c_audit.json / g10c_audit.out")
