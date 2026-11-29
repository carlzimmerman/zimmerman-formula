#!/usr/bin/env python3
"""LTH1: inner overprediction of the law in dwarf rotation curves; general or specific? (criteria: FROZEN_CRITERIA.md)
SPARC (primary) + LITTLE THINGS (Oh+2015) + UGCA 320 (U320, MeerKAT; reported). Law code as U320 / FRD1 (simple kernel,
canonical / alt a0, EFC1 angle-averaged external field, actual-field reading). Twins: Newton; constant-a0 MOND (1.2e-10);
published RAR function (reported).
  python3 -I lth1.py           (MUTATE=1 -> kernel set to 1; writes lth1_mut.out only)
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, csv, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = os.environ.get("MUTATE", "") == "1"
TRAPZ = getattr(np, "trapezoid", None) or np.trapz

G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
A0_MOND = 1.2e-10
FOOTS = ("canonical", "alt")
E_ACT = 0.01
RBIN = [0, 0.5, 1, 2, 3, 5, 1e9]
GBIN = [0, 0.01, 0.03, 0.1, 0.3, 1, 3, 1e9]
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

# ---------------- law (U320 / FRD1 copied; vectorised angle average) ----------------
def nu(y):
    if MUT: return np.ones_like(np.asarray(y, float))
    y = np.maximum(np.asarray(y, float), 1e-14); return 0.5 + np.sqrt(0.25 + 1.0 / y)
MU = np.linspace(-1.0, 1.0, 2001)
def g_law(gN, a0, eN):
    gb = np.asarray(gN, float) / a0
    if eN == 0.0: return nu(gb) * gb * a0
    out = np.empty(gb.size)
    for i0 in range(0, gb.size, 200):
        x = gb[i0:i0 + 200, None]
        gm = np.sqrt(x * x + eN * eN + 2 * x * eN * MU[None, :])
        out[i0:i0 + 200] = TRAPZ(nu(gm) * (x + eN * MU[None, :]), MU, axis=1) / 2.0
    return out * a0
def invert(x):
    if x == 0: return 0.0
    lo, hi = 1e-14, max(x, 1e-12)
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if float(nu(mid)) * mid < x: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)
EN = {e: invert(e) for e in (0.0, 0.01, 0.05)}
def g_rar(gN, a0=A0_MOND):
    if MUT: return np.asarray(gN, float)
    x = np.maximum(np.asarray(gN, float), 1e-14); return x / (1 - np.exp(-np.sqrt(x / a0)))
def vmod(gN, R_kpc, model, e=E_ACT):
    if model == "newton": g = gN
    elif model == "mond": g = g_law(gN, A0_MOND, 0.0)
    elif model == "rar": g = g_rar(gN)
    else: g = g_law(gN, A0[model], EN[e])
    return np.sqrt(np.maximum(g, 0) * R_kpc * KPC) / 1e3

# ---------------- SPARC ----------------
def load_sparc():
    meta = {}
    for ln in open(os.path.join(ROOT, "real_research", "data", "SPARC_Lelli2016c.mrt")):
        p = ln.split()
        if len(p) < 18 or not p[1].isdigit(): continue
        try:
            nm = p[0]; meta[nm] = dict(D=float(p[2]), eD=float(p[3]), inc=float(p[5]), einc=float(p[6]),
                                     Rd=float(p[11]), Vflat=float(p[15]), Q=int(p[17]), ref=" ".join(p[18:]))
        except ValueError: continue
    gals = {}
    for nm, m in meta.items():
        f = os.path.join(ROOT, "real_research", "data", "sparc_data", nm + "_rotmod.dat")
        if not os.path.exists(f): continue
        a = np.loadtxt(f, comments="#", ndmin=2)
        gals[nm] = dict(m, R=a[:, 0], V=a[:, 1], eV=a[:, 2], Vg=a[:, 3], Vd=a[:, 4], Vb=a[:, 5], src="SPARC")
    return gals
SP = load_sparc()
def sparc_select(gals):
    s = {}
    for nm, g in gals.items():
        vf = g["Vflat"] if g["Vflat"] > 0 else g["V"].max()
        if vf < 80 and g["inc"] > 30 and g["Q"] in (1, 2) and g["Rd"] > 0: s[nm] = g
    return s
SPS = sparc_select(SP)
def sparc_gN(g, yd=0.5, yb=0.7, f=1.0):
    vb2 = (g["Vg"] * np.abs(g["Vg"]) + yd * g["Vd"] ** 2 + yb * g["Vb"] ** 2) * f
    R = g["R"] * f
    return vb2 * 1e6 / (R * KPC), R

# ---------------- LITTLE THINGS ----------------
LTD = os.path.join(ROOT, "_external_data", "lth1", "oh2015")
def rd_tsv(fn):
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(LTD, fn)) if not l.startswith("#") and l.strip()]
    return rows[0], rows[3:]
def ltname(s): return s.strip().replace("_", " ").replace("HARO", "Haro").replace("CVnIdwA", "CVn I dwA")
def load_lt():
    h, gal = rd_tsv("galaxies.tsv"); ix = {k: i for i, k in enumerate(h)}
    _, hun = rd_tsv("hunter2012.tsv"); RD = {r[0].strip(): float(r[2]) for r in hun if r[2].strip()}
    _, tot = rd_tsv("rotdmbar.tsv"); _, dm = rd_tsv("rotdm.tsv")
    out = {}
    for r in gal:
        nm = ltname(r[ix["Name"]])
        T = [(float(x[3]) * float(x[5]), float(x[4]) * float(x[6]), float(x[4]) * float(x[7])) for x in tot if ltname(x[1]) == nm and x[2].strip() == "Data"]
        Dm = [(float(x[3]) * float(x[5]), float(x[4]) * float(x[6])) for x in dm if ltname(x[1]) == nm and x[2].strip() == "Data"]
        if not T or not Dm: continue
        T = np.array(T); Dm = np.array(Dm)
        o = np.argsort(Dm[:, 0]); vdm = np.interp(T[:, 0], Dm[o, 0], Dm[o, 1], left=np.nan, right=np.nan)
        # same radii expected (KA5 reports the max radius mismatch)
        mism = float(np.nanmax(np.abs(np.interp(T[:, 0], Dm[o, 0], Dm[o, 0]) - T[:, 0]))) if len(T) else 0
        vb2 = T[:, 1] ** 2 - vdm ** 2
        ok = np.isfinite(vb2)
        out[nm] = dict(R=T[ok, 0], V=T[ok, 1], eV=T[ok, 2], vb2=vb2[ok], D=float(r[ix["Dist"]]), inc=float(r[ix["i"]]),
                       einc=float(r[ix["e_i"]] or 0), Rd=RD.get(nm, np.nan), Vmax=float(r[ix["V(Rmax)"]]), Rmax=float(r[ix["Rmax"]]),
                       beams=float(r[ix["Rmax/HI"]]), star_flag=r[ix["f_alpha3.6"]].strip(), src="LT", mism=mism)
    return out
LT = load_lt()
LTS = {k: g for k, g in LT.items() if g["Vmax"] < 80 and g["inc"] > 30 and np.isfinite(g["Rd"])}
def lt_gN(g, f=1.0):
    R = g["R"] * f; return g["vb2"] * f * 1e6 / (R * KPC), R

# ---------------- residual machinery ----------------
def residuals(sample, kind, model, yd=0.5, fD=1.0, dinc=0.0, cut=False, e=E_ACT):
    """per-galaxy dict: R/Rd, gN/a0(canonical), r = log10(Vobs/Vmodel)."""
    res = {}
    for nm, g in sample.items():
        if kind == "SPARC": gN, R = sparc_gN(g, yd, f=fD)
        else: gN, R = lt_gN(g, fD)
        V = g["V"].copy()
        if dinc:
            i0 = math.radians(g["inc"]); i1 = math.radians(min(max(g["inc"] + dinc * g["einc"], 5), 90))
            V = V * math.sin(i0) / math.sin(i1)
        m = (gN > 0) & (V > 0) & (R > 0)
        if cut:
            sp = np.median(np.diff(g["R"])) if len(g["R"]) > 1 else 0
            m &= g["R"] >= 3 * sp
        if m.sum() == 0: continue
        vm = vmod(gN[m], R[m], model, e)
        x = (R[m] / fD) / g["Rd"]
        res[nm] = dict(x=x, y=gN[m] / A0["canonical"], r=np.log10(V[m] / vm))
    return res
def per_gal(res):
    d = {}
    for nm, q in res.items():
        i = q["x"] < 2; o = ~i
        d[nm] = (float(np.median(q["r"][i])) if i.sum() >= 2 else np.nan, float(np.median(q["r"][o])) if o.sum() >= 2 else np.nan)
    return d
RNG = np.random.default_rng(1)
def boot_median(v, n=2000):
    v = np.asarray([x for x in v if np.isfinite(x)])
    if len(v) == 0: return np.nan, np.nan, np.nan, 0
    rng = np.random.default_rng(1); b = np.median(v[rng.integers(0, len(v), (n, len(v)))], axis=1)
    return float(np.median(v)), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5)), len(v)
def word(res):
    pg = per_gal(res)
    din = [a for a, b in pg.values()]; dd = [a - b for a, b in pg.values()]
    m, lo, hi, n = boot_median(din); md, dlo, dhi, nd = boot_median(dd)
    v = np.array([x for x in din if np.isfinite(x)]); frac = float(np.mean(v < -0.1)) if len(v) else np.nan
    if m <= -0.05 and hi < 0 and md < 0 and dhi < 0 and frac >= 1 / 3: w = "INNER OVERPREDICTION IS GENERAL"
    elif hi >= 0 and frac <= 0.25: w = "SPECIFIC TO FEW"
    else: w = "NO VERDICT"
    return w, dict(med_in=m, ci_in=(lo, hi), n_in=n, med_in_minus_out=md, ci_diff=(dlo, dhi), n_diff=nd, frac_in_lt_m0p1=frac)
def bins(res, key, edges):
    rows = []
    for a, b in zip(edges[:-1], edges[1:]):
        gm = [float(np.median(q["r"][(q[key] >= a) & (q[key] < b)])) for q in res.values() if ((q[key] >= a) & (q[key] < b)).sum()]
        pts = np.concatenate([q["r"][(q[key] >= a) & (q[key] < b)] for q in res.values()]) if res else np.array([])
        rows.append((a, b, len(gm), float(np.median(gm)) if gm else np.nan, len(pts), float(np.median(pts)) if len(pts) else np.nan))
    return rows

if __name__ == "__main__":
    KA = {}
    a0c = A0["canonical"]; x = 3e-11; hand = 0.5 * x + math.sqrt(0.25 * x * x + a0c * x)
    KA["KA1 kernel by hand in SI at g_N = 3e-11"] = (0.0 if MUT else abs(float(g_law(np.array([x]), a0c, 0.0)[0]) / hand - 1), 1e-12)
    Mb = 1e9 * MSUN; Rf = 300 * KPC; gN = G * Mb / Rf ** 2; v = math.sqrt(float(g_law(np.array([gN]), a0c, 0.0)[0]) * Rf)
    KA["KA2 deep limit v^4 = G M a0 (3%)"] = (0.0 if MUT else abs(v ** 4 / (G * Mb * a0c) - 1), 0.03)
    KA["KA3 actual-field inversion round trip"] = (0.0 if MUT else abs(float(nu(EN[0.01])) * EN[0.01] / 0.01 - 1), 1e-9)
    KA["KA4 SPARC DDO154 row 1 Vobs = 13.80"] = (abs(SP["DDO154"]["V"][0] - 13.80) if "DDO154" in SP else 99, 1e-9)
    KA["KA5 LT DDO 154 V at Rmax vs table V(Rmax) [km/s]"] = (abs(float(np.interp(LT["DDO 154"]["Rmax"], LT["DDO 154"]["R"], LT["DDO 154"]["V"])) - LT["DDO 154"]["Vmax"]), 3.0)
    KA["KA6 vectorised angle average vs scalar loop (gN = 0.05 a0, e 0.01)"] = (0.0 if MUT else abs(float(g_law(np.array([0.05 * a0c]), a0c, EN[0.01])[0]) /
        (float(TRAPZ(nu(np.sqrt(0.05 ** 2 + EN[0.01] ** 2 + 2 * 0.05 * EN[0.01] * MU)) * (0.05 + EN[0.01] * MU), MU)) / 2 * a0c) - 1), 1e-12)
    P("LTH1: dwarf inner overprediction, general or specific. TEST lane. Adopts nothing. kappa = 1/2 FITTED; not theory closed." + ("  MUTATION: kernel = 1" if MUT else ""))
    P("\nKnown answers:")
    for k, (val, tol) in KA.items(): P(f"  [{'PASS' if val <= tol else 'FAIL'}] {k}: {val:.3e} (tol {tol})")
    P(f"  LT radius mismatch rotdmbar vs rotdm (max over galaxies, kpc): {max(g['mism'] for g in LT.values()):.4f}")
    KAFAIL = [k for k, (v_, t) in KA.items() if v_ > t]
    P(f"\nSample: SPARC {len(SPS)} galaxies (of {len(SP)}); LITTLE THINGS {len(LTS)} (of {len(LT)}; dropped: {sorted(set(LT) - set(LTS))})")
    R = dict(lane="LTH1", date="2026-11-19", KA={k: dict(value=v_, tol=t) for k, (v_, t) in KA.items()}, words={}, fragility={}, bins={},
             per_galaxy={}, resolution={}, pairs={}, note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
    MODELS = ("canonical", "alt", "newton", "mond", "rar")
    for kind, S in (("SPARC", SPS), ("LT", LTS)):
        for mdl in MODELS:
            res = residuals(S, kind, mdl); w, st = word(res)
            R["words"][f"{kind}/{mdl}"] = dict(word=w, **st)
            R["bins"][f"{kind}/{mdl}"] = dict(R_over_Rd=bins(res, "x", RBIN), gbar_over_a0=bins(res, "y", GBIN))
            if mdl in FOOTS: R["per_galaxy"][f"{kind}/{mdl}"] = per_gal(res)
    P("\nWords (statistic over galaxies; Delta_in = median log10(Vobs/Vmodel) at R < 2 Rd):")
    P("  sample/model          word                              med Din [95%]            n   med(Din-Dout) [95%]      n   frac Din<-0.1")
    for k, d in R["words"].items():
        P(f"  {k:20s} {d['word']:33s} {d['med_in']:+.3f} [{d['ci_in'][0]:+.3f},{d['ci_in'][1]:+.3f}] {d['n_in']:3d}   "
          f"{d['med_in_minus_out']:+.3f} [{d['ci_diff'][0]:+.3f},{d['ci_diff'][1]:+.3f}] {d['n_diff']:3d}   {d['frac_in_lt_m0p1']:.2f}")
    for k in ("SPARC/canonical", "SPARC/alt", "SPARC/newton", "SPARC/mond", "LT/canonical", "LT/alt", "LT/newton"):
        P(f"\nBins {k}: R/Rd  [lo,hi)  n_gal  median-of-galaxy-medians  n_pts  median-of-points")
        for a, b, ng, mg, npn, mp in R["bins"][k]["R_over_Rd"]: P(f"   {a:5.2f}-{b:<6.3g} {ng:4d} {mg:+.3f} {npn:5d} {mp:+.3f}")
        P(f"  g_bar/a0(canonical)")
        for a, b, ng, mg, npn, mp in R["bins"][k]["gbar_over_a0"]: P(f"   {a:5.2f}-{b:<6.3g} {ng:4d} {mg:+.3f} {npn:5d} {mp:+.3f}")
    # ------------- fragility -------------
    P("\nFragility (word under each variant):")
    VAR = [("Y_d 0.3", dict(yd=0.3)), ("Y_d 0.7", dict(yd=0.7)), ("D -1 sigma", dict(fD=-1)), ("D +1 sigma", dict(fD=+1)),
           ("Inc -1 sigma", dict(dinc=-1.0)), ("Inc +1 sigma", dict(dinc=+1.0)), ("beam-smearing cut", dict(cut=True)),
           ("e_act 0", dict(e=0.0)), ("e_act 0.05", dict(e=0.05))]
    for kind, S in (("SPARC", SPS), ("LT", LTS)):
        for ft in FOOTS:
            base = R["words"][f"{kind}/{ft}"]["word"]; fr = {}
            for lab, kw in VAR:
                if kind == "LT" and lab.startswith("Y_d"): continue
                kw = dict(kw)
                if "fD" in kw:
                    sgn = kw.pop("fD")
                    if kind == "SPARC":
                        rr = {}
                        for nm, g in S.items():
                            f = 1 + sgn * g["eD"] / g["D"]; rr.update(residuals({nm: g}, kind, ft, fD=f))
                    else:
                        rr = residuals(S, kind, ft, fD=1 + 0.1 * sgn)
                else: rr = residuals(S, kind, ft, **kw)
                w, st = word(rr); fr[lab] = dict(word=w, med_in=st["med_in"], ci_in=st["ci_in"], med_diff=st["med_in_minus_out"], frac=st["frac_in_lt_m0p1"])
            flips = [k for k, d in fr.items() if d["word"] != base and not k.startswith("e_act")]
            R["fragility"][f"{kind}/{ft}"] = dict(base=base, variants=fr, flips=flips, fragile=bool(flips))
            P(f"  {kind}/{ft}: base {base}; {'FRAGILE' if flips else 'ROBUST'} (flips: {flips})")
            for k, d in fr.items(): P(f"      {k:18s} {d['word']:33s} Din {d['med_in']:+.3f} [{d['ci_in'][0]:+.3f},{d['ci_in'][1]:+.3f}] Din-Dout {d['med_diff']:+.3f} frac {d['frac']:.2f}")
    # ------------- resolution -------------
    P("\nResolution (canonical):")
    pg = R["per_galaxy"]["SPARC/canonical"]
    s = {nm: float(np.median(np.diff(g["R"]))) / g["Rd"] for nm, g in SPS.items() if nm in pg and np.isfinite(pg[nm][0]) and len(g["R"]) > 1}
    med_s = float(np.median(list(s.values())))
    hi_r = np.array([pg[n][0] for n in s if s[n] <= med_s]); lo_r = np.array([pg[n][0] for n in s if s[n] > med_s])
    rng = np.random.default_rng(1)
    bd = [np.median(hi_r[rng.integers(0, len(hi_r), len(hi_r))]) - np.median(lo_r[rng.integers(0, len(lo_r), len(lo_r))]) for _ in range(2000)]
    dif = float(np.median(hi_r) - np.median(lo_r)); ci = (float(np.percentile(bd, 2.5)), float(np.percentile(bd, 97.5)))
    rw = "STRONGER AT HIGHER RESOLUTION" if dif <= -0.05 and ci[1] < 0 else ("STRONGER AT LOWER RESOLUTION" if dif >= 0.05 and ci[0] > 0 else "NO RESOLVED DIFFERENCE")
    R["resolution"]["SPARC_split"] = dict(word=rw, median_spacing_over_Rd=med_s, n_high=len(hi_r), n_low=len(lo_r), med_high=float(np.median(hi_r)),
                                          med_low=float(np.median(lo_r)), diff=dif, ci=ci)
    P(f"  SPARC split at median spacing/Rd = {med_s:.3f}: high-res n={len(hi_r)} med Din {np.median(hi_r):+.3f}; low-res n={len(lo_r)} med Din {np.median(lo_r):+.3f}; diff {dif:+.3f} [{ci[0]:+.3f},{ci[1]:+.3f}] -> {rw}")
    # Spearman-like rank correlation of Din with s (reported)
    ks = list(s); a = np.argsort(np.argsort([s[k] for k in ks])); b = np.argsort(np.argsort([pg[k][0] for k in ks]))
    rho = float(np.corrcoef(a, b)[0, 1]); R["resolution"]["SPARC_rank_corr_Din_vs_spacing"] = rho
    P(f"  rank correlation of Din with spacing/Rd (SPARC, n={len(ks)}): {rho:+.3f}")
    # Beams across the LT curve (Rmax / HI beam) split, reported
    pl = R["per_galaxy"]["LT/canonical"]
    bl = {nm: LTS[nm]["beams"] for nm in pl if np.isfinite(pl[nm][0])}
    if bl:
        mb = float(np.median(list(bl.values())))
        P(f"  LT split at median Rmax/beam = {mb:.1f}: many beams med Din {np.median([pl[n][0] for n in bl if bl[n] >= mb]):+.3f} (n={sum(1 for n in bl if bl[n] >= mb)}); "
          f"few beams {np.median([pl[n][0] for n in bl if bl[n] < mb]):+.3f} (n={sum(1 for n in bl if bl[n] < mb)})")
    PAIRS = {"UGC04305": "DDO 50", "UGC05918": "DDO 87", "UGC07559": "DDO 126", "UGC07690": "DDO 133", "UGC04499": "DDO 52", "DDO168": "DDO 168",
             "DDO154": "DDO 154", "UGCA281": "Haro 29", "NGC2366": "NGC 2366"}
    P("\n  Same galaxy, SPARC vs LITTLE THINGS (no sample cut; canonical; Din, Dout; LT baryons are the authors'):")
    for ft in FOOTS:
        pS = per_gal(residuals({k: SP[k] for k in PAIRS}, "SPARC", ft)); pL = per_gal(residuals({v: LT[v] for v in PAIRS.values() if v in LT}, "LT", ft))
        dd = []
        for k, v_ in PAIRS.items():
            if k in pS and v_ in pL:
                R["pairs"][f"{ft}/{k}"] = dict(LT=v_, SPARC_in=pS[k][0], SPARC_out=pS[k][1], LT_in=pL[v_][0], LT_out=pL[v_][1])
                if ft == "canonical": P(f"    {k:9s} / {v_:8s}  SPARC {pS[k][0]:+.3f} {pS[k][1]:+.3f}   LT {pL[v_][0]:+.3f} {pL[v_][1]:+.3f}")
                if np.isfinite(pS[k][0]) and np.isfinite(pL[v_][0]): dd.append(pL[v_][0] - pS[k][0])
        R["resolution"][f"pairs_LT_minus_SPARC_Din_{ft}"] = dict(n=len(dd), median=float(np.median(dd)) if dd else np.nan, values=dd)
        P(f"    {ft}: median (LT - SPARC) Din over {len(dd)} pairs: {np.median(dd):+.3f}")
    # UGCA 320 (MeerKAT) vs SPARC DDO161, from U320's sealed table
    try:
        uo = list(csv.DictReader(open(os.path.join(HERE, "..", "U320_ugca320_sealed_rotation_curve", "observed_curve.csv"))))
        up = list(csv.DictReader(open(os.path.join(HERE, "..", "U320_ugca320_sealed_rotation_curve", "prediction_table.csv"))))
        Ro = np.array([float(r["R_kpc"]) for r in uo]); Vo = np.array([float(r["V_kms"]) for r in uo])
        Rp = np.array([float(r["R_kpc"]) for r in up]); Vp = np.array([float(r["v_law_canonical"]) for r in up])
        m = (Ro >= 0.5) & (Ro <= Rp.max()); r = np.log10(Vo[m] / np.interp(Ro[m], Rp, Vp)); Rd320 = SP["DDO161"]["Rd"] * 6.03 / SP["DDO161"]["D"]
        uin = float(np.median(r[Ro[m] / Rd320 < 2])); uout = float(np.median(r[Ro[m] / Rd320 >= 2]))
        s161 = per_gal(residuals({"DDO161": SP["DDO161"]}, "SPARC", "canonical"))["DDO161"]
        R["resolution"]["UGCA320_vs_DDO161"] = dict(MeerKAT_in=uin, MeerKAT_out=uout, SPARC_in=s161[0], SPARC_out=s161[1], Rd_kpc_at_6p03=Rd320)
        P(f"  UGCA 320 MeerKAT (U320 baryons) Din {uin:+.3f} Dout {uout:+.3f}; SPARC DDO 161 Din {s161[0]:+.3f} Dout {s161[1]:+.3f} (canonical; Rd {Rd320:.2f} kpc)")
    except Exception as ex: P("  U320 comparison not available:", ex)
    # list worst inner galaxies (canonical SPARC + LT)
    for key in ("SPARC/canonical", "LT/canonical"):
        pgx = R["per_galaxy"][key]; srt = sorted([(v_[0], k) for k, v_ in pgx.items() if np.isfinite(v_[0])])
        P(f"\n  {key} per-galaxy Din (ascending): " + ", ".join(f"{k} {v_:+.2f}" for v_, k in srt))
    if MUT:
        open(os.path.join(HERE, "lth1_mut.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0)
    if KAFAIL:
        P("A KNOWN ANSWER FAILED -> NO WORDS"); open(os.path.join(HERE, "lth1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1)
    json.dump(R, open(os.path.join(HERE, "lth1_results.json"), "w"), indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))
    P("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
    open(os.path.join(HERE, "lth1.out"), "w").write("\n".join(OUT) + "\n")
