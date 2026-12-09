#!/usr/bin/env python3
"""
RHI_MEASURE / rhi_assemble.py -- the 105 HUDs' own HI radius, assembled from committed data.

Three routes, every input read-only from the on-disk record.  No network.  No new fit.

  A. HI mass + surface density.  The Wang+2016 HI size-mass relation at
     Sigma_HI = 1 Msun/pc^2, in the form committed in
     closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py line 183:
         R_HI = 0.5 * 10**(0.506 * logMHI - 3.293)  kpc
     (the 0.5 converts the relation's HI diameter to a radius).  It is
     calibrated here on the 12 FRIDA I UDGs whose R_HI is measured and whose
     Table 2 is transcribed row for row in hiw1.py lines 48-55.  The
     calibration is one multiplicative factor, not a fit to G10c.

  B. The rh-R_HI relation.  SPARC Table 1's RHI (radius at 1 Msun/pc^2) over
     Reff (3.6 micron effective radius), on the committed 153-row chain
     (G10C_KEY/keydata.py: Q<3, i>=30, outer three radii).  RHI/Reff is a
     measured ratio, no fit.

  C. The resolved subsample.  Mancera Pina+2019 (arXiv 1909.01363, source on
     disk at _external_data/hiw1/mp2019/) observed nine HUDs with the VLA
     (14B-243, 17A-210; PI Leisman) and the WSRT (R13B/001; PI Adams).  Eight
     of the nine are in the 105; the paper's six-galaxy kinematic sample has
     HI emission extending to ~8-18 kpc.  Names and programs: the tracked
     HIW1 file hiw1_resolved.py; the 8--18 kpc statement: the on-disk arXiv
     source.

Conventions (never pooled; kappa = 1/2 and 5.41 remain FITTED):
  * R_out = 3 R_HI is the brief's convention; k = R_out/rh = 3 R_HI/rh.
  * q = g_self/g_ext with g_self = G (M_star + 1.33 M_HI)/R_out^2 at R_out,
    g_ext = 0.015 a0 (bracket 0.010-0.020), exactly G10C_FIRST.
  * The record's own convention is R_out = 3 rh (k=3); it is carried as the
    baseline, not as a measurement.

Outputs: rhi_table.csv (105 rows), targets_105.csv, targets_frida_cal.csv,
assembly.json.

Run: python3 -B rhi_assemble.py
"""
import os, sys, math, csv, json, ast

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
DATA = os.path.join(REPO, "real_research", "data")
HIW1 = os.path.join(REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team")
sys.path.insert(0, os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE2", "G10C_KEY"))

import keydata as K                                      # noqa: E402  (committed loader, read only)

G, MSUN, KPC = K.G, K.MSUN, K.KPC
A0C, A0A = K.A0["canonical"], K.A0["alt"]
FEXT = 0.015
W16_SLOPE, W16_ZERO, W16_HALF = 0.506, -3.293, 0.5

# ---------------------------------------------------------------- inputs


def read_leisman_raw():
    """raw Leisman+2017 columns not carried by keydata: RA/Dec and the errors."""
    out = {}
    hdr = None
    fn = os.path.join(DATA, "alfalfa_huds_leisman2017.tsv")
    for ln in open(fn, encoding="utf-8", errors="replace"):
        if ln.startswith("#") or not ln.strip():
            continue
        p = [x.strip() for x in ln.rstrip("\n").split("\t")]
        if hdr is None:
            hdr = {h: i for i, h in enumerate(p)}
            continue
        if not p[0].isdigit():
            continue
        out["AGC " + p[hdr["AGC"]]] = dict(
            ra=float(p[hdr["RAJ2000"]]), dec=float(p[hdr["DEJ2000"]]),
            e_logMHI=float(p[hdr["e_logMHI"]]), e_rh=float(p[hdr["e_rh"]]),
            e_gMAG=float(p[hdr["e_gMAG"]]), cz=float(p[hdr["cz"]]),
            mug0=float(p[hdr["mug0"]]), Set=p[hdr["Set"]])
    return out


def read_frida_t2():
    """FRIDA I Table 2, transcribed in the committed hiw1.py as the literal T2.

    Parsed from the source (not re-typed here) so the numbers have one home.
    Tuple: (D_H, eD, M_HI[1e8 Msun], (lo,hi), i_HI, ei, R_HI, R50, Rb).
    """
    src = open(os.path.join(HIW1, "hiw1.py"), encoding="utf-8").read()
    i = src.index("T2 = {")
    j = src.index("\nSIG =", i)
    block = src[i + len("T2 = "):j].strip()
    return ast.literal_eval(block)


def read_sparc_rhi():
    """SPARC Table 1: name -> Reff (kpc), RHI (kpc at 1 Msun/pc^2), fixed columns."""
    out = {}
    fn = os.path.join(DATA, "SPARC_Lelli2016c.mrt")
    for ln in open(fn, encoding="utf-8", errors="replace"):
        p = ln.split()
        if len(p) < 19:
            continue
        try:
            out[p[0]] = dict(Reff=float(p[9]), RHI=float(p[14]), MHI=float(p[13]),
                             D=float(p[2]), inc=float(p[5]), Q=int(p[17]))
        except ValueError:
            continue
    return out


# ---------------------------------------------------------------- the 105 rows


def load_rows():
    raw = read_leisman_raw()
    hiw = {r["name"]: r for r in csv.DictReader(open(os.path.join(HIW1, "hiw1_table.csv")))}
    rows = []
    for r in K.load_huds():
        q = raw[r["name"]]
        t = hiw[r["name"]]
        dn, db = float(t["D_N_central"]), float(t["D_B_can_central"])
        nu = 10 ** (dn - db)
        y = 1.0 / ((nu - 0.5) ** 2 - 0.25)
        Mb = r["Mstar"] + r["Mgas"]
        fs, fg = r["Mstar"] / Mb, r["Mgas"] / Mb
        sM = math.hypot(0.30, 0.4 * q["e_gMAG"])          # MLR 0.30 + photometric
        sMb = math.hypot(fs * sM, fg * q["e_logMHI"])
        sR3 = 2 * q["e_rh"] / (r["rh"] * math.log(10.0))  # q ~ R^-2 at R_out = 3 rh
        # assembled q error: q ~ Mb / R_HI^2, R_HI ~ MHI^0.506, so
        # d ln q = fs d ln Mstar + (fg - 1.012) d ln MHI (+ g_ext)
        s_assem = math.hypot(fs * sM, (fg - 2 * W16_SLOPE) * q["e_logMHI"], 0.15)
        R_w16 = W16_HALF * 10 ** (W16_SLOPE * r["logMHI"] + W16_ZERO)
        rows.append(dict(
            name=r["name"], agc=r["name"].split()[1], ra=q["ra"], dec=q["dec"],
            cz=q["cz"], dist=r["dist"], rh=r["rh"], e_rh=q["e_rh"],
            logMHI=r["logMHI"], e_logMHI=q["e_logMHI"], mug0=q["mug0"], Set=q["Set"],
            Mstar=r["Mstar"], Mgas=r["Mgas"], Mb=Mb, fs=fs, fg=fg,
            D=db, D_N=dn, nu=nu, y=y, sq3=math.hypot(sMb, sR3, 0.15), sq=s_assem,
            RHI_w16=R_w16))
    return rows


def frida_calibration(t2):
    """R_HI(Wang+2016) vs the 12 FRIDA measured R_HI; one multiplicative ratio."""
    out = []
    for nm, v in sorted(t2.items()):
        M = v[2] * 1e8                     # Msun
        Rw = W16_HALF * 10 ** (W16_SLOPE * math.log10(M) + W16_ZERO)
        Rm = v[6]                          # measured R_HI, kpc
        out.append(dict(name=nm, MHI=M, RHI_w16=Rw, RHI_meas=Rm, ratio=Rw / Rm))
    rat = sorted(x["ratio"] for x in out)
    n = len(rat)
    def pct(p):
        if n == 1:
            return rat[0]
        h = (n - 1) * p / 100.0
        lo = int(math.floor(h)); hi = min(lo + 1, n - 1)
        return rat[lo] + (rat[hi] - rat[lo]) * (h - lo)
    med = pct(50)
    return dict(rows=out, n=n, median=med, p16=pct(16), p84=pct(84),
                p5=pct(5), p95=pct(95), min=rat[0], max=rat[-1],
                scatter_dex=float((sum((math.log10(x["ratio"]) - math.log10(med)) ** 2
                                       for x in out) / n) ** 0.5))


def sparc_ratio():
    sp = read_sparc_rhi()
    chain = [r["name"] for r in K.load_sparc()]
    good = [sp[n] for n in chain if n in sp and sp[n]["Reff"] > 0 and sp[n]["RHI"] > 0]
    rat = sorted(s["RHI"] / s["Reff"] for s in good)
    n = len(rat)
    def pct(p):
        h = (n - 1) * p / 100.0
        lo = int(math.floor(h)); hi = min(lo + 1, n - 1)
        return rat[lo] + (rat[hi] - rat[lo]) * (h - lo)
    return dict(n=n, median=pct(50), p16=pct(16), p84=pct(84), p5=pct(5), p95=pct(95),
                min=rat[0], max=rat[-1], rows=good)


def resolved_subsample():
    """MP2019's nine observed HUDs; the six-galaxy extent 8-18 kpc (arXiv source)."""
    tex = os.path.join(REPO, "_external_data", "hiw1", "mp2019", "sample62.tex")
    txt = open(tex, encoding="utf-8", errors="replace").read()
    # provenance check: the statement must be in the on-disk source
    if "8--18 kpc" not in txt:
        raise SystemExit("MP2019 source not found or changed: 8--18 kpc statement missing")
    if "14B-243" not in txt or "R13B/001" not in txt:
        raise SystemExit("MP2019 source: VLA/WSRT program IDs missing")
    six = ["AGC 114905", "AGC 122966", "AGC 219533", "AGC 248945", "AGC 334315", "AGC 749290"]
    excluded = ["AGC 238764", "AGC 749251", "AGC 748738"]
    return dict(six=six, excluded=excluded, observed=six + excluded,
                extent_kpc=[8.0, 18.0],
                programs=dict(VLA=["14B-243", "17A-210"], WSRT=["R13B/001"]),
                source="Mancera Pina+2019, arXiv:1909.01363 (source on disk, "
                       "_external_data/hiw1/mp2019/sample62.tex; downloaded by the committed "
                       "HIW1 lane; names also in tracked hiw1_resolved.py)")


# ---------------------------------------------------------------- assembly


def assemble():
    rows = load_rows()
    t2 = read_frida_t2()
    cal = frida_calibration(t2)
    ratio = cal["median"]
    sp = sparc_ratio()
    res = resolved_subsample()

    H = {r["name"]: r for r in rows}
    for r in rows:
        r["RHI"] = r["RHI_w16"] / ratio          # calibrated route A
        r["k_w16"] = 3 * r["RHI_w16"] / r["rh"]
        r["k"] = 3 * r["RHI"] / r["rh"]
        r["q"] = (r["y"] / FEXT) * (3.0 / r["k"]) ** 2
        r["q3"] = r["y"] / FEXT
        # naive top-hat at Sigma=1 (flat disc); an upper bound, kept for the audit
        r["RHI_top"] = math.sqrt(10 ** r["logMHI"] / math.pi) / 1e3
        r["k_top"] = 3 * r["RHI_top"] / r["rh"]
        r["q_top"] = (r["y"] / FEXT) * (3.0 / r["k_top"]) ** 2
        # route B: the SPARC median ratio applied to this row's rh
        r["k_sparc"] = 3 * sp["median"]
        r["q_sparc"] = (r["y"] / FEXT) * (3.0 / r["k_sparc"]) ** 2

    # resolved-subsample k per HUD in the 105
    lo, hi = res["extent_kpc"]
    rr = []
    for nm in res["observed"]:
        if nm not in H:
            rr.append(dict(name=nm, in105=False))
            continue
        r = H[nm]
        rr.append(dict(name=nm, in105=True, in_six=(nm in res["six"]), rh=r["rh"], logMHI=r["logMHI"],
                       RHI_w16=r["RHI_w16"], RHI_cal=r["RHI"],
                       k_at_8=3 * lo / r["rh"], k_at_18=3 * hi / r["rh"],
                       k_mid=0.5 * (3 * lo / r["rh"] + 3 * hi / r["rh"]),
                       k_cal=r["k"]))
    return dict(rows=rows, calibration=cal, ratio=ratio, sparc=sp, resolved=res,
                resolved_rows=rr, n=len(rows))


def pct(v, p):
    v = sorted(v)
    n = len(v)
    h = (n - 1) * p / 100.0
    lo = int(math.floor(h)); hi = min(lo + 1, n - 1)
    return v[lo] + (v[hi] - v[lo]) * (h - lo)


def summarize(A):
    rows = A["rows"]
    out = {}
    for lab, key in (("RHI_w16", "RHI_w16"), ("RHI_cal", "RHI"), ("RHI_top", "RHI_top"),
                     ("k_w16", "k_w16"), ("k_cal", "k"), ("k_top", "k_top"), ("k_sparc", "k_sparc"),
                     ("q_cal", "q"), ("q_w16", None), ("q_top", "q_top"), ("q3", "q3")):
        if key is None:
            # q at the raw W16 radius
            v = [(r["y"] / FEXT) * (3.0 / r["k_w16"]) ** 2 for r in rows]
        else:
            v = [r[key] for r in rows]
        out[lab] = dict(n=len(v), min=min(v), p5=pct(v, 5), p16=pct(v, 16),
                        med=pct(v, 50), p84=pct(v, 84), p95=pct(v, 95), max=max(v))
    ks = [r["k"] for r in rows]
    kw = [r["k_w16"] for r in rows]
    out["k_cal"]["frac_in_10_18"] = sum(1 for x in ks if 10 <= x <= 18) / len(ks)
    out["k_cal"]["frac_ge_8"] = sum(1 for x in ks if x >= 8) / len(ks)
    out["k_cal"]["frac_ge_6"] = sum(1 for x in ks if x >= 6) / len(ks)
    out["k_w16"]["frac_in_10_18"] = sum(1 for x in kw if 10 <= x <= 18) / len(kw)
    sq = [r["sq"] for r in rows]
    out["q_error"] = dict(n=len(sq), min=min(sq), p5=pct(sq, 5), med=pct(sq, 50),
                          p95=pct(sq, 95), max=max(sq))
    out["sample"] = dict(n=len(rows), logMHI_min=min(r["logMHI"] for r in rows),
                         logMHI_max=max(r["logMHI"] for r in rows),
                         rh_min=min(r["rh"] for r in rows), rh_max=max(r["rh"] for r in rows),
                         dist_min=min(r["dist"] for r in rows), dist_max=max(r["dist"] for r in rows))
    return out


def write_outputs(A):
    S = summarize(A)
    rows = A["rows"]
    resolved = {x["name"] for x in A["resolved_rows"] if x["in105"]}
    with open(os.path.join(HERE, "rhi_table.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["AGC", "name", "RA_deg", "Dec_deg", "cz_kms", "dist_Mpc", "rh_kpc", "e_rh_kpc",
                    "logMHI", "e_logMHI", "mug0", "Set", "Mstar_Msun", "Mgas_Msun",
                    "R_HI_w16_kpc", "R_HI_cal_kpc", "k_w16", "k_cal", "q_at_k_cal", "q_at_3rh",
                    "sigma_log10_q_cal", "resolved_HI"])
        for r in rows:
            w.writerow([r["name"], r["name"], "%.4f" % r["ra"], "%.4f" % r["dec"], "%.0f" % r["cz"],
                        "%.0f" % r["dist"], "%.1f" % r["rh"], "%.1f" % r["e_rh"],
                        "%.2f" % r["logMHI"], "%.2f" % r["e_logMHI"], "%.2f" % r["mug0"], r["Set"],
                        "%.3e" % r["Mstar"], "%.3e" % r["Mgas"],
                        "%.3f" % r["RHI_w16"], "%.3f" % r["RHI"], "%.3f" % r["k_w16"], "%.3f" % r["k"],
                        "%.5f" % r["q"], "%.5f" % r["q3"], "%.3f" % r["sq"],
                        "VLA/WSRT MP2019" if r["name"] in resolved else ""])
    # the 105 targets, compact
    with open(os.path.join(HERE, "targets_105.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["AGC", "RA_deg", "Dec_deg", "dist_Mpc", "logMHI", "rh_kpc", "R_HI_cal_kpc", "k_cal", "status"])
        for r in rows:
            w.writerow([r["name"], "%.4f" % r["ra"], "%.4f" % r["dec"], "%.0f" % r["dist"],
                        "%.2f" % r["logMHI"], "%.1f" % r["rh"], "%.2f" % r["RHI"], "%.2f" % r["k"],
                        "resolved_HI (VLA/WSRT MP2019)" if r["name"] in resolved else "needs R_HI"])
    # the 12 FRIDA calibration rows
    with open(os.path.join(HERE, "targets_frida_cal.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["AGC", "MHI_Msun", "R_HI_W16_kpc", "R_HI_measured_kpc", "ratio_W16_over_measured"])
        for x in A["calibration"]["rows"]:
            w.writerow([x["name"], "%.3e" % x["MHI"], "%.2f" % x["RHI_w16"],
                        "%.2f" % x["RHI_meas"], "%.3f" % x["ratio"]])
    OUT = dict(
        lane="RHI_MEASURE",
        convention=dict(Rout="3 R_HI (brief); record uses 3 rh (k=3)", k_def="k = 3 R_HI/rh",
                        FEXT=FEXT, a0_canonical=A0C, a0_alt=A0A),
        route_A_mass_size=dict(
            relation="R_HI = 0.5 * 10**(0.506 logMHI - 3.293) kpc (Wang+2016, "
                     "1 Msun/pc^2; committed in HIW1 hiw1.py line 183)",
            calibration=A["calibration"], ratio_used=A["ratio"],
            note="one multiplicative factor from 12 measured FRIDA R_HI; not a fit to G10c"),
        route_B_sparc=dict(n=A["sparc"]["n"], median=A["sparc"]["median"],
                           p16=A["sparc"]["p16"], p84=A["sparc"]["p84"],
                           p5=A["sparc"]["p5"], p95=A["sparc"]["p95"],
                           min=A["sparc"]["min"], max=A["sparc"]["max"],
                           k_median=3 * A["sparc"]["median"],
                           source="SPARC_Lelli2016c.mrt RHI (1 Msun/pc^2) / Reff (3.6um), "
                                  "committed 153-row chain"),
        route_C_resolved=dict(extent_kpc=A["resolved"]["extent_kpc"],
                              observed=A["resolved"]["observed"],
                              six=A["resolved"]["six"], excluded=A["resolved"]["excluded"],
                              rows=A["resolved_rows"],
                              median_k_mid_five=pct([x["k_mid"] for x in A["resolved_rows"]
                                                     if x["in105"] and x["in_six"]], 50),
                              median_k_cal_five=pct([x["k_cal"] for x in A["resolved_rows"]
                                                     if x["in105"] and x["in_six"]], 50),
                              programs=A["resolved"]["programs"],
                              source=A["resolved"]["source"]),
        distributions=S,
        targets=dict(n=len(A["rows"]), file="targets_105.csv",
                     resolved=[x["name"] for x in A["resolved_rows"] if x["in105"]]),
        disclaimer="R_HI is assembled, not directly measured for 97 of the 105; "
                   "no gate word changes.")
    json.dump(OUT, open(os.path.join(HERE, "assembly.json"), "w"), indent=1, default=float)
    return OUT, S


def P(s=""):
    print(s, flush=True)


def main():
    A = assemble()
    OUT, S = write_outputs(A)
    P("=" * 96)
    P("RHI_MEASURE / rhi_assemble -- the 105 HUDs' HI radius from committed data")
    P("=" * 96)
    P()
    P("SAMPLE  n=%d  logMHI %.2f-%.2f  rh %.1f-%.1f kpc  D %d-%d Mpc"
      % (S["sample"]["n"], S["sample"]["logMHI_min"], S["sample"]["logMHI_max"],
         S["sample"]["rh_min"], S["sample"]["rh_max"], S["sample"]["dist_min"], S["sample"]["dist_max"]))
    P()
    P("A. HI MASS + SURFACE DENSITY  (Wang+2016 at 1 Msun/pc2; committed HIW1 line 183)")
    c = A["calibration"]
    P("   R_HI = 0.5 * 10**(0.506 logMHI - 3.293) kpc")
    P("   calibration on the 12 FRIDA measured R_HI: W16/measured median %.3f "
      "[16-84 %.3f, %.3f], scatter %.3f dex" % (c["median"], c["p16"], c["p84"], c["scatter_dex"]))
    P("   corrected  R_HI = R_HI(W16)/%.3f" % A["ratio"])
    for lab in ("RHI_w16", "RHI_cal", "k_w16", "k_cal"):
        d = S[lab]
        P("   %-10s min %6.2f  p5 %6.2f  p16 %6.2f  median %6.2f  p84 %6.2f  p95 %6.2f  max %6.2f"
          % (lab, d["min"], d["p5"], d["p16"], d["med"], d["p84"], d["p95"], d["max"]))
    P("   k_cal in [10,18]: %.1f%% ; k_cal >= 8: %.1f%% ; k_cal >= 6: %.1f%%"
      % (100 * S["k_cal"]["frac_in_10_18"], 100 * S["k_cal"]["frac_ge_8"], 100 * S["k_cal"]["frac_ge_6"]))
    P()
    P("B. rh-R_HI RELATION  (SPARC RHI/Reff, committed 153-row chain)")
    sp = A["sparc"]
    P("   n %d valid; RHI/Reff median %.3f [16-84 %.3f, %.3f; 5-95 %.2f, %.2f; range %.2f-%.2f]"
      % (sp["n"], sp["median"], sp["p16"], sp["p84"], sp["p5"], sp["p95"], sp["min"], sp["max"]))
    P("   k = 3 * RHI/Reff: median %.2f [16-84 %.2f, %.2f]"
      % (3 * sp["median"], 3 * sp["p16"], 3 * sp["p84"]))
    P()
    P("C. RESOLVED SUBSAMPLE  (MP2019, VLA 14B-243/17A-210 + WSRT R13B/001)")
    P("   nine HUDs observed; eight in the 105: %s" % ", ".join(A["resolved"]["observed"][1:]))
    P("   six-galaxy kinematic sample: HI emission extends to 8-18 kpc")
    for x in A["resolved_rows"]:
        if not x["in105"]:
            P("   %-12s not in the 105 (FRIDA)" % x["name"])
            continue
        P("   %-12s rh %4.1f  R_HI(W16) %5.1f  R_HI(cal) %5.1f  k(8-18 kpc) %5.2f-%5.2f  k_mid %5.2f  k_cal %5.2f"
          % (x["name"], x["rh"], x["RHI_w16"], x["RHI_cal"], x["k_at_8"], x["k_at_18"],
             x["k_mid"], x["k_cal"]))
    mids = sorted(x["k_mid"] for x in A["resolved_rows"] if x["in105"] and x["in_six"])
    kc = sorted(x["k_cal"] for x in A["resolved_rows"] if x["in105"] and x["in_six"])
    P("   five of the six kinematic HUDs are in the 105 (AGC 114905 is FRIDA);")
    P("   median k_mid %.2f ; median k_cal %.2f (the five)" % (pct(mids, 50), pct(kc, 50)))
    P()
    P("UPPER BOUND (rejected): flat disc at Sigma=1, R=sqrt(MHI/pi), overestimates W16 by x%.2f"
      % (S["RHI_top"]["med"] / S["RHI_w16"]["med"]))
    P("   k_top median %.2f ; its R_HI median %.2f kpc is above MP2019's 8-18 kpc"
      % (S["k_top"]["med"], S["RHI_top"]["med"]))
    P()
    P("wrote rhi_table.csv, targets_105.csv, targets_frida_cal.csv, assembly.json")


if __name__ == "__main__":
    main()
