"""DR4HIS1 Milky Way rows: the 37 rows of DR4TL1's Milky Way inventory (M1-M9, MW1-MW28), each with its class and the
sentence of its seal (or governing decision) that decides the class, file and line. Imported by mw_score.py, which
passes the scored numbers in. Check H1 is run here: every row appears once, and every quoted sentence is found on the
cited line of the cited file. kappa = 1/2 FITTED; footings never pooled; self-built only.
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))

CFG553C = "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/FROZEN_CRITERIA.md"
D1202G = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02g_DR4_TEST_EVERY_PREDICTION.md"
D1124B = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md"
D1125 = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-25_DR4_SELF_BUILT_CURVE.md"
D1128 = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md"
D1128B = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28b_DR4_LIKE_FOR_LIKE.md"
MATRIX = "deepseek_push/FALSIFIER_MATRIX.md"
A12 = "deepseek_push/DR4_AMENDMENT_12.md"
S3C = "rebuild_2026_10_22/S3_v3_mw_seals/FROZEN_CRITERIA.md"
GD1R = "rebuild_2026_10_22/GD1_route_e_mw_dr4/README.md"
G026 = "glm53_push/G026_prediction_ledger.out"
RES = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/RESULT_MILKY_WAY_2026-12-02.md"
SB1C = "closure_2026_11_25/SB1_self_built_dr4_curve/FROZEN_CRITERIA.md"
SB1A2 = "closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md"
SPM1R = "closure_2026_12_01/SPM1_sb1_dr4_pm_fetch/RESULT.md"
SMF1R = "closure_2026_12_01/SMF1_sb1_mwb1_measurement_file/RESULT.md"
LFL1C = "closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md"
R32 = "campaign_fresh_gravity/OWNER_DECISION_2026-11-12b_ROW32_KILL.md"
DWARF = "real_research/DWARF_SIGMA_Y_DR4_FORECAST_2026-06.md"
REVIEW = "reviews/GAIA_DR4_DISCRIMINATORS_2026-10-26.md"

# ------------------------------------------------------------------ what a class C row would need (not started)
NEED_VERTICAL = ("a Gaia DR4 vertical-force / vertical Jeans (or Poisson) analysis: a tracer population with positions, "
                 "DR4 proper motions and radial velocities (gaia_source with its RVS velocities, plus a spectroscopic "
                 "survey for abundance-selected tracers), its density profile and selection function, the tilt and "
                 "rotation-curve terms, and a baryon model to subtract. ESA's DR4 holds the astrometric and RVS raw "
                 "material (gaia_source, and astrophysical_parameters for tracer selection); the selection function "
                 "and the Jeans/DF method are choices the seal does not fix, so choosing them now would be post hoc. "
                 "Size: of order 10^6 to 10^7 stars within 2-3 kpc of the Sun (a few GB of query results) and weeks "
                 "of work, the selection function being most of it. Not started.")
NEED_OORT = ("the Oort constants A and B at R0 from DR4 proper motions of nearby stars (gaia_source holds them: a "
             "sample within about 1-2 kpc, of order 10^6 stars, under 1 GB), with a fit of the l-dependence of mu_l "
             "and corrections for asymmetric drift and non-axisymmetry that the row does not fix (post hoc if chosen "
             "now); days to a week. The row's kill line itself, |d ln V_bar / d ln R + 0.41| > 0.15 at R0, is a "
             "statement about baryon decompositions (a Bovy-Rix-class baryon model), not a DR4 measurement. Not started.")
NEED_P5 = ("a halo-tracer circular-speed analysis at 30-60 kpc (K giants, BHB or RR Lyrae with DR4 proper motions and "
           "spectroscopic radial velocities; a Jeans or distribution-function model with a velocity-anisotropy "
           "choice). The self-built curve has 2 bins and 10 stars beyond 27.5 kpc (5 stars at 30.9 kpc, 5 stars in "
           "the [34.5, 82) bin at 62.0 kpc reading 519.6 km/s), SMF1 drops both, and decision 11-25 gives P5 no "
           "self-built analysis. ESA's DR4 holds the proper motions (gaia_source); the radial velocities of such "
           "faint distant stars mostly come from ground surveys. Method choices (tracer, anisotropy, density slope) "
           "are not fixed by the seal: post hoc now. Size: of order 10^4 stars, a small download (well under 1 GB), "
           "weeks to months of work, or wait for a published DR4 analysis. Not started.")
NEED_P6 = ("an azimuthally resolved outer curve: V_c in azimuth sectors at R = 15-60 kpc. SB1's files carry no "
           "azimuth: sb1_dr4.json and sb1_dr4.out give per-bin counts only (2,034 stars in 21 bins over 15-27.5 kpc; "
           "66 stars over 22-27.5 kpc; 10 stars beyond 27.5 kpc, so none of S3's 30, 40, 50, 60 kpc radii has a "
           "usable sample). Sector counts would need the star-level positions (the Ou+24 catalogue file with "
           "l, b and spectrophotometric distances, outside the repository, plus sb1_pm_dr4.csv); not opened. "
           "Geometry: in S3's convention (phi from the Sun-to-centre direction toward l = 90 deg, anticentre at "
           "phi = 180 deg) the predicted V_max (phi 65-110 deg) and V_min (phi 270 deg) at R = 20 kpc lie about "
           "21.6 kpc from the Sun, while an APOGEE-based sample sits mainly on the anticentre side, so the sample "
           "very likely cannot span the asymmetry's azimuths. Even with coverage, A = 3 % at 20 kpc is about 6 km/s "
           "between sectors, against per-bin errors of 8-9 km/s at 20 kpc under the registered error model (3 % "
           "common term) and 15 % beyond 22 kpc. A per-sector curve method is not frozen in S3 (post hoc now). "
           "Size: a counts-only pass on the star-level file is minutes (owner/lead go needed first); a real "
           "measurement needs a deeper, wider-azimuth halo-tracer sample (months, or a published analysis). Not started.")
NEED_ESC = ("a local escape-speed analysis: the high-velocity tail of halo stars with full 6D phase space (DR4 "
            "gaia_source astrometry with RVS velocities), a tail model (power-law index prior) and an outer-radius "
            "convention. Decision 11-28 D1 says no like-for-like quantity was computed before the data, so any "
            "comparison is information labelled post hoc. Size: of order 10^4-10^5 stars, under 1 GB, weeks. Not started.")
NEED_DWARF = ("DR4 proper motions of the 24 Pace+22 dwarfs' members, orbit integration in a chosen potential, the "
              "theta-kernel memory-weighted y_eff (the seal's 'locked recipe'), and spectroscopic dispersions. ESA's "
              "DR4 holds the member proper motions; the potential and orbit choices are not fixed by the forecast "
              "(post hoc now). Its own text expects a low-power null in December 2026. Size: small download (tens of "
              "MB), weeks of work. Not started.")


def _q(f, line, quote):
    return dict(file=f, line=line, quote=quote)


def _a_summary(res, key, pairs):
    """Compact class A record from mw_score's results for one seal: per curve, footing, pair, row."""
    out = {}
    for ctag, r in res.items():
        if ctag == "counts":
            continue
        out[ctag] = {}
        for foot, fr in r[key].items():
            out[ctag][foot] = {}
            for pair in pairs:
                rows = fr["pairs"][pair]
                v = rows["P2_vector"]
                d = {"P2_vector": dict(measured=f"chi2 over N {v['N']}", chi2_F=v["chi2_F"], p_F=v["p_F"], s_F=v["s_F"],
                                       chi2_R=v["chi2_R"], p_R=v["p_R"], s_R=v["s_R"],
                                       rule="consistent p >= 0.0455; excluded p < 0.0027", label=v["final"],
                                       label_per_R0=v["label_per_R0"])}
                for q in ("P2_slope_15_22", "P2_slope_15_27.5"):
                    x = rows[q]
                    d[q] = dict(measured=x["value"], sigma=x["sigma"], predicted_F=x["band_F"], predicted_R=x["band_R"],
                                distance_F=x["d_F"], distance_R=x["d_R"], label=x["final"], label_per_R0=x["label_per_R0"])
                out[ctag][foot][pair] = d
    return out


def _b_pick(res, prefix):
    out = {}
    for ctag, r in res.items():
        if ctag == "counts":
            continue
        out[ctag] = {k: {kk: v[kk] for kk in ("measured", "sigma", "predicted", "distance")}
                     for k, v in r["classB"].items() if k.startswith(prefix)}
    return out


def build(res, P):
    HA = "HISTORY: scored for the version that sealed it; no weight for the adopted theory"
    rows = []

    def add(id_, what, theory, cls, decide, **kw):
        rows.append(dict(id=id_, what=what, theory=theory, cls=cls, decide=decide, **kw))

    # ---------------- map rows M1-M9
    add("M1", "matrix row 2, the double-map: two-scale vertical dark structure at R0 (D1 slope break; D2 inner column "
        "27.8 vs NFW 6.6 Msun/pc^2; D3 negative outer bin 180-562 pc)", "September phantom slab (deepseek), retired",
        "C", [_q(MATRIX, 15, "Gaia DR4 vertical Jeans/Poisson map (Bovy–Rix class)"),
              _q(A12, 92, "Bovy–Rix-2013-class vertical Jeans/Poisson inversion")],
        measured=None, predicted="D2 col_dark(|z|<300 pc) 25.7-29.8 (canonical) / 33.3-37.4 (alt) Msun/pc^2; D3 outer/inner ratio -0.40..-0.03",
        distance=None, label=None, needs=NEED_VERTICAL)
    add("M2", "matrix row 3, the funnel: z_c(R) = a0/(16 pi G rho_b(R)); 34.7 / 140.6 / 1357 pc at R = 4 / 8.2 / 15 kpc",
        "September phantom slab (deepseek G112), retired", "C",
        [_q(MATRIX, 16, "Gaia DR4 vertical profiles at R = 4, 8.2, 15 kpc."),
         _q(A12, 93, "vertical dark-density profile at **R = 4, 8.2, 15 kpc**")],
        measured=None, predicted="z_c 34.7 / 140.6 / 1357 pc (canonical; alt z_c(8.2) 169.4 pc)", distance=None, label=None,
        needs=NEED_VERTICAL + " The funnel also needs the profile mapped at R = 4 and 15 kpc.")
    add("M3", "matrix row 26 (ZD07): total dark column < a0/(4 pi G) = 68.5 Msun/pc^2", "deepseek ZD07, retired", "C",
        [_q(MATRIX, 41, "DR4 vertical Jeans total column")], measured=None, predicted="dark column < 68.5 Msun/pc^2",
        distance=None, label=None, needs=NEED_VERTICAL)
    add("M4", "matrix row 29 (ZD10): Oort A, B; kill |d ln V_bar/d ln R + 0.41| > 0.15 at R0", "deepseek ZD10, retired", "C",
        [_q(MATRIX, 45, "Gaia DR4 A/B")], measured=None, predicted="d ln V_bar / d ln R = -0.41 +- 0.15 at R0 (a baryon-model quantity)",
        distance=None, label=None, needs=NEED_OORT)
    add("M5", "matrix row 31 (ZD13): rho_dark(R0) = 0.008 +- 0.002 Msun/pc^3; column < 68.5 Msun/pc^2", "deepseek ZD13, retired", "C",
        [_q(MATRIX, 48, "Gaia DR4 vertical Jeans (Dec 2 2026)")], measured=None,
        predicted="rho_dark(R0) 0.006-0.010 Msun/pc^3; total column < 68.5 Msun/pc^2", distance=None, label=None, needs=NEED_VERTICAL)
    add("M6", "CFG553's own per-form readings (the retired round cold-energy rule): P2 for RM-phi vs NFW, RM-phi vs PD, "
        "RM-v vs PD, both footings (RM-v vs the NFW is form B's, MW1-MW5); plus its P1/P3/P4/P5 readings",
        "round cold-energy rule (cold sector retired 2026-11-01); RM-phi and PD as forms", "A",
        [_q(CFG553C, 82, "**Scalar predictions** (P2 slopes, P3 quantities, P5 30–60 kpc mean, and K_z(R0, 1.1))"),
         _q(CFG553C, 90, "**Vector predictions** (P1 36-cell grid, or whatever subset of cells DR4 measures; P2 V_c(R); P4 σ_z(R))"),
         _q(D1202G, 29, "They may now be scored on the record's own DR4 products as well."),
         _q(D1124B, 78, "CFG553's RM-phi and the retired forms' Milky Way seals")],
        scored=_a_summary(res, "CFG553", ["RMphi vs NFW", "RMphi vs PD", "RMv vs PD"]),
        identity_check="RM-v vs NFW recomputed only to check the copy: chi2 7.72 / 7.01 vs 6.06, slope 15-27.5 -0.3089 +- 0.0722, "
                       "d 2.10 / 2.27 and 1.76, NOT DIAGNOSTIC: equal to the release-day MWB1 output (MW1, MW4, MW5); not rescored",
        sub_rows={"P2 vector, slopes 15-22 and 15-27.5 (RM-phi vs NFW, RM-phi vs PD, RM-v vs PD)": "A (scored here)",
                  "P2 V(20 kpc) and V_c(R0) for RM-phi and PD": "B: CFG553 line 82 lists P2 slopes, not V20 or V_c(R0), "
                  "among its scalar rows; the bands exist in the JSON but no rule of their own",
                  "P1 / P3 / P4 for RM-v, RM-phi, PD": "C: " + "vertical; see M1",
                  "P5 30-60 kpc": "C: see MW6-MW10"},
        classB=_b_pick(res, "CFG553"), parameters="RM-phi, RM-v and PD: none fitted to any rotation curve (the baryon scale s "
        "is minimised inside the census band, as for every model); the NFW: two (M200, c) fitted to Ou+24's Gaia DR3 curve "
        "of the same APOGEE stars and refitted at each baryon value", heading=HA)
    add("M7", "S3 v3 seal: CFG553's P1-P5 computed for v3 (AQUAL, mu = x/(1+x), EFE), plus P6 the EFE azimuthal asymmetry "
        "A(R) = 1.8 / 3.0 / 4.1 / 5.2 / 7.1 / 8.2 / 8.2 % at 15 / 20 / 25 / 30 / 40 / 50 / 60 kpc (canonical)",
        "v3 (superseded by v3s, then form B)", "A",
        [_q(S3C, 139, "**Decision rules after DR4: CFG553 §4–§5 adopted verbatim**"),
         _q(S3C, 141, "P6 is scored as a scalar per radius (F = the v3 band, rival = 0)."),
         _q(D1202G, 29, "They may now be scored on the record's own DR4 products as well.")],
        scored=_a_summary(res, "S3", ["v3 vs NFW", "v3_mean vs NFW", "v3_gamma0 vs NFW", "v3_isolated vs NFW"]),
        sub_rows={"P2 vector, slopes 15-22 and 15-27.5 (v3 EFE primary = anticentre wedge; variants azimuthal mean, "
                  "gamma 0, isolated)": "A (scored here)",
                  "P2 V(20 kpc)": "B (not in CFG553's scalar list, line 82)",
                  "P1 / P3 / P4": "C: vertical; see M1", "P5": "C: see MW6-MW10", "P6 azimuthal asymmetry": "C: " + NEED_P6},
        classB=_b_pick(res, "S3"), parameters="v3: none fitted to any rotation curve (s minimised inside the census band); "
        "the NFW (S3's own refit of CFG553's): two (M200, c) fitted to Ou+24's DR3 curve, refitted at each baryon value",
        note="S3's README reads v3's outer slope SHAPE EXCLUDED on DR3 by a different rule (CFG532/532b's Z test on Ou+24 "
             "with Jiao+23). CFG553's band-distance rule on the self-built DR4 curve, whose slope error is 0.072, is a "
             "different test; the two do not contradict each other.", heading=HA)
    add("M8", "GD1 route E (OS1 amendment A1): V_c(R0) 192.8-217.4 km/s over both V_last brackets and footings; "
        "V(20 kpc), slope 15-27.5; K_z(R0, 1.1)/2 pi G 62.1-75.2", "route E (retired 2026-11-01)", "B",
        [_q(GD1R, 67, "**Status: a lane with no frozen criteria.**")],
        classB=_b_pick(res, "GD1"), sub_rows={"V_c(R0), V(20 kpc), slope 15-27.5": "B", "K_z(R0, 1.1)": "C: vertical; see M1"},
        note="GD1's first (X38, q = 0) headline 189.5 / 193.1 km/s was superseded by its own amendment A1 (OS1); the OS1 "
             "numbers (background A, the A1 table's choice) are compared here. GD1 states no verdict class.")
    add("M9", "glm53 G026 E1-E4: nu_layer = 2 at the midplane; z_c = 140.6 pc (alt 169.4); box-nu 4.33 / 3.35 / 2.00 / 1.37 "
        "at 30 / 50 / 140.6 / 300 pc", "September equilibrium identification, retired; stale-unresolved in the map", "C",
        [_q(G026, 59, "A DR4 measurement of"), _q(G026, 60, "E1-E4 (the local column, break, exponent, and box-nu curve) tests the")],
        measured=None, predicted="z_c(8.2) 140.6 pc (canonical) / 169.4 pc (alt)", distance=None, label=None,
        needs=NEED_VERTICAL + " G026 states no frozen kill line, so even with a vertical map it would be class B at best.")

    # ---------------- form B rows MW1-MW14 (adopted theory)
    rel = {"MW1": ("P2 V_c(R) vector, RM-v vs the NFW fitted to DR3", "chi2 form B 7.72 / 7.01 vs NFW 6.06, N 39"),
           "MW2": ("P2 V_c(R0)", "229.15 +- 9.80 vs form B 217.6-234.7 / 222.9-240.0"),
           "MW3": ("P2 V(20 kpc)", "202.50 +- 8.81 vs form B 193.9-204.8 / 200.9-212.0"),
           "MW4": ("P2 slope 15-22 kpc", "-0.3062 +- 0.0762"),
           "MW5": ("P2 slope 15-27.5 kpc", "-0.3089 +- 0.0722 vs form B -0.1573..-0.1374 (d 2.10) / -0.1454..-0.1264 (d 2.26); NFW d 1.75")}
    for k, (w, n) in rel.items():
        add(k, w, "form B (adopted), in-plane reading = CFG553 RM-v", "A-adopted (adopted theory; scored today by the release-day chain; not rescored here)",
            [_q(RES, 23, "every row NOT DIAGNOSTIC"), _q(D1124B, 24, "Scored rows: P2")],
            printed_label={"canonical": "NOT DIAGNOSTIC", "alt": "NOT DIAGNOSTIC"}, printed_numbers=n,
            source="RESULT_MILKY_WAY_2026-12-02.md and its addendum (MWB1). Self-built only.")
    for k, w in (("MW6", "P5 V_c(30 kpc)"), ("MW7", "P5 V_c(40 kpc)"), ("MW8", "P5 V_c(50 kpc)"), ("MW9", "P5 V_c(60 kpc)"),
                 ("MW10", "P5 mean V_c over 30-60 kpc (published scalar)")):
        add(k, w, "form B (adopted), RM-v", "C",
            [_q(D1125, 16, "Rows P5 (30-60 kpc) and the vertical rows P1, P3, P4 get no self-built analysis")],
            measured=None, label=None, needs=NEED_P5 + " This is an adopted-theory row: no label is produced or commented on here.")
    for k, w in (("MW11", "P1 K_z(R0, 1.1)/2 pi G, kill-only bracket RM-v / RM-phi / PD"), ("MW12", "P1 K_z(R, |z|) 36-cell vector, kill-only"),
                 ("MW13", "P3 local dark density, columns, Oort limit, kill-only"), ("MW14", "P4 sigma_z, kill-only, tracer-conditional")):
        add(k, w, "form B (adopted), kill-only bracket", "C",
            [_q(D1125, 16, "Rows P5 (30-60 kpc) and the vertical rows P1, P3, P4 get no self-built analysis")],
            measured=None, label=None, needs=NEED_VERTICAL + " This is an adopted-theory row: no label is produced or commented on here.")
    # ---------------- SB1 chain MW15-MW20
    add("MW15", "SB1, the self-built DR4 curve (feeds MW1-MW5, MW21, MW22 and this lane's class A rows)", "method (Ou+24's)", "D",
        [_q(D1125, 14, "SB1, the record's self-built circular-velocity")], note="not a prediction: the measurement itself. Done today: "
        "41 bins, 39 scored, h = infinity defect disclosed, post hoc diagnostic h 21.7 kpc.")
    add("MW16", "SB1 DR3 validation gate", "method validation", "D", [_q(SB1C, 51, "**PASS = all four.**")],
        note="not a prediction; DONE: GATE PASS (2026-11-26).")
    add("MW17", "A2.7 single-candidate variant", "form B (information)", "D", [_q(SB1A2, 88, "It is printed beside the scored run and decides nothing.")],
        note="not a prediction; run today (MWB1 every row NOT DIAGNOSTIC, LFL1 LEVEL), no weight.")
    add("MW18", "A2.8 random-errors-only variant", "form B (information)", "D", [_q(SB1A2, 118, "It decides nothing.")],
        note="not a prediction; run today (MWB1 slope rows BOTH EXCLUDED on both footings, other rows NOT DIAGNOSTIC; LFL1 LEVEL), no weight.")
    add("MW19", "SPM1 fetch readiness", "transport", "D", [_q(SPM1R, 7, "SPM1 NOT READY: T2")], note="not a prediction; the fetch ran on GO SPM1; K4 PASS.")
    add("MW20", "SMF1 file-builder readiness", "file builder", "D", [_q(SMF1R, 6, "SMF1 NOT READY: twin 1 does not bite")],
        note="not a prediction; the builder ran today (39 bins kept, I1 0 non-finite).")
    # ---------------- LFL1 and the rest
    add("MW21", "LFL1 vector: form B vs the halo predicted in advance", "form B (adopted)",
        "A-adopted (adopted theory; scored today by the release-day chain; not rescored here)",
        [_q(RES, 24, "vector LEVEL"), _q(LFL1C, 61, "**FORM B PREFERRED** if Delta >= 9.")],
        printed_label={"canonical": "LEVEL (chi2 7.72 vs best halo 7.24, Delta -0.48)", "alt": "LEVEL (7.01 vs 7.24, Delta +0.23)"},
        source="RESULT_MILKY_WAY_2026-12-02.md, LFL1 output. Self-built only. Form B: no parameter fitted to any rotation "
               "curve; the halo predicted in advance: none fitted to a curve, best of four preset masses.")
    add("MW22", "LFL1 scalar rows V_c(R0), V(20 kpc) (30-60 kpc not reached)", "form B (adopted)",
        "A-adopted (adopted theory; scored today by the release-day chain; not rescored here)",
        [_q(RES, 24, "Vc(R0) LEVEL; V20 LEVEL")],
        printed_label={"canonical": "V_c(R0) LEVEL; V20 LEVEL", "alt": "V_c(R0) LEVEL; V20 LEVEL"},
        source="RESULT_MILKY_WAY_2026-12-02.md, LFL1 output. Self-built only; the 30-60 kpc rows have no data.")
    add("MW23", "the halo predicted in advance (0.85 / 1.01 / 1.17 / 1.38e12 Msun, contracted)", "LambdaCDM rival construction", "B",
        [_q(D1128, 114, "the predicted halo carries no label and no weight in any label")],
        compared={"V_c(R0)": "measured 229.1 +- 9.8; halo band 228.7..251.2; distance 0.00 (from LFL1's printed output, not recomputed)",
                  "V(20 kpc)": "measured 202.5 +- 8.8; halo band 198.6..219.1; distance 0.00 (same)",
                  "vector chi2": "9.33 / 7.73 / 7.24 / 7.71 over 39 points for the four masses (same)"},
        note="post hoc, informational (decision 11-28 line 118); no parameter fitted to any rotation curve, best of four masses.")
    add("MW24", "escape speed from 30 kpc: form B 376 / 408 / 490 (canonical), 394 / 427 / 507 (alt) to 300 / 460 / inf kpc; "
        "NFW reference 383 / 401 / 451", "form B (table only)", "C",
        [_q(D1128, 42, "No DR4 escape-speed measurement is scored for form"), _q(D1128, 44, "labelled post hoc")],
        measured=None, label=None, needs=NEED_ESC)
    add("MW25", "clusters and tidal tails", "form B (no computed prediction)", "D",
        [_q(D1128, 56, "neither reading is a computed prediction")], note="no computed prediction: not a registration by its own record.")
    add("MW26", "matrix row 32: d ln M / d ln r over 100-200 kpc 0.963 / 0.967; kill <= 0.75", "the law under the adopted external-field reading", "D",
        [_q(R32, 29, "None exists"), _q(D1128B, 73, "not a release-day product")],
        note="not a Gaia DR4 quantity by the record's own words: no instrument measures a 100-200 kpc enclosed-mass slope today.")
    add("MW27", "dwarf sigma vs memory-weighted y_eff from DR4 orbits (June forecast)", "modified-inertia theta(y) reading, retired", "C",
        [_q(DWARF, 24, "will most likely still be a low-power null"), _q(DWARF, 28, "The locked recipe")],
        measured=None, label=None, needs=NEED_DWARF)
    add("MW28", "force-direction diagnostic D(R, z) (October review, untracked)", "v3 / screened v3", "D",
        [_q(REVIEW, 9, "Its actual framework template and DR4 power remain to be calculated.")],
        note="not a registration: the file was never committed and holds no template or rule.")

    # ---------------- H1
    P("\n-- H1: every Milky Way row once, with its class and the deciding sentence found on the cited line")
    ids = [r["id"] for r in rows]
    want = [f"M{i}" for i in range(1, 10)] + [f"MW{i}" for i in range(1, 29)]
    ok_ids = sorted(ids) == sorted(want) and len(ids) == len(set(ids)) == 37
    bad = []
    for r in rows:
        for d in r["decide"]:
            lines = open(os.path.join(REPO, d["file"]), encoding="utf-8").read().split("\n")
            if d["quote"] not in lines[d["line"] - 1]:
                bad.append(f"{r['id']}: {d['file']}:{d['line']}")
    P(f"   rows {len(ids)} (expected 37, each once: {ok_ids}); quotes found on their lines: {not bad} {bad if bad else ''}")
    P("   H1 " + ("PASS" if ok_ids and not bad else "FAIL"))
    counts = {}
    for r in rows:
        c = r["cls"].split(" ")[0]
        counts[c] = counts.get(c, 0) + 1
    P(f"   classes: {counts} (A = scored here as history: M6, M7; 'A-adopted' = MW1-MW5, MW21, MW22, printed labels only)")
    for r in rows:
        P(f"   {r['id']:<5} {r['cls'][:60]:<60} {r['decide'][0]['file']}:{r['decide'][0]['line']}")
    return rows
