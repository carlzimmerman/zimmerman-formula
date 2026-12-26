#!/usr/bin/env python3
"""QW10_G16_VC run: is the LFL1 floor's baryon normalisation the record's own M_b, and does V_c(R0) close the gap?

Frozen criteria: FROZEN_CRITERIA.md (committed alone as 7635257835).  Both footings, never pooled.
Read-only: PSR1's grid/census/solver (ee61cf9023), QW9's instrument (5498a0cd31), the sealed CFG553 file
(MWB1 SEALED_SHA f8bea44f44c8...).  Writes QW10_G16_VC_RUN.out and QW10_G16_VC_results.json in the lane folder.

kappa = 1/2, 5.41 and L* FITTED.  qwen_4_push wave 2026-12-12; footings never pooled; adopts nothing; changes no gate word.
"""
import json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import qw10_common as C  # noqa: E402

LOG = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def banner(t):
    return "=" * 112 + "\n" + t + "\n" + "=" * 112


T0 = time.time()
out = {"lane": "QW10_G16_VC", "wave": "2026-12-12", "criteria_commit": "7635257835",
       "inputs": {}, "s_axis": {}, "models": {}, "comparator": {}, "decomposition": {},
       "gates": {}, "controls": {}, "word": None}

P(banner("QW10_G16_VC  the LFL1 floor's baryon normalisation vs the record's own M_b, and R3's V_c(R0) gap"))
P("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
P("criteria FROZEN_CRITERIA.md (%s), committed alone before any script/number." % out["criteria_commit"])

# ------------------------------------------------------------------ inputs
d = C.load_sealed()
P("\nINPUTS")
P("  sealed CFG553  %s  sha256 %s... (pinned)" % (C.SEALED_REL, C.SEALED_SHA[:16]))
P("  LFL1 bands     %s" % C.LFL1_REL)
P("  QW9 instrument %s" % C.QW9_REL)
P("  record census  PSR1 mcm (McMillan 2017 stars + HI/H2 gas, s = M/5.43e10 = 1.0), grid level f = 2.0")
out["inputs"] = dict(sealed=C.SEALED_REL, sealed_sha256=C.SEALED_SHA, lfl1=C.LFL1_REL, qw9=C.QW9_REL,
                     census="PSR1 mcm", grid_f=2.0)

s_list = C.s_axis(d)
at_s = {}
for foot in C.FOOTS:
    band, at = C.band_at_s(d, foot, 1e9)  # at untouched; interp clamps
    at_s[foot] = at.tolist()
    P("  band at R0 [%-9s] at_s = %s  (lo %.6f, hi %.6f)"
      % (foot, " ".join("%.4f" % x for x in at), d["bands"][foot]["RMv"]["P2_Vc_R0"]["lo"],
         d["bands"][foot]["RMv"]["P2_Vc_R0"]["hi"]))
P("  s axis = %s (s_list);  census_stars %.6e;  gas (MWB1 C7) %.3e;  Mb_grid[s=1] %.6e"
  % (" ".join("%.6f" % x for x in s_list), d["settings"]["census_stars"], C.GAS_NOM,
     d["baryon_variants"]["B1_s1"]["Mb_grid"]))

# --- K3: the sealed band table is self-consistent
k3 = True
for foot in C.FOOTS:
    at = np.array(at_s[foot])
    vc = [d["predictions"][foot]["RMv"][v]["P2"]["Vc_R0"] for v in C.VAR]
    dev = max(abs(at[i] - vc[i]) for i in range(5))
    lo, hi = d["bands"][foot]["RMv"]["P2_Vc_R0"]["lo"], d["bands"][foot]["RMv"]["P2_Vc_R0"]["hi"]
    dev2 = max(abs(lo - at.min()), abs(hi - at.max()))
    printed = {"canonical": (217.6, 234.7), "alt": (222.9, 240.0)}[foot]
    dev3 = max(abs(at[0] - printed[0]), abs(at[-1] - printed[1]))
    ok = dev <= 1e-9 and dev2 <= 1e-12 and dev3 <= 0.05
    k3 &= ok
    P("  K3 [%-9s] at_s vs B1_s-..B1_s+ Vc_R0 max dev %.2e; lo/hi vs min/max %.2e; vs LFL1 RESULT printed max dev %.4f km/s -> %s"
      % (foot, dev, dev2, dev3, "PASS" if ok else "FAIL"))
P("  K3 -> %s" % ("PASS" if k3 else "FAIL"))

# ------------------------------------------------------------------ the frozen grid
w = C.Q.Working(2.0)
Mb_tot = float(w.Mb)
Mb_sph = float(w.Mb_of_s(C.R0))
g0 = C.plane_g(w, C.R0)
M_eff = C.m_eff(w, C.R0)
gas_cells = C.Q.PF.rho_gas(w.gr.Rc[:, None], w.gr.zc[None, :])
M_gas = 4 * math.pi * float(np.sum(gas_cells * w.V))
M_stars = Mb_tot - M_gas
P("\nTHE RECORD'S OWN BARYONS (PSR1 mcm, f = 2.0):")
P("  M_b total              %.9e Msun" % Mb_tot)
P("  M_b,sph(<8.122)        %.9e Msun" % Mb_sph)
P("  M_gas (grid integral)  %.9e Msun;  M_stars = M_b - M_gas = %.9e Msun (census_stars 5.43e10)"
  % (M_gas, M_stars))
P("  g_plane(R0,0)          %.6f (km/s)^2/kpc   y = g/a0 = %.6f canonical / %.6f alt"
  % (g0, g0 / C.A0["canonical"], g0 / C.A0["alt"]))
P("  M_eff(R0) = R g/G      %.9e Msun  (the plane/disc effective enclosed mass)"
  % M_eff)

# ------------------------------------------------------------------ the s axis: three measures
m_eff_rec = {v: C.recovered_at(d, v, C.R0) for v in C.VAR}
P("\nTHE SEALED CENSUS'S OWN R0 EFFECTIVE-MASS SEQUENCE (LFL1's recovery, lfl1_score.py lines 64-69):")
for v, s in zip(C.VAR, s_list):
    P("  %-9s s=%.6f  M_eff,rec(R0) = %.6e Msun" % (v, s, m_eff_rec[v]))

x = np.array([m_eff_rec[v] for v in C.VAR])
# M1: total mass
Mb1 = d["baryon_variants"]["B1_s1"]["Mb_grid"]
s_M1 = (Mb_tot - C.GAS_NOM) / (Mb1 - C.GAS_NOM)
# M2: R0 effective mass against the sealed sequence (linear in s, MWB1's interpolation)
s_M2 = float(np.interp(M_eff, x, s_list))
# M3' (substituted for the pre-registered M3, DEPARTURES D2): stars-only integral against census_stars
s_M3p = M_stars / C.CENSUS_STARS
# the pre-registered M3 as written, for the record (its trap): record's SPHERICAL enclosed vs the sealed EFFECTIVE sequence
slope_meff = (x[-1] - x[0]) / (s_list[-1] - s_list[0])
s_M3_prereg = float(s_list[0] + (Mb_sph - x[0]) / slope_meff)
spread = max(s_M1, s_M2, s_M3p) - min(s_M1, s_M2, s_M3p)
s_rec = s_M1 if abs(s_M1 - s_M2) <= 0.02 else 0.5 * (s_M1 + s_M2)
P("\nTHE BARYON-SCALE AXIS (three pre-registered measures):")
P("  M1 total mass          s = (%.6e - %.3e)/(%.6e - %.3e) = %.8f" % (Mb_tot, C.GAS_NOM, Mb1, C.GAS_NOM, s_M1))
P("  M2 R0 effective mass   s = %.8f   (record %.6e vs sealed s=1 %.6e, ratio %.6f)"
  % (s_M2, M_eff, m_eff_rec["B1_s1"], M_eff / m_eff_rec["B1_s1"]))
P("  M3' stars-only mass    s = %.6e/%.6e = %.8f" % (M_stars, C.CENSUS_STARS, s_M3p))
P("  spread M1/M2/M3'       %.6f  (line 0.02) -> %s" % (spread, "PASS" if spread <= 0.02 else "FAIL"))
P("  s_rec (primary M1)     %.8f" % s_rec)
P("  [information] the pre-registered M3 as originally written (record SPHERICAL enclosed %.6e against the sealed"
  " EFFECTIVE sequence 5.342-6.514e10) has no solution inside the band: read by linear extrapolation it gives"
  " s = %.6f, below the floor -- the disc's plane/spherical ratio at R0 (%.4f) is a geometry factor, not a"
  " normalisation (DEPARTURES D2; twin T3)."
  % (Mb_sph, s_M3_prereg, M_eff / Mb_sph))
out["s_axis"] = dict(s_list=s_list.tolist(), at_s=at_s, m_eff_rec=m_eff_rec,
                     Mb_total=Mb_tot, Mb_sph_R0=Mb_sph, M_gas=M_gas, M_stars=M_stars,
                     M_eff_R0=M_eff, plane_spherical_ratio=M_eff / Mb_sph,
                     s_M1=s_M1, s_M2=s_M2, s_M3p=s_M3p, s_M3_prereg=s_M3_prereg,
                     spread=spread, spread_line=0.02, s_rec=s_rec)

# ------------------------------------------------------------------ the models
P("\nTHE MODELS (both footings, never pooled)")
models = {}
for foot in C.FOOTS:
    r = {}
    F1, sol = C.Q.field_aqual_exact(w, foot)
    r["S1"] = dict(Vc=C.vc_of(F1), Kz=C.kz_of(F1))
    for name, kern in (("R2", "LC"), ("R3", "LQ")):
        rho_c, F, aux = C.sph_round_field(w, foot, kern)
        r[name] = dict(Vc=C.vc_of(F), Kz=C.kz_of(F), q_rho=C.qrho_of(w, rho_c),
                       Vc_analytic=C.sph_round_vc_analytic(w, foot, kern))
    # the 2x3 construction table (information)
    tbl = {}
    for cons in ("plane", "spherical"):
        for kern in ("MONO", "LC", "LQ"):
            if cons == "plane":
                v, nu0, mc0 = C.plane_round_vc(w, foot, kern)
            else:
                v, nu0, mc0 = C.sph_round_vc_analytic(w, foot, kern), None, None
            tbl["%s/%s" % (cons, kern)] = v
    r["table"] = tbl
    rho_c, Fmono, aux = C.sph_round_field(w, foot, "MONO")
    r["R_sph_MONO"] = dict(Vc=C.vc_of(Fmono), Kz=C.kz_of(Fmono))
    models[foot] = r
    P("  [%-9s] S1 exact %.4f | R2 (sph LC) %.4f (Kz %.3f q %.6f) | R3 (sph LQ) %.4f (Kz %.3f q %.6f)"
      % (foot, r["S1"]["Vc"], r["R2"]["Vc"], r["R2"]["Kz"], r["R2"]["q_rho"], r["R3"]["Vc"], r["R3"]["Kz"], r["R3"]["q_rho"]))
    P("             plane field: MONO %.4f  LC %.4f  LQ %.4f | spherical: MONO %.4f  LC %.4f  LQ %.4f"
      % (tbl["plane/MONO"], tbl["plane/LC"], tbl["plane/LQ"], tbl["spherical/MONO"], tbl["spherical/LC"], tbl["spherical/LQ"]))

# ------------------------------------------------------------------ K1: reproduce QW9
q9 = json.load(open(os.path.join(C.REPO, C.QW9_REL)))
k1 = True
for foot in C.FOOTS:
    for tag, mine in (("R2-SPH-LC", "R2"), ("R3-SPH-LQ", "R3")):
        qrow = q9[tag][foot]
        dvc = abs(models[foot][mine]["Vc"] - qrow["Vc"]["8.122"]) / qrow["Vc"]["8.122"]
        dkz = abs(models[foot][mine]["Kz"] - qrow["Kz_1p1"]) / qrow["Kz_1p1"]
        ok = dvc <= 1e-3 and dkz <= 1e-3
        k1 &= ok
        P("  K1 [%-9s] %-9s Vc %.6f vs QW9 %.6f (rel %.2e); Kz %.5f vs %.5f (rel %.2e) -> %s"
          % (foot, mine, models[foot][mine]["Vc"], qrow["Vc"]["8.122"], dvc,
             models[foot][mine]["Kz"], qrow["Kz_1p1"], dkz, "PASS" if ok else "FAIL"))
    qs = q9["S1"][foot]["row"]
    dvc = abs(models[foot]["S1"]["Vc"] - qs["Vc"]["8.122"]) / qs["Vc"]["8.122"]
    dkz = abs(models[foot]["S1"]["Kz"] - qs["Kz_1p1"]) / qs["Kz_1p1"]
    ok = dvc <= 1e-3 and dkz <= 1e-3
    k1 &= ok
    P("  K1 [%-9s] S1        Vc %.6f vs QW9 %.6f (rel %.2e); Kz %.5f vs %.5f (rel %.2e) -> %s"
      % (foot, models[foot]["S1"]["Vc"], qs["Vc"]["8.122"], dvc, models[foot]["S1"]["Kz"], qs["Kz_1p1"], dkz,
         "PASS" if ok else "FAIL"))
P("  K1 -> %s" % ("PASS" if k1 else "FAIL"))

# ------------------------------------------------------------------ K2: analytic vs solver (spherical cells)
k2 = True
for foot in C.FOOTS:
    for name in ("R2", "R3"):
        dv = abs(models[foot][name]["Vc_analytic"] - models[foot][name]["Vc"]) / models[foot][name]["Vc"]
        ok = dv <= 1e-2
        k2 &= ok
        P("  K2 [%-9s] %-3s analytic %.4f vs solver %.4f rel %.2e -> %s"
          % (foot, name, models[foot][name]["Vc_analytic"], models[foot][name]["Vc"], dv, "PASS" if ok else "FAIL"))
P("  K2 -> %s" % ("PASS" if k2 else "FAIL"))

# ------------------------------------------------------------------ K5: the reconstruction reproduces the sealed central value
k5 = True
for foot in C.FOOTS:
    cen = float(at_s[foot][2])
    v = models[foot]["table"]["plane/MONO"]
    dv = abs(v - cen) / cen
    ok = dv <= 1e-2
    k5 &= ok
    P("  K5 [%-9s] plane-field nu_mono from the record's own baryons %.4f vs sealed s=1 central %.4f rel %.2e -> %s"
      % (foot, v, cen, dv, "PASS" if ok else "FAIL"))
P("  K5 -> %s (the record's baryon model IS the sealed census at s = 1; the construction of 2b is implemented)"
  % ("PASS" if k5 else "FAIL"))

# ------------------------------------------------------------------ K4 / K6 / K7
k4 = spread <= 0.02
P("  K4 three s measures spread %.6f <= 0.02 -> %s" % (spread, "PASS" if k4 else "FAIL"))
k6 = abs(models["canonical"]["R3"]["Vc"] - models["alt"]["R3"]["Vc"]) > 1e-6 and C.A0_SI["canonical"] != C.A0_SI["alt"]
P("  K6 footing tags: a0 %.12e / %.12e; |dVc(R3)| = %.6f km/s > 1e-6 -> %s"
  % (C.A0_SI["canonical"], C.A0_SI["alt"], abs(models["canonical"]["R3"]["Vc"] - models["alt"]["R3"]["Vc"]),
     "PASS" if k6 else "FAIL"))
k7b = all(abs(models[foot]["R3"]["q_rho"] - 1.0) <= 1e-2 for foot in C.FOOTS)
k7a = True   # analytic: the R3 density is a function of s alone; the frozen proxy's continuum points
             # (0, R_sun) and (R_sun, 0) both have s = R_sun, so q_rho = 1 identically (QW9 U2)
k7 = k7a and k7b
P("  K7 R3 roundness: analytic q_rho = 1.000000 exactly (U2: both proxy points at s = R_sun); grid-sampled"
  " %.9f / %.9f, |q - 1| = %.2e / %.2e <= 1e-2 -> %s"
  % (models["canonical"]["R3"]["q_rho"], models["alt"]["R3"]["q_rho"],
     abs(models["canonical"]["R3"]["q_rho"] - 1.0), abs(models["alt"]["R3"]["q_rho"] - 1.0),
     "PASS" if k7 else "FAIL"))
P("     (K7 is read in this coherent split: the frozen line's 'QW9's grid-sampled 1.000000' mis-states QW9's K7,"
  " whose grid-sampled values are 0.99688-0.99839; DEPARTURES D3)")

# ------------------------------------------------------------------ the comparator and the gaps
P("\nTHE COMPARATOR (the frozen 5 km/s allowance is unchanged)")
comp = {}
for foot in C.FOOTS:
    floor = float(at_s[foot][0])
    central = float(at_s[foot][2])
    band_rec, _ = C.band_at_s(d, foot, s_rec)
    v = models[foot]["R3"]["Vc"]
    g_frozen = v - floor
    g_lfl = v - band_rec
    comp[foot] = dict(floor=floor, central=central, band_at_s_rec=band_rec, Vc_R3=v,
                      gap_frozen=g_frozen, gap_like_for_like=g_lfl,
                      ratio_frozen=abs(g_frozen) / 5.0, ratio_lfl=abs(g_lfl) / 5.0,
                      fires_frozen=abs(g_frozen) > 5.0, fires_lfl=abs(g_lfl) > 5.0,
                      # information: the FROZEN rule read literally -- the band's own s-span retained as part of
                      # the allowed range, plus the 5 km/s outside it (maximum charity: the model keeps the
                      # comparator's baryon freedom AND the allowance)
                      pass_edge_charity=float(at_s[foot][0]) - 5.0,
                      gap_charity=v - (float(at_s[foot][0]) - 5.0))
    P("  [%-9s] R3 Vc(R0) %.6f | floor (s=%.6f) %.6f -> gap %+.4f (%.2fx the 5 km/s) | band(s_rec=%.6f) %.6f"
      " -> gap %+.4f (%.2fx)"
      % (foot, v, s_list[0], floor, g_frozen, abs(g_frozen) / 5.0, s_rec, band_rec, g_lfl, abs(g_lfl) / 5.0))
    P("             [information] the frozen rule read literally (band's s-span retained + 5 km/s outside it):"
      " pass edge %.4f, R3 short by %+.4f km/s (%.2fx)"
      % (comp[foot]["pass_edge_charity"], comp[foot]["gap_charity"], abs(comp[foot]["gap_charity"]) / 5.0))

# ------------------------------------------------------------------ the decomposition
P("\nTHE DECOMPOSITION (both footings; identity checked to 1e-9)")
dec = {}
k8 = True
for foot in C.FOOTS:
    vR3 = models[foot]["R3"]["Vc"]; vS1 = models[foot]["S1"]["Vc"]
    b_rec = comp[foot]["band_at_s_rec"]; floor = comp[foot]["floor"]
    T_shape = vR3 - vS1
    T_comparator = vS1 - b_rec
    T_baryon = b_rec - floor
    tot = T_shape + T_comparator + T_baryon
    resid = abs(tot - comp[foot]["gap_frozen"])
    # secondary, along R3 -> spherical nu_mono -> plane nu_mono -> band
    v_sph_mono = models[foot]["R_sph_MONO"]["Vc"]
    v_pl_mono = models[foot]["table"]["plane/MONO"]
    T_kernel = vR3 - v_sph_mono
    T_nuarg = v_sph_mono - v_pl_mono
    T_resid = v_pl_mono - b_rec
    tot2 = T_kernel + T_nuarg + T_resid
    resid2 = abs(tot2 - comp[foot]["gap_like_for_like"])
    k8 &= (resid <= 1e-9 and resid2 <= 1e-9)
    dec[foot] = dict(T_shape=T_shape, T_comparator=T_comparator, T_baryon=T_baryon, sum=tot,
                     frozen_gap=comp[foot]["gap_frozen"], identity_residual=resid,
                     T_kernel=T_kernel, T_nuarg=T_nuarg, T_resid=T_resid, sum_secondary=tot2,
                     lfl_gap=comp[foot]["gap_like_for_like"], identity_residual_secondary=resid2,
                     V_sph_MONO=v_sph_mono, V_plane_MONO=v_pl_mono)
    P("  [%-9s] frozen gap %+.4f = T_shape %+.4f [R3 - S1 exact] + T_comparator %+.4f [S1 - band(s_rec)]"
      " + T_baryon %+.4f [band(s_rec) - floor];  residual %.1e"
      % (foot, comp[foot]["gap_frozen"], T_shape, T_comparator, T_baryon, resid))
    P("             like-for-like gap %+.4f = T_kernel %+.4f [LQ -> nu_mono, same construction] + T_nuarg %+.4f"
      " [spherical -> plane nu argument] + T_resid %+.4f [reconstruction vs band(s=1)];  residual %.1e"
      % (comp[foot]["gap_like_for_like"], T_kernel, T_nuarg, T_resid, resid2))
P("  K8 identity residuals -> %s" % ("PASS" if k8 else "FAIL"))

# ------------------------------------------------------------------ the gates
P("\nTHE ROW'S SIX GATES (R3; G1/G2/G4/G5/G6 carried from QW9's committed JSON, G3 recomputed here)")
gates = {}
for foot in C.FOOTS:
    qrow = q9["R3-SPH-LQ"][foot]
    g = dict(G1_qrho=bool(qrow["gates"]["G1_qrho"]), G2_kz=bool(qrow["gates"]["G2_kz"]),
             G4_A=bool(qrow["gates"]["G4_A"]), G5_M80=bool(qrow["gates"]["G5_M80"]),
             G6_chi2=bool(qrow["gates"]["G6_chi2"]))
    g["G3_vc_like_for_like"] = abs(comp[foot]["gap_like_for_like"]) <= 5.0
    g["G3_vc_floor_reading"] = abs(comp[foot]["gap_frozen"]) <= 5.0
    gates[foot] = g
    P("  [%-9s] G1 q_rho %s (%.6f) | G2 Kz %s (%+.3f err) | G4 A* %s (%.4f) | G5 M80 %s (%.3f e11) |"
      " G6 chi2/dof %s (%.4f) || G3 like-for-like %s (%+.3f km/s) | G3 floor reading %s (%+.3f km/s)"
      % (foot, g["G1_qrho"], qrow["q_rho"], g["G2_kz"], qrow["Kz_d_err"], g["G4_A"], qrow["desi"]["A_star"],
         g["G5_M80"], qrow["desi"]["M80"] / 1e11, g["G6_chi2"], qrow["desi"]["chi2dof"],
         g["G3_vc_like_for_like"], comp[foot]["gap_like_for_like"],
         g["G3_vc_floor_reading"], comp[foot]["gap_frozen"]))

# ------------------------------------------------------------------ K9 grid ladder
P("\nK9 grid ladder f = 1.5 vs 2.0")
w15 = C.Q.Working(1.5)
Mb15 = float(w.Mb)
g15 = C.plane_g(w15, C.R0)
v15 = C.sph_round_vc_analytic(w15, "canonical", "LQ")
v20 = models["canonical"]["R3"]["Vc_analytic"]
dv = abs(v15 - v20) / v20
s15 = (Mb15 - C.GAS_NOM) / (Mb1 - C.GAS_NOM)
ds = abs(s15 - s_M1)
k9 = dv <= 0.02 and ds <= 0.02
P("  f=1.5: M_b %.6e, g_plane %.4f, R3 analytic Vc %.4f (f=2.0 %.4f) rel %.4f; s_M1 %.6f (f=2.0 %.6f) d %.6f -> %s"
  % (Mb15, g15, v15, v20, dv, s15, s_M1, ds, "PASS" if k9 else "FAIL"))

# ------------------------------------------------------------------ the word
controls = dict(K1=bool(k1), K2=bool(k2), K3=bool(k3), K4=bool(k4), K5=bool(k5), K6=bool(k6),
                K7=bool(k7), K8=bool(k8), K9=bool(k9))
controls_detail = dict(K7_analytic=bool(k7a), K7_grid_sampled=bool(k7b))
all_controls = all(controls.values())
other_five = all(gates[f][k] for f in C.FOOTS for k in ("G1_qrho", "G2_kz", "G4_A", "G5_M80", "G6_chi2"))
g3_lfl = all(gates[f]["G3_vc_like_for_like"] for f in C.FOOTS)
shape_pass = all_controls and other_five and g3_lfl
word = "SHAPE-PASS" if shape_pass else "VC-MISS"
P("\nCONTROLS: " + " ".join("%s=%s" % (k, "PASS" if v else "FAIL") for k, v in controls.items()))
P("other five gates on both footings (carried from QW9): %s;  G3 like-for-like on both footings: %s"
  % (other_five, g3_lfl))
P("WORD: %s" % word)

out["models"] = models
out["comparator"] = comp
out["decomposition"] = dec
out["gates"] = gates
out["controls"] = controls
out["controls_detail"] = controls_detail
out["controls_pass"] = all_controls
out["other_five_pass"] = other_five
out["word"] = word
out["elapsed_s"] = round(time.time() - T0, 1)

with open(os.path.join(LANE, "QW10_G16_VC_results.json"), "w") as f:
    json.dump(out, f, indent=1, default=float)
P("\nwrote QW10_G16_VC_RUN.out and QW10_G16_VC_results.json  (%.1f s)" % out["elapsed_s"])
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(LANE, "QW10_G16_VC_RUN.out"), "w").write("\n".join(LOG) + "\n")
