"""QW8_STRONG_LAB -- the three frozen tiers.  Writes QW8_STRONG_LAB_results.json.

Run:  python3 qwen_4_push/AGENTS_2026_12_12/QW8_STRONG_LAB/scripts/qw8_tiers.py
"""
import json
import os

from qw8_common import (FOOTINGS, HERE, ROOT, dipole_derivation, lab_numbers,
                       pulsar_numbers, shadow_numbers, word_from_lines)

import sympy as sp

OUT = os.path.join(HERE, "..", "QW8_STRONG_LAB_results.json")


def tier_a():
    num = pulsar_numbers()
    deriv = dipole_derivation()
    J = num["pulsars"]["J0737-3039A/B"]
    B = num["pulsars"]["B1913+16"]
    # theory ceiling on both footings
    R_can = max(J["R_dip_ceiling"]["canonical"], B["R_dip_ceiling"]["canonical"])
    R_alt = max(J["R_dip_ceiling"]["alt"], B["R_dip_ceiling"]["alt"])
    R = max(R_can, R_alt)
    # SEP from the record's PPN lines (G3): beta-1 <= 1.1e-12, gamma-1 <= 9.8e-14 can / 1.3e-13 alt
    sep_can = 4*1.1e-12 + 9.8e-14
    sep_alt = 4*1.1e-12 + 1.3e-13
    sep = max(sep_can, sep_alt)
    lines = [
        dict(name="R_dip vs J0737-3039A/B", value=R, pass_line=1e-5*J["frac_precision"],
             fail_line=J["frac_precision"]),
        dict(name="R_dip vs B1913+16", value=R, pass_line=1e-5*B["frac_precision"],
             fail_line=B["frac_precision"]),
        dict(name="Delta_SEP vs LLR Nordtvedt", value=sep, pass_line=1e-5*3e-4,
             fail_line=3e-4),
    ]
    word = word_from_lines(lines)
    # margins
    for L in lines:
        L["value_over_bound"] = L["value"]/L["fail_line"]
        L["bound_over_value"] = (L["fail_line"]/L["value"]) if L["value"] > 0 else None
    return dict(word=word, lines=lines, derivation=deriv, numbers=num,
                theory_R_canonical=R_can, theory_R_alt=R_alt,
                SEP_canonical=sep_can, SEP_alt=sep_alt,
                assumptions=[
                    "A1 the record's action (A)/L88 form with S_m[psi,g] minimally coupled (dS_m/dtheta = 0)",
                    "A2 no phi R / non-minimal clock-curvature term (L88 M4a)",
                    "A3 the clock shift symmetry theta -> theta + c is exact (theta only in derivatives; QW5_ACTION_TERM T2)",
                    "A4 the only residual scalar charge is the F(Q)Theta clock-metric mixing, whose static effect is the record's own MOND kernel (L88 M4c)",
                    "A5 charge difference Delta_alpha <= 2 alpha_int (worst case, opposite signs), alpha_int evaluated at the neutron-star internal field G M/R^2 with M=1.4 Msun, R=12 km",
                    "A6 the pulsar precisions are the record transcriptions (Kramer et al. 2021; Weisberg & Huang 2016), PROVISIONAL",
                    "A7 the PPN lines are the record's G3 row: beta-1 <= 1.1e-12, gamma-1 <= 9.8e-14 can / 1.3e-13 alt",
                ])


def tier_b():
    sh = shadow_numbers()
    M87 = sh["holes"]["M87*"]; SGR = sh["holes"]["Sgr A*"]; LIGO = sh["holes"]["LIGO 30 Msun"]
    sig_M87 = sh["EHT"]["M87*"]["sigma"]
    sig_Sgr = sh["EHT"]["Sgr A*"]["sigma"]
    ligo_prec = 0.10          # PROVISIONAL LIGO ringdown frequency precision
    lines = [
        dict(name="shadow M87*", value=abs(M87["db_over_b"]), pass_line=1e-5*sig_M87,
             fail_line=sig_M87),
        dict(name="shadow Sgr A*", value=abs(SGR["db_over_b"]), pass_line=1e-5*sig_Sgr,
             fail_line=sig_Sgr),
        dict(name="QNM ell=2 m=2 (not computed)", value=None, pass_line=1e-5*ligo_prec,
             fail_line=ligo_prec),
    ]
    word = word_from_lines(lines)
    for L in lines:
        if L["value"] is not None:
            L["bound_over_value"] = L["fail_line"]/L["value"]
    return dict(word=word, lines=lines, shadow=sh, ligo_precision=ligo_prec,
                certified=dict(
                    b_c="BHS1.shadow_b: sqrt(27 M^2) = 3 sqrt(3) M (Lean, std axioms)",
                    photon_sphere="BHS1.photon_sphere: r = 3M exactly, Lambda terms cancel",
                    sds="QW5B7L.exists_two_roots: f = 1 - 2M/r - Lambda r^2/3, two positive roots"),
                qnm_note=("delta omega / omega = 0 IDENTICALLY at Lambda = 0: the certified background is exactly "
                          "Schwarzschild there, so the tensor QNM is GR's by identity, not by fit. At Lambda > 0 the "
                          "eikonal-exact shift is sqrt(1 - 9 Lambda M^2) - 1 = -4.5 Lambda M^2 + O((Lambda M^2)^2); "
                          "the ell=2 coefficient is NOT computed (no reliable eigenvalue solver in this lane: two "
                          "attempts produced spurious roots and failed control C3). Reported as a bound with a "
                          "conservative factor 100 on the eikonal coefficient."),
                qnm_bound=dict(M87=100*abs(M87["eikonal_domega_over_omega"]),
                               SgrA=100*abs(SGR["eikonal_domega_over_omega"]),
                               LIGO30=100*abs(LIGO["eikonal_domega_over_omega"])),
                assumptions=[
                    "B1 the strong-field static vacuum solution is exactly SdS with the stealth (Painleve) clock (BHS1 DERIVED; Lean)",
                    "B2 the tensor principal part is Einstein's (c_T = c exactly, QW6 c_T theorem; BHS1 3b cited QX17B)",
                    "B3 the shadow is the photon-sphere impact parameter b_c = r/sqrt(f) at r = 3M",
                    "B4 the EHT widths are the record's PROVISIONAL numbers (EHT 2019 VI / Psaltis 2020; EHT 2022 VI)",
                    "B5 LIGO ringdown frequency precision 0.10 (PROVISIONAL, stated from memory, no network)",
                    "B6 Lambda M^2 inherited from the BHS1 numbers JSON (M87*) and scaled by (M/M87*)^2",
                ])


def tier_c():
    lab = lab_numbers()
    worst = 0.0
    for fk, d in lab["footings"].items():
        worst = max(worst, d["alpha_formB"])
    aEW, aCas = lab["alpha_EW"], lab["alpha_Cas"]
    lines = [
        dict(name="alpha_lab vs Eot-Wash anchor", value=worst, pass_line=1e-5*aEW, fail_line=aEW),
        dict(name="alpha_lab vs Casimir anchor", value=worst, pass_line=1e-5*aCas, fail_line=aCas),
    ]
    word = word_from_lines(lines)
    for L in lines:
        L["bound_over_value"] = L["fail_line"]/L["value"]
    # robustness band: PASS holds for every alpha_bound >= worst/1e-5
    thr = worst/1e-5
    band = lab["band"]
    band_ok = all((worst <= 1e-5*b) for b in band)
    return dict(word=word, lines=lines, lab=lab, alpha_worst=worst,
                alpha_bound_threshold=thr, band=band, band_all_pass=band_ok,
                kill_window=dict(
                    current_bound=min(aEW, aCas),
                    framework_alpha=worst,
                    margin_current=min(aEW, aCas)/worst,
                    margin_weakest_band=band[0]/worst,
                    kill=("a confirmed 3-sigma alpha(0.5535 mm) > 1e-10 (about 17x the framework ceiling) "
                          "with no conventional explanation would contradict the claim that the MOND sector "
                          "is the only sub-mm fifth force"),
                    discovery=("a range-dependent alpha ~ 5e-12 at 0.5535 mm would sit at the framework's "
                               "own magnitude; the framework's actual signature is a constant offset "
                               "a0/2 (4.68e-11 can / 5.66e-11 alt m/s^2), which is an absolute-gravimetry "
                               "target, not a torsion-balance one"),
                    argon_kill=("a 0.5535 mm line at eps = 1e-12 (allowed with margin 6.25e3) kills CFG723 E6 "
                                "and therefore the framework; a null bounds eps < 1e-12")),
                assumptions=[
                    "C1 the law is form B: g_obs^2 - g_bar^2 = a0 g_bar (THEORY.md / the record's law)",
                    "C2 the lab field is g = 9.8 m/s^2 (Earth's surface), g/a0 = 1.0470e11 can / 8.6639e10 alt",
                    "C3 the exponential-kernel reading is the L89 static equation mu(y) = 1 - e^{-y}",
                    "C4 a constant force offset has no 0.5535 mm structure; the frozen projection is alpha_lambda = 0 with ceiling alpha_lab",
                    "C5 the ARGON native scale is the record's m_native = (rho_DE hbar^3/c^3)^{1/4}, lambda = h/(m c) (recomputed here)",
                    "C6 the Eot-Wash (1e-2) and Casimir (1e-3) anchors are PROVISIONAL (stated from memory, no network); the tier word is re-evaluated over the frozen band [1e-4, 1]",
                ])


def main():
    A, B, C = tier_a(), tier_b(), tier_c()
    res = dict(lane="QW8_STRONG_LAB", wave="qwen_4_push wave 2026-12-12",
               footings=FOOTINGS, tier_a=A, tier_b=B, tier_c=C,
               words=dict(a=A["word"], b=B["word"], c=C["word"]))
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)

    print("="*78)
    print("QW8_STRONG_LAB -- three tiers (pillar 28)")
    print("="*78)
    print("\n(a) BINARY-PULSAR SCALAR DIPOLE RADIATION")
    print("    derived: P_dip/P_GR = %s   (residual %s)" % (A["derivation"]["ratio_in_v"],
                                                           A["derivation"]["residual"]))
    num = A["numbers"]
    for nm, r in num["pulsars"].items():
        print(f"    {nm}: Pb={r['Pb_s']:.6f}s M={r['M_msun']} Msun  a={r['a_m']:.6e} m "
              f"(record {r['a_record']:.6e}, rel {r['a_rel_diff']:.1e})  v/c={r['v_over_c']:.4e}  "
              f"(c/v)^2={r['cv2']:.4e}")
        print(f"        record precision {r['frac_precision']:.2e};  Delta_alpha bound can {r['Delta_alpha_bound']['canonical']:.3e} "
              f"alt {r['Delta_alpha_bound']['alt']:.3e};  R_dip @ Delta_alpha=1e-3 = {r['R_dip_at_1e-3']:.3e}")
    print(f"    neutron star: M=1.4 Msun R=12 km -> g_int={num['g_int']:.4e} m/s^2")
    for fk, d in num["footings"].items():
        print(f"      {fk}: a0={d['a0']:.6e} y_int={d['y_int']:.3e} alpha_int(formB)={d['alpha_int_formB']:.3e} "
              f"alpha_int(exp)={d['alpha_int_exp']:.1e}")
    print(f"    theory ceiling R_dip: canonical {A['theory_R_canonical']:.3e}  alt {A['theory_R_alt']:.3e}")
    print(f"    Delta_SEP: canonical {A['SEP_canonical']:.3e}  alt {A['SEP_alt']:.3e}")
    for L in A["lines"]:
        print(f"    {L['name']}: value {L['value']:.3e} pass<= {L['pass_line']:.3e} fail> {L['fail_line']:.3e} -> {L['state']}"
              + (f"  (bound/value {L['bound_over_value']:.2e})" if L.get('bound_over_value') else ""))
    print(f"    WORD (a): {A['word']}")

    print("\n(b) STRONG FIELD: SHADOW + QNM")
    for nm, d in B["shadow"]["holes"].items():
        print(f"    {nm}: M={d['M_msun']:.3e} Msun  Lambda r_g^2={d['Lambda_rg2']:.4e}  "
              f"db/b={d['db_over_b']:.4e}  eikonal domega/omega={d['eikonal_domega_over_omega']:.4e}")
    print(f"    EHT widths: M87* {B['shadow']['EHT']['M87*']['sigma']}  Sgr A* {B['shadow']['EHT']['Sgr A*']['sigma']}"
          f"  (LIGO ringdown precision {B['ligo_precision']} PROVISIONAL)")
    print("    QNM bound (100x eikonal): M87* %.3e  Sgr A* %.3e  LIGO30 %.3e" %
          (B["qnm_bound"]["M87"], B["qnm_bound"]["SgrA"], B["qnm_bound"]["LIGO30"]))
    for L in B["lines"]:
        v = "NOT EVALUATED" if L["value"] is None else f"{L['value']:.3e}"
        print(f"    {L['name']}: {v} pass<= {L['pass_line']:.3e} fail> {L['fail_line']:.3e} -> {L['state']}"
              + (f"  (bound/value {L['bound_over_value']:.2e})" if L.get('bound_over_value') else ""))
    print(f"    WORD (b): {B['word']}")

    print("\n(c) LABORATORY FIFTH FORCE AT THE ARGON NATIVE SCALE")
    lab = C["lab"]
    print(f"    ARGON: m_native={lab['m_native_eV']:.6e} eV -> lambda={lab['lambda_mm']:.6f} mm "
          f"(recomputed {lab['lambda_recomputed_mm']:.6f}) nu={lab['nu_Hz']:.4e} Hz")
    for fk, d in lab["footings"].items():
        print(f"      {fk}: y_lab={d['y_lab']:.4e}  alpha_formB={d['alpha_formB']:.6e}  "
              f"alpha_series={d['alpha_series']:.6e}  alpha_exp={d['alpha_exp']:.1e}"
              + (f"  log10 alpha_exp={d['log10_alpha_exp']:.3e}" if d['log10_alpha_exp'] else ""))
        print(f"        constant offset a0/2 = {d['offset']:.4e} m/s^2")
    print(f"    anchors (PROVISIONAL): Eot-Wash {lab['alpha_EW']:.1e}  Casimir {lab['alpha_Cas']:.1e}  band {lab['band']}")
    print(f"    worst alpha_lab = {C['alpha_worst']:.4e}; PASS holds for any anchor >= {C['alpha_bound_threshold']:.3e}"
          f"  (band all-pass: {C['band_all_pass']})")
    for L in C["lines"]:
        print(f"    {L['name']}: value {L['value']:.3e} pass<= {L['pass_line']:.3e} fail> {L['fail_line']:.3e} -> {L['state']}"
              f"  (bound/value {L['bound_over_value']:.2e})")
    print(f"    WORD (c): {C['word']}")
    print("\nWORDS: a=%s  b=%s  c=%s" % (A["word"], B["word"], C["word"]))
    print("wrote", os.path.relpath(OUT, ROOT))
    print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")


if __name__ == "__main__":
    main()
