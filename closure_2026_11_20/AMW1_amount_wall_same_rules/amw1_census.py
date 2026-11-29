#!/usr/bin/env python3
"""AMW1 tasks B and C and the labels (FROZEN_CRITERIA.md sections 4-8; AMENDMENT_A1.md). Reads amw1_arith.json (and, for M2,
amw1_arith_MUTATE.json). Census numbers are PROVISIONAL web reads (arXiv ids in the criteria) or record numbers.
    python3 -I amw1_census.py            -> amw1_census.json / amw1_census.out
    python3 -I amw1_census.py --mutate   -> amw1_census_MUTATE.json / amw1_census_MUTATE.out (M1 and M2)
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import os, sys, json, math, time, hashlib
from pathlib import Path
HERE = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "a0kit")); import a0kit
MUT = "--mutate" in sys.argv; TAG = "amw1_census_MUTATE" if MUT else "amw1_census"
T0 = time.time(); OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")
P("AMW1 census, delivery and labels" + (" -- MUTATE (M1, M2)" if MUT else "") + ". kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
P("criteria sha256 " + hashlib.sha256((HERE / "FROZEN_CRITERIA.md").read_bytes()).hexdigest())
G = 6.674e-11; Msun = 1.989e30; pc = 3.0857e16
FOOT = ("canonical", "alt"); A0 = a0kit.footings()
R541 = 5.41; R_PL = 0.1200 / 0.02237

# ---------------------------------------------------------------- known answers (record arithmetic)
X = lambda x: (math.sqrt(1 + 4 * x * x) - 1) / 2
check("KA1 AMT1: X(59.9979) = 59.50; 59.5/5.41 = 10.998; 5.41/59.5 = 0.0909244",
      abs(X(59.9979) - 59.50) < 1e-3 and abs(59.5 / 5.41 - 10.998) < 1e-3 and abs(5.41 / 59.5 - 0.0909244) < 1e-6,
      f"{X(59.9979):.4f}, {59.5 / 5.41:.4f}, {5.41 / 59.5:.7f}")
xb2 = R541 * (1 + R541)
S = {f: a / (math.pi * G * xb2) * pc ** 2 / Msun for f, a in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))}
check("KA2 GAS1 column a0/(pi G x_b^2) = 6.1627 / 7.4477 Msun/pc^2 (record a0)", abs(S["canonical"] - 6.1627) < 1e-3 and abs(S["alt"] - 7.4477) < 1e-3,
      f"{S['canonical']:.4f} / {S['alt']:.4f}")
check("KA9 Planck 2018 omega_c/omega_b = 0.1200/0.02237 = 5.3643", abs(R_PL - 5.3643) < 1e-4, f"{R_PL:.5f}")

# ---------------------------------------------------------------- census inputs (criteria section 2)
CEN = dict(f_star_chab=0.045, sf_star_chab=0.012, offset_dex=0.15, f_cold=0.011, f_icm=0.0375, f_groups=0.054,
           f_IGM_CN=(0.76, 0.10, 0.11), f_IGM_FF=(0.59, 0.11, 0.10), f_CGM_CN=(0.08, 0.07, 0.06), f_halos_CN=(0.15, 0.11, 0.10),
           h_BR=(1.63, 0.47, 250.0), h_ZH=(1.67, 0.83, 196.0),
           ids=dict(CN="arXiv:2409.16952v2", FF="arXiv:2402.00505", MQ="arXiv:2005.13161", ZH="arXiv:2401.17308", BR="arXiv:2107.14281"))
fgal = CEN["f_star_chab"] * 10 ** CEN["offset_dex"] + CEN["f_cold"]; sfgal = CEN["sf_star_chab"] * 10 ** CEN["offset_dex"]
FGAL = {"central (KiDS anchor)": fgal, "-1 sigma": fgal - sfgal, "+1 sigma": fgal + sfgal,
        "Chabrier, no offset": CEN["f_star_chab"] + CEN["f_cold"], "Salpeter midpoint": 0.075 + CEN["f_cold"]}
f_gc = CEN["f_icm"] + CEN["f_groups"]; QLINE = 1 - f_gc
P(f"census: f_gal = {fgal:.4f} +- {sfgal:.4f} (KiDS anchor; Chabrier {FGAL['Chabrier, no offset']:.4f}; Salpeter {FGAL['Salpeter midpoint']:.4f}); "
  f"group + cluster gas {f_gc:.4f}; B2 line Q <= {QLINE:.4f}")
P("  sources (PROVISIONAL): " + ", ".join(f"{k} {v}" for k, v in CEN["ids"].items()))

# ---------------------------------------------------------------- arithmetic inputs from task A
AR = json.loads((HERE / "amw1_arith.json").read_text())
check("task A checks all pass", AR["all_checks_pass"], f"{sum(AR['checks'].values())} of {len(AR['checks'])}")
ARM = json.loads((HERE / "amw1_arith_MUTATE.json").read_text()) if MUT else None
PRIM = "primary_6_14 NFW SHMR-anchored"

def Q(fg, Y, R): return fg * Y / R
def b2(fg, Y, R): return "ALLOWED" if Q(fg, Y, R) <= QLINE else "NOT ALLOWED"
def lab_of(YB, YL, fg, qA):
    """the frozen label rule (section 6) applied to any pairing (used for the reported brackets and M1 on them)."""
    bB, bL = b2(fg, YB, R541), b2(fg, YL, R541); short = qA / (fg / QLINE) < YB
    if bL == "ALLOWED" and bB == "NOT ALLOWED": return "W2 FORM-B-SPECIFIC [ARITHMETIC]"
    if bL == bB: return "W2 SPLITS" if short else "W2 SHARED"
    return "NO VERDICT (census allows form B's need and not LCDM's)"
def evaluate(f, arith, q_A=1.727, fg=fgal, label_only=False):
    A = arith["fits"]["all"]; L = A["lcdm"][PRIM]; B = A["formB"][f"primary_6_14 {f}"]
    YB = B["Y_count"]["60 r_M"]; YL = L["Y"][f]["60 r_M"]; sYL = L.get("Y_err", {}).get(f, {}).get("60 r_M", float("nan"))
    FB, FL, FLp = 1 - R541 / YB, 1 - R541 / YL, 1 - R_PL / YL; sFL = R541 / YL ** 2 * sYL
    d = dict(Y_B=YB, Y_L=YL, sY_L=sYL, Fout_B=FB, Fout_L=FL, Fout_L_planck=FLp, sFout_L=sFL)
    d["dF"] = FB - FL; d["z_dF"] = d["dF"] / sFL if sFL > 0 else float("nan")
    d["size_differs"] = bool(abs(d["dF"]) > max(2 * sFL if sFL == sFL else 0.0, 0.02))
    # B2 (primary): form B AMT1 count vs LCDM primary fit, R = 5.41 both; LCDM at Planck reported
    d["Q_B"], d["Q_L"], d["Q_L_planck"] = Q(fg, YB, R541), Q(fg, YL, R541), Q(fg, YL, R_PL)
    d["B2_B"], d["B2_L"] = b2(fg, YB, R541), b2(fg, YL, R541)
    # delivery (section 5)
    Fbmin = fg / QLINE; d["F_b_min"] = Fbmin; d["q_A"] = q_A; d["Y_del_max"] = q_A / Fbmin; d["Q_A"] = fg * YB / q_A
    d["delivery"] = "SHORT" if d["Y_del_max"] < YB else "MEETS"
    # label (section 6)
    ok = AR["all_checks_pass"] and all(CHK.values())
    if not ok: lab = "NO VERDICT (a known answer failed)"
    elif d["B2_L"] == "ALLOWED" and d["B2_B"] == "NOT ALLOWED": lab = "W2 FORM-B-SPECIFIC [ARITHMETIC]"
    elif d["B2_L"] == d["B2_B"]: lab = "W2 SPLITS" if d["delivery"] == "SHORT" else "W2 SHARED"
    else: lab = "NO VERDICT (census allows form B's need and not LCDM's: outside the frozen set)"
    d["label"] = lab
    if label_only: return d
    # fragility: data-normalized form B and the f_gal brackets
    Ydn = B["Y_dn"]["60 r_M"]; d["Y_B_dn"] = Ydn; d["A_B"] = B["A_B"]; d["sA_B"] = B["sA_B"]
    flips = []
    if b2(fg, Ydn, R541) != d["B2_B"]: flips.append(f"form B data-normalized Y {Ydn:.1f} reads {b2(fg, Ydn, R541)}")
    for nm, fv in FGAL.items():
        for side, Y in (("form B", YB), ("LCDM", YL)):
            if b2(fv, Y, R541) != (d["B2_B"] if side == "form B" else d["B2_L"]): flips.append(f"{side} at f_gal {nm} ({fv:.3f}): Q {Q(fv, Y, R541):.3f}")
    d["fragile"] = flips
    d["Q_brackets"] = {nm: dict(Q_B=Q(fv, YB, R541), Q_L=Q(fv, YL, R541), Q_B_dn=Q(fv, Ydn, R541)) for nm, fv in FGAL.items()}
    d["Q_L_own_R200"] = Q(fg, L["Y"][f]["R200c"], R541); d["Y_L_R200"] = L["Y"][f]["R200c"]
    d["lost_B"], d["lost_L"] = d["Q_B"] - fg, d["Q_L"] - fg
    # reported brackets: the same rule on other pairings (never the label)
    YLs = {k: v for k, v in L["Y"][f].items()}; Ysh = A["lcdm"]["primary_6_14 SHMR Moster13 unfitted"]["Y"][f]
    PAIR = {"(a) both data-normalized, 60 r_M": (Ydn, YL, fg), "(b) both own halo: form B to its end (60 r_M), LCDM to R200c": (YB, YLs["R200c"], fg),
            "(c) primary pairing, f_gal Chabrier without offset": (YB, YL, FGAL["Chabrier, no offset"]),
            "(d) both theory counts: form B AMT1, LCDM Moster13 + DM14 unfitted, 60 r_M": (YB, Ysh["60 r_M"], fg),
            "(e) primary pairing, f_gal -1 sigma": (YB, YL, FGAL["-1 sigma"]), "(f) primary pairing, f_gal +1 sigma": (YB, YL, FGAL["+1 sigma"])}
    d["brackets"] = {k: dict(Y_B=v[0], Y_L=v[1], f_gal=v[2], Q_B=Q(v[2], v[0], R541), Q_L=Q(v[2], v[1], R541), label=lab_of(v[0], v[1], v[2], q_A),
                             label_M1=lab_of(v[0], v[1], v[2], R541)) for k, v in PAIR.items()}
    return d

RES = dict(checks=CHK, census=dict(CEN, f_gal=fgal, sf_gal=sfgal, FGAL=FGAL, f_gc=f_gc, Q_line=QLINE), foot={})
for f in FOOT:
    d = evaluate(f, AR); RES["foot"][f] = d
    A = AR["fits"]
    P(f"\n================ {f}")
    P(f"A. deciding aperture 60 r_M, class all: form B (AMT1 count) Y {d['Y_B']:.2f} -> F_out {d['Fout_B']:.4f}; "
      f"LCDM (NFW fit) Y {d['Y_L']:.2f} +- {d['sY_L']:.2f} -> F_out {d['Fout_L']:.4f} +- {d['sFout_L']:.4f} (Planck R {d['Fout_L_planck']:.4f}); "
      f"difference {d['dF']:+.4f} (z {d['z_dF']:+.1f}){'  [size differs]' if d['size_differs'] else ''}")
    P(f"   form B data-normalized (A_B {d['A_B']:.3f} +- {d['sA_B']:.3f}): Y {d['Y_B_dn']:.1f} -> F_out {1 - R541 / d['Y_B_dn']:.4f}; LCDM own R200c: Y {d['Y_L_R200']:.2f} -> F_out {1 - R541 / d['Y_L_R200']:.4f}")
    for c in ("late", "early"):
        Lc = A[c]["lcdm"][PRIM]; Bc = A[c]["formB"][f"primary_6_14 {f}"]; yl = Lc["Y"][f]["60 r_M"]; syl = Lc.get("Y_err", {}).get(f, {}).get("60 r_M", float("nan"))
        P(f"   {c:5s}: form B count Y {Bc['Y_count']['60 r_M']:.2f} (F_out {1 - R541 / Bc['Y_count']['60 r_M']:.4f}), data-normalized {Bc['Y_dn']['60 r_M']:.1f} (A_B {Bc['A_B']:.3f}); "
          f"LCDM Y {yl:.2f} +- {syl:.2f} (F_out {1 - R541 / yl:.4f}); Q_B {Q(fgal, Bc['Y_count']['60 r_M'], R541):.3f}, Q_L {Q(fgal, yl, R541):.3f}")
    P(f"B2. population closure Q = f_gal Y / R (line {QLINE:.4f}): form B {d['Q_B']:.3f} -> {d['B2_B']}; LCDM {d['Q_L']:.3f} -> {d['B2_L']} "
      f"(Planck R {d['Q_L_planck']:.3f}; at its own R200c {d['Q_L_own_R200']:.3f})")
    for nm, q in d["Q_brackets"].items():
        P(f"     f_gal {nm:22s} {FGAL[nm]:.4f}: Q_B {q['Q_B']:.3f}  Q_L {q['Q_L']:.3f}  Q_B data-normalized {q['Q_B_dn']:.3f}")
    P(f"   lost from the galaxies' regions (Q - f_gal): form B {d['lost_B']:.3f}, LCDM {d['lost_L']:.3f} of all baryons; "
      f"FRB IGM fraction {CEN['f_IGM_CN'][0]} (+{CEN['f_IGM_CN'][1]}/-{CEN['f_IGM_CN'][2]}, CN), {CEN['f_IGM_FF'][0]} (FF)")
    # B1 (AMENDMENT_A1)
    b1 = AR["B1"][f]; g4 = AR["G4"][f]
    P("B1. inside the aperture (need per inventory baryon; GAS1 lines):")
    for lab, o in b1.items():
        P(f"     {lab:8s} x {o['x']:6.1f}: LCDM L3 {o['need_L3_lcdm']:6.2f} | form B L3 {o['need_L3_formB']:6.2f}, L1 {o['need_L1_formB']:7.2f} | "
          f"G1 LCDM {o['G1_lcdm']:.3g}, form B {o['G1_formB_L1']:.3g} | G2 LCDM {o['G2_lcdm']:.3f}, form B L1 {o['G2_formB_L1']:.3f}")
    g3 = {}
    for side, key in (("LCDM", "need_L3_lcdm"), ("form B", "need_L1_formB"), ("form B (L3, reported)", "need_L3_formB")):
        fires = []
        for nm, (hm, sh, rk) in (("ZH", CEN["h_ZH"]), ("BR", CEN["h_BR"])):
            need = b1[f"{int(rk)} kpc"][key]; zz = (need - hm) / sh; fires.append(zz > 2)
            P(f"     G3 {side:22s} vs {nm} at {int(rk)} kpc: need {need:.2f} M_b, measured {hm} +- {sh} M_b, excess {zz:+.1f} sigma -> {'fires' if zz > 2 else 'does not fire'}")
        g3[side] = fires
    g4B = g4["gas to 60 r_M"]["A"] < 0.891
    P(f"     G4 form B: amplitude with the L1 gas to 60 r_M {g4['gas to 60 r_M']['A']:.4f} (unbounded {g4['gas unbounded (GAS1)']['A']:.4f}; no gas {g4['no gas']['A']:.3f}) "
      f"-> {'fires' if g4B else 'does not fire'}; LCDM: NOT APPLICABLE (its halo does not respond to g_bar)")
    def b1v(fires, g4f): return "CLOSED" if (all(fires) or g4f) else ("OPEN" if not any(fires) else "PARTLY OPEN")
    d["B1_L"] = b1v(g3["LCDM"], False); d["B1_B"] = b1v(g3["form B"], g4B)
    n60 = b1["60 r_M"]
    P(f"     B1 verdict: LCDM {d['B1_L']}; form B {d['B1_B']}. Reported: need at 60 r_M / BR's gas at 250 kpc: LCDM {n60['need_L3_lcdm'] / CEN['h_BR'][0]:.2f}, "
      f"form B L1 {n60['need_L1_formB'] / CEN['h_BR'][0]:.1f}")
    P(f"C. delivery: q_A {d['q_A']} (SLR2a A1, largest record value); census F_b,min {d['F_b_min']:.4f} -> Y_del,max {d['Y_del_max']:.1f} against need {d['Y_B']:.2f} "
      f"-> {d['delivery']}; Q needed by (A)'s delivery {d['Q_A']:.2f} (line {QLINE:.4f}); with F_c = 1 (CDM-like) Q {d['Q_B']:.3f}")
    P(f"   other record deliveries: COL1 1.06 -> Q {fgal * d['Y_B'] / 1.06:.2f}; VSH1 1.4 -> {fgal * d['Y_B'] / 1.4:.2f}; K1 bound 1.121 / 1.584 -> "
      f"{fgal * d['Y_B'] / 1.121:.2f} / {fgal * d['Y_B'] / 1.584:.2f}; delivery gap (F_c = 1 needs q = R = 5.41): x{R541 / d['q_A']:.2f} at the most generous record value")
    P("Brackets (the frozen rule on other pairings; reported, never the label):")
    for k, v in d["brackets"].items():
        P(f"     {k}: Y_B {v['Y_B']:.1f}, Y_L {v['Y_L']:.1f}, f_gal {v['f_gal']:.4f}: Q_B {v['Q_B']:.3f}, Q_L {v['Q_L']:.3f} -> {v['label']}")
    qual = (["size differs"] if d["size_differs"] else []) + (["FRAGILE: " + "; ".join(d["fragile"])] if d["fragile"] else [])
    d["qualifiers"] = qual
    P(f"==> LABEL {f}: {d['label']}" + (f"  ({' | '.join(qual)})" if qual else "") + f"; B1 LCDM {d['B1_L']}, form B {d['B1_B']}")
    # LCDM's own grade (reported)
    th = A["all"]["lcdm"][PRIM]["theta"]; te = A["all"]["lcdm"][PRIM].get("theta_err", [float("nan")] * 2)
    iso = A["all"]["data_iso"]
    P(f"LCDM's own grade: (1) raw data at bins 4-6 (isothermal): " + ", ".join(f"x {v['x'][f]:.0f} r_M Y {v['Y_iso']:.0f} +- {v['sY']:.0f}" for v in iso.values())
      + f"; (2) fitted SHMR shift {th[0]:+.3f} +- {te[0]:.3f} dex, concentration factor {th[1]:+.3f} +- {te[1]:.3f} dex vs DM14 (0 = LCDM-calibrated)")

if MUT:
    P("\n================ MUTATE")
    for f in FOOT:
        prim = RES["foot"][f]["label"]
        m1 = evaluate(f, AR, q_A=R541, label_only=True)
        P(f"  M1 {f}: q_A := {R541} -> Y_del,max {m1['Y_del_max']:.1f}, delivery {m1['delivery']} -> {m1['label']} (primary {prim}; expected W2 SHARED) "
          f"-> {'BITES' if (m1['label'] == 'W2 SHARED' and prim != m1['label']) else 'DOES NOT BITE'}")
        RES["foot"][f]["M1"] = m1
        for k, v in RES["foot"][f]["brackets"].items():
            if v["label"] == "W2 SPLITS":
                P(f"     M1 on bracket {k}: {v['label']} -> {v['label_M1']} -> {'BITES' if v['label_M1'] == 'W2 SHARED' else 'DOES NOT BITE'}")
        m2 = evaluate(f, ARM, fg=0.12, label_only=True)
        P(f"  M2 {f}: shear x 0.25 (LCDM refit Y {m2['Y_L']:.2f}), f_gal := 0.12 -> Q_B {m2['Q_B']:.3f} ({m2['B2_B']}), Q_L {m2['Q_L']:.3f} ({m2['B2_L']}) -> {m2['label']} "
          f"(expected W2 FORM-B-SPECIFIC [ARITHMETIC]) -> {'BITES' if (m2['label'] == 'W2 FORM-B-SPECIFIC [ARITHMETIC]' and prim != m2['label']) else 'DOES NOT BITE'}")
        RES["foot"][f]["M2"] = m2
RES["checks"] = CHK
P(f"\nchecks: {sum(CHK.values())} of {len(CHK)} pass. {time.time() - T0:.2f} s.")
P("kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
(HERE / f"{TAG}.json").write_text(json.dumps(RES, indent=1, default=float))
(HERE / f"{TAG}.out").write_text("\n".join(OUT) + "\n")
