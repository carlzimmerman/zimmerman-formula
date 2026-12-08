"""SLT1 A1 grade: rows (i) cores and (ii) diffuse media from SLT1_A1_SOURCES.md; writes slt1_a1_grade.out/json,
SLT1_A1.lean, SLT1_A1_MUTATE.lean.   python3 -I -B slt1_a1_grade.py
kappa = 1/2, 5.41, n and T* FITTED. Information only. Changes no gate word. Adopts nothing."""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "slt1_a1.py")).read().split('RES = {"mode"')[0]
NS = {"__file__": os.path.join(HERE, "slt1_a1.py"), "__name__": "lib"}; sys.argv = ["slt1_a1.py"]; exec(src, NS)
core_max, c2_of_H, cs, rho_of, tg, tff, W_Q, A0, GEXT, G, YR, MH = (NS[k] for k in ("core_max", "c2_of_H", "cs", "rho_of", "tg", "tff", "W_Q", "A0", "GEXT", "G", "YR", "MH"))
W = {f: W_Q(GEXT, A0[f]) for f in A0}
import numpy as np
_H = NS["H_conc"]((0.5, 0.1, 0.05), 0.4, 1e-17, prolate=True); _m2 = 0.25 + (0.1 / 0.4) ** 2 + (0.05 / 0.4) ** 2
KPRO = abs(np.trace(_H) / (4 * math.pi * G * 1e-17 / (1 + _m2)) - 1)
assert KPRO < 1e-8, KPRO
OUT = []; RES = {}
def P(s=""): print(s); OUT.append(s)
P(f"  [PASS] K2-prolate: tr H = 4 pi G rho on the concentrated prolate core, rel {KPRO:.1e}")
def thermal(T, m_amu): return math.sqrt(1.380649e-23 * T / (m_amu * 1.6605e-27))
# (i) population rows: name, p, T, sigma_NT (m/s), n (mean), lifetime (yr), corner (p, T, sigma, lifetime) from quoted spreads
CORES = [
 ("P1 Perseus starless (Foster+09 kinematics; Jones+01 / Tassis 07 p; Enoch+08 lifetime)", 0.5, 10.55, 114, 2e4, 4.5e5, (0.4, 9.99, 97, 9.0e5), False),
 ("P2 Taurus L1495-B218 starless leaves (Seo+15: PROLATE q 0.40 +- 0.11, median T 9.63, median sigma_NT 0.091, n ~1.5e5 estimate; Onishi Taurus lifetime ~4e5 at 1e5 via JWT07)", 0.40, 9.63, 91, 1.5e5, 4e5, (0.29, 9.26, 73, 8e5), True),
 ("P3 Aquila (Konyves+15 lifetime ~1 Myr; Perseus kinematics; Tassis 07 p)", 0.5, 10.55, 114, 1e4, 1.0e6, (0.4, 9.99, 97, 1.4e6), False),
]
INFO = ("I2 (information; fails the frozen comparability rule): Taurus Seo+15 kinematics paired with Lee & Myers optical cores' lifetime at 7e3, oblate p 0.5", 0.5, 9.63, 91, 7e3, 7e5, (0.4, 9.26, 73, 1.6e6), False)
def core_row(f, p, T, s, n, life, pro=False):
    (c2, at), _ = core_max(p, n, W[f], prolate=pro); a2 = cs(T) ** 2 + s * s; t = tg(c2, a2)
    return dict(cstar_kms=math.copysign(math.sqrt(abs(c2)), c2) / 1e3, margin_kms2=(a2 - c2) / 1e6, tg_yr=t,
                unstable=bool(c2 > a2 and t < tff(rho_of(n)) / YR), life=life, life_over_3tg=(life / (3 * t) if t < math.inf else 0.0),
                at=at)
LEAN = {}
for f in ("canonical", "alt"):
    P(f"== (i) cores, {f} (graded row C: concentrated oblate core) ==")
    rows = []; contra = False; corner_hit = []
    for nm, p, T, s, n, life, cor, pro in CORES:
        r = core_row(f, p, T, s, n, life, pro); rc = core_row(f, cor[0], cor[1], cor[2], n, cor[3], pro)
        r["contradicts"] = bool(r["unstable"] and life > 3 * r["tg_yr"]); contra |= r["contradicts"]
        r["corner"] = dict(p=cor[0], T=cor[1], sigma=cor[2] / 1e3, life=cor[3], **{k: rc[k] for k in ("cstar_kms", "margin_kms2", "tg_yr", "unstable", "life_over_3tg")})
        r["corner_hits"] = bool(rc["unstable"] and cor[3] > 3 * rc["tg_yr"])
        if r["corner_hits"]: corner_hit.append(nm.split()[0])
        r["name"] = nm; rows.append(r)
        P(f"  {nm}\n    median: c* {r['cstar_kms']:.3f} km/s, margin {r['margin_kms2']:+.4f} (km/s)^2, t_g {r['tg_yr']:.3g} yr, lifetime {life:.2g} -> {'UNSTABLE' if r['unstable'] else 'stable'}; contradicts {r['contradicts']}"
          f"\n    corner p {cor[0]} T {cor[1]} sigma {cor[2] / 1e3} life {cor[3]:.2g}: c* {rc['cstar_kms']:.3f}, margin {rc['margin_kms2']:+.4f}, t_g {rc['tg_yr']:.3g}, life/3t_g {rc['life_over_3tg']:.2f} -> hits {r['corner_hits']}")
        LEAN.setdefault(f, []).append((int(round(r["margin_kms2"] * 1e6)), int(r["unstable"]), int(life), int(min(3 * r["tg_yr"], 1e12))))
    nm, p, T, s_, n, life, cor, pro = INFO; ri = core_row(f, p, T, s_, n, life); rci = core_row(f, cor[0], cor[1], cor[2], n, cor[3])
    P(f"  {nm}\n    median: c* {ri['cstar_kms']:.3f}, margin {ri['margin_kms2']:+.4f}, t_g {ri['tg_yr']:.3g}, life/3t_g {ri['life_over_3tg']:.2f}; corner margin {rci['margin_kms2']:+.4f}, life/3t_g {rci['life_over_3tg']:.2f} (NOT GRADED)")
    RES.setdefault("info_I2", {})[f] = dict(median=ri, corner=rci)
    w = "CORES CONTRADICT" if contra else ("CANNOT BE DECIDED WITH DATA IN HAND" if corner_hit else "CORES DO NOT CONTRADICT")
    P(f"  WORD (i) {f}: {w}" + (f"  (corner reaches the line in {corner_hit})" if corner_hit and not contra else ""))
    RES[f] = dict(cores=rows, word_i=w)
# (ii) diffuse media: name, n_H2 (or n_H), mu, T, sigma_NT, geometry (2 sheet, 1 open, 0 not), age (yr), age measured
DIFF = [
 ("H1 HINSA clouds, average (Li & Goldsmith 03; C18O nonthermal FWHM 0.64)", 2.5e3, 2.33, 10, 640 / 2.355, 1, 3.2e6, True),
 ("H2 L1544 envelope (Goldsmith & Li 05; 13CO/C18O FWHM 0.5 total; n 4.3e3 L&G03)", 4.3e3, 2.33, 10, math.sqrt((500 / 2.355) ** 2 - thermal(10, 30) ** 2), 1, 10 ** 6.5, True),
 ("C1 CNM sheets (Heiles & Troland 03: T 48, Mach ~3, n_H 56)", 56 * 1.4 / 2.8, 1.27, 48, 3 * cs(48, 1.27), 2, None, False),
]
for f in ("canonical", "alt"):
    P(f"== (ii) diffuse media, {f} ==")
    rows = []; contra = False; one_open = []
    for nm, n, mu, T, s, geo, age, meas in DIFF:
        rho = rho_of(n); c2s, _ = c2_of_H([4 * math.pi * G * rho, 0, 0], W[f])
        (c2c, _), _ = core_max(0.5, n, W[f])
        a2 = cs(T, mu) ** 2 + s * s; ts = tg(c2s, a2)
        un_s = bool(c2s > a2 and ts < tff(rho) / YR)
        contr = geo == 2 and un_s and meas and age is not None and age > 3 * ts
        opens = (["geometry"] if geo == 1 else []) + ([] if meas else ["age"])
        failed = geo == 0 or not un_s
        if not failed and len(opens) == 1 and not contr: one_open.append((nm.split()[0], opens[0]))
        contra |= contr
        r = dict(name=nm, cstar_sheet_kms=math.sqrt(max(c2s, 0)) / 1e3, cstar_core_p05_kms=math.copysign(math.sqrt(abs(c2c)), c2c) / 1e3, sigma_NT_kms=s / 1e3,
                 margin_sheet_kms2=(a2 - c2s) / 1e6, margin_core_kms2=(a2 - c2c) / 1e6, tg_sheet_yr=ts, unstable_as_sheet=un_s, age=age, age_measured=meas,
                 age_over_3tg=(age / (3 * ts) if (age and ts < math.inf) else None), contradicts=contr, open=opens)
        rows.append(r)
        P(f"  {nm}: sigma_NT {s / 1e3:.3f}; as sheet c* {r['cstar_sheet_kms']:.3f}, margin {r['margin_sheet_kms2']:+.4f}, t_g {ts:.3g} yr "
          f"({'UNSTABLE' if un_s else 'stable'}); as p 0.5 core c* {r['cstar_core_p05_kms']:+.3f}, margin {r['margin_core_kms2']:+.4f}; age {age} ({'MEASURED' if meas else 'none'}); "
          f"age/3t_g {r['age_over_3tg']}; open {opens}")
        LEAN.setdefault(f + "_ii", []).append((int(round(r["margin_sheet_kms2"] * 1e6)), geo, int(un_s), int(meas), int(age or 0), int(min(3 * ts, 1e12))))
    w = "DIFFUSE MEDIA CONTRADICT" if contra else ("CANNOT BE DECIDED WITH DATA IN HAND" if one_open else "DIFFUSE MEDIA DO NOT CONTRADICT")
    P(f"  WORD (ii) {f}: {w} {one_open if one_open else ''}")
    RES[f].update(diffuse=rows, word_ii=w)
A = json.load(open(os.path.join(HERE, "slt1_a1.json")))
json.dump(RES, open(os.path.join(HERE, "slt1_a1_grade.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "slt1_a1_grade.out"), "w").write("\n".join(OUT) + "\n")
# Lean
def nn(x): return int(round(x * 1000))
body = """-- SLT1 A1 (written by slt1_a1_grade.py). Core row = (margin (m/s)^2, unstable, lifetime yr, ceil(3 t_g) yr capped 1e12).
-- Diffuse row = (sheet margin (m/s)^2, geometry 0/1/2, unstable as sheet, age measured, age yr, 3 t_g yr capped 1e12).
-- EOS row = n_H2 x 1000 for (lower spinodal, upper spinodal, n2) of the 10 K sheet; and (n1, lower, upper, n2) for uniform p 0.5.
-- kappa = 1/2, 5.41, n and T* FITTED. Information only. Changes no gate word. Adopts nothing.
def coreContra (p : Int × Nat × Nat × Nat) : Bool := decide (p.1 < 0) && decide (p.2.1 = 1) && decide (p.2.2.2 < p.2.2.1)
def diffContra (p : Int × Nat × Nat × Nat × Nat × Nat) : Bool :=
  decide (p.1 < 0) && decide (p.2.1 = 2) && decide (p.2.2.1 = 1) && decide (p.2.2.2.1 = 1) && decide (p.2.2.2.2.2 < p.2.2.2.2.1)
"""
thm = ""
for f in ("canonical", "alt"):
    F = f.capitalize()
    body += f"def cores{F} : List (Int × Nat × Nat × Nat) := [" + ", ".join(f"({a}, {b}, {c}, {d})" for a, b, c, d in LEAN[f]) + "]\n"
    body += f"def diff{F} : List (Int × Nat × Nat × Nat × Nat × Nat) := [" + ", ".join(f"({a}, {b}, {c}, {d}, {e}, {g})" for a, b, c, d, e, g in LEAN[f + "_ii"]) + "]\n"
    thm += f"theorem cores_no_contra_{f} : cores{F}.all (fun p => !coreContra p) = {'true' if RES[f]['word_i'] != 'CORES CONTRADICT' else 'false'} := by decide\n"
    thm += f"theorem diff_no_contra_{f} : diff{F}.all (fun p => !diffContra p) = {'true' if RES[f]['word_ii'] != 'DIFFUSE MEDIA CONTRADICT' else 'false'} := by decide\n"
    e = A["eos"][f"{f}|sheet"]; u = A["eos"][f"{f}|uniform p 0.5"]
    body += f"def eosSheet{F} : Nat × Nat × Nat := ({nn(e['spinodal_nH2'][0])}, {nn(e['spinodal_nH2'][-1])}, {nn(e['n2_nH2'])})\n"
    body += f"def eosCore{F} : Nat × Nat × Nat × Nat := ({nn(u['n1_nH2'])}, {nn(u['spinodal_nH2'][0])}, {nn(u['spinodal_nH2'][-1])}, {nn(u['n2_nH2'])})\n"
    thm += f"theorem eos_sheet_order_{f} : eosSheet{F}.1 < eosSheet{F}.2.1 ∧ eosSheet{F}.2.1 < eosSheet{F}.2.2 := by decide\n"
    thm += f"theorem eos_core_order_{f} : eosCore{F}.1 < eosCore{F}.2.1 ∧ eosCore{F}.2.1 < eosCore{F}.2.2.1 ∧ eosCore{F}.2.2.1 < eosCore{F}.2.2.2 := by decide\n"
open(os.path.join(HERE, "SLT1_A1.lean"), "w").write(body + thm)
open(os.path.join(HERE, "SLT1_A1_MUTATE.lean"), "w").write(body + "-- PLANTED FALSE: the canonical core n2 claimed below its upper spinodal. Must not compile.\n"
     "theorem planted : eosCoreCanonical.2.2.2 < eosCoreCanonical.2.2.1 := by decide\n")
