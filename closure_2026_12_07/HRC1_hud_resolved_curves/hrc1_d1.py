#!/usr/bin/env python3
"""HRC1 D1 (DEPARTURES.md D1, post-result): same-paper control from the non-UDG dwarfs of Siljeg+2024 (arXiv 2409.18825).
hrc1.py's functions are used unchanged: its source is executed read-only up to its planted-controls section.
  python3 -I -B hrc1_d1.py --power   planted checks from the input columns only -> hrc1_d1_power.out
  python3 -I -B hrc1_d1.py           -> hrc1_d1.out / hrc1_d1.json / hrc1_d1_table.csv
  python3 -I -B hrc1_d1.py --mutate  nu = 1 -> hrc1_d1_MUTATE.out / .json
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, math, csv, json, io, contextlib
import numpy as np
MODE = "power" if "--power" in sys.argv else ("mutate" if "--mutate" in sys.argv else "main")
HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.join(HERE, "hrc1.py"); src = open(HP).read(); src = src[:src.index("# ---------------- planted controls")]
H = {"__file__": HP, "__name__": "hrc1_lib"}
argv0 = sys.argv; sys.argv = [HP] + (["--mutate"] if MODE == "mutate" else [])
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, "hrc1.py", "exec"), H)
sys.argv = argv0
dlaw, s_row, wmean, CORNERS, ROWS, FOOTS, gN_at = H["dlaw"], H["s_row"], H["wmean"], H["CORNERS"], H["ROWS"], H["FOOTS"], H["gN_at"]
TR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

def row(g, i, lo, hi, how, D, R, V, vlo, vhi, lmhi, lms, re, flags):
    return dict(galaxy=g, source="Siljeg+2024", i_deg=i, ei_lo=lo, ei_hi=hi, i_how=how, D_Mpc=D, eD_Mpc=0.15 * D, R_out_kpc=R,
                V_kms=V, eV_lo=vlo, eV_hi=vhi, speed_kind="circular (ADC)", logMHI=lmhi, logMstar=lms, R_d_kpc=re / 1.678, flags=flags)
# Siljeg+2024 tab:HI_par (i, R_out, V_circ), tab:general_properties (D, log M_HI, log M_star), optical table (R_e,r); non-UDG rows with V_circ
CTRL = [row("UGC 5541", 64, 1, 1, "HI morphology", 37, 10.6, 83.9, 6.0, 6.8, 9.24, 8.66, 3.6, "tilt error one side given"),
        row("AHC J220743.8+414343", 53, 15, 9, "HI morphology", 78, 16.6, 76.4, 6.2, 20.4, 9.57, 8.51, 1.9, ""),
        row("AHC J223258.7+393853", 53, 19, 14, "HI morphology", 47, 8.1, 74.7, 13.3, 21.3, 9.04, 8.78, 3.5, ""),
        row("AHC J221800.3+405946", 55, 20, 10, "HI morphology", 50, 8.9, 76.8, 9.4, 24.3, 8.97, 8.59, 1.7, "paper flags V unreliable"),
        row("UGC 12027", 27, 27, 8, "HI morphology", 48, 23.4, 81.6, 6.8, 6.8, 9.42, 9.01, 3.4, "paper flags V unreliable; V upper error not given"),
        row("UGC 8363", 49, 15, 11, "HI morphology", 38, 13.8, 93.6, 10.3, 19.3, 9.41, 8.91, 3.3, "")]
DROPPED = "none (all six non-UDG rows with a tabulated V_circ have every input)"
U7 = [r for r in ROWS if r["source"] == "Siljeg+2024"]; U15 = list(ROWS)
# information rows: AGC 114905 at MP2022 text values (2112.00017): V_circ ~23 (after ADC), i 32 +- 3, radius "about 10 kpc", D 76 (+-5),
# M_HI 9.7e8, M_star 1.3e8, R_d 1.79; speed error not stated -> criteria fallback 10 %. MP2024: outermost radius not stated numerically -> skipped.
INFO = [dict(galaxy="AGC 114905 (MP2022 text)", source="MP2022", i_deg=32, ei_lo=3, ei_hi=3, i_how="HI morphology", D_Mpc=76, eD_Mpc=5,
             R_out_kpc=10.0, V_kms=23.0, eV_lo=2.3, eV_hi=2.3, speed_kind="circular (ADC), text value", logMHI=math.log10(9.7e8),
             logMstar=math.log10(1.3e8), R_d_kpc=1.79, flags="text values; speed error fallback 10 %")]

def corner_E_s(rows, ft, s):
    w = 1 / np.asarray(s) ** 2; best = 0.0
    for c, kw in CORNERS.items():
        if c == "central": continue
        kk = dict(kw); e = kk.pop("e", 0.01)
        sh = [dlaw(r, ft, 1.0, r["R_out_kpc"], e=e, **kk)[0] - dlaw(r, ft, 1.0, r["R_out_kpc"])[0] for r in rows]
        best = max(best, abs(float(np.sum(w * np.array(sh)) / np.sum(w))))
    return best

def stat(rows, ft, d=None):
    s = np.array([s_row(r, ft)[0] for r in rows])
    if d is None: d = np.array([dlaw(r, ft, r["V_kms"], r["R_out_kpc"])[0] for r in rows])
    M, Er = wmean(d, s); Es = corner_E_s(rows, ft, s)
    return dict(n=len(rows), M=M, E_r=Er, E_s=Es, E=math.sqrt(Er ** 2 + Es ** 2)), s

def ctrl_word(c):
    if c["n"] < 5: return "NOT EVALUABLE (n_ctrl < 5)"
    if abs(c["M"]) <= 0.15: return "CONTROLS ON THE LAW"
    if c["M"] <= -0.15 and c["M"] + 2 * c["E"] < -0.05: return "CONTROLS LOW TOO"
    return "MIXED"

def diff_word(cw, d, ed):
    if cw.startswith("NOT EVALUABLE"): return "NOT EVALUABLE"
    return "SAME METHOD, DIFFERENT MISS" if (abs(d) > 0.15 and abs(d) >= 2 * ed) else "NO DIFFERENCE DETECTED"

lgN = lambda r: math.log10(gN_at(r, r["R_out_kpc"]))
lo7, hi7 = min(lgN(r) for r in U7), max(lgN(r) for r in U7)
CR = [r for r in CTRL if lo7 <= lgN(r) <= hi7]
P(f"HRC1 D1 {MODE} | n_ctrl {len(CTRL)} (without paper-flagged unreliable: {sum('unreliable' not in r['flags'] for r in CTRL)}) | "
  f"range-matched to the seven's log g_N [{lo7:.2f}, {hi7:.2f}]: {len(CR)} | dropped: {DROPPED}")

# ---------------- planted checks (input columns only) ----------------
CHK = {}
for ft in FOOTS:
    rng = np.random.default_rng(20261208)
    cu, su = stat(U7, ft, d=np.zeros(len(U7))); cc, sc = stat(CTRL, ft, d=np.zeros(len(CTRL)))
    ok_i, ok_ii = 0, 0
    for _ in range(1000):
        nu_, nc_ = rng.normal(0, su), rng.normal(0, sc)
        for planted in (0.0, -0.30):
            du = planted + nu_; Mu, Eru = wmean(du, su); Mc, Erc = wmean(nc_, sc)
            Eu = math.sqrt(Eru ** 2 + cu["E_s"] ** 2); Ec = math.sqrt(Erc ** 2 + cc["E_s"] ** 2)
            cw = ctrl_word(dict(n=len(CTRL), M=Mc, E=Ec)); w = diff_word(cw, Mu - Mc, math.sqrt(Eu ** 2 + Ec ** 2))
            if planted == 0.0: ok_i += (w == "NO DIFFERENCE DETECTED")
            else: ok_ii += (w == "SAME METHOD, DIFFERENT MISS")
    CHK[ft] = dict(on_law_no_difference=ok_i / 1000, power_minus030=ok_ii / 1000)
    P(f"[{ft}] s_row controls: " + ", ".join(f"{x:.3f}" for x in sc) + f" | E_s ctrl {cc['E_s']:.3f}, E_s U7 {cu['E_s']:.3f}")
    P(f"[{ft}] planted (i) both on law -> NO DIFFERENCE DETECTED {ok_i / 1000:.3f} ({'PASS' if ok_i >= 950 else 'FAIL'}); "
      f"(ii) -0.30 on the seven -> detected {ok_ii / 1000:.3f} (power; {'LOW POWER' if ok_ii < 500 else 'adequate'})")
if MODE == "power":
    open(os.path.join(HERE, "hrc1_d1_power.out"), "w").write("\n".join(OUT) + "\n" + TR + "\n"); sys.exit(0)

# ---------------- the read ----------------
RES = dict(lane="HRC1 D1", mode=MODE, checks=CHK, footings={}, n_ctrl=len(CTRL), range=[lo7, hi7])
table = []
for ft in FOOTS:
    o = {}
    sets = dict(all=CTRL, range_matched=CR, no_unreliable=[r for r in CTRL if "unreliable" not in r["flags"]])
    cu, _ = stat(U7, ft); c15, _ = stat(U15, ft)
    for key, rows in sets.items():
        c, _ = stat(rows, ft) if rows else (dict(n=0, M=float("nan"), E=float("nan"), E_r=0, E_s=0), None)
        cw = ctrl_word(c); d = cu["M"] - c["M"]; ed = math.sqrt(cu["E"] ** 2 + c["E"] ** 2)
        dw = diff_word(cw, d, ed)
        if dw == "NO DIFFERENCE DETECTED" and CHK[ft]["power_minus030"] < 0.5: dw += " (LOW POWER)"
        if CHK[ft]["on_law_no_difference"] < 0.95 and not dw.startswith("NOT"): dw = "NOT EVALUABLE (planted check i failed)"
        # bare Newtonian baryons
        sN = [s_row(r, ft)[0] for r in rows]; dN = [dlaw(r, ft, r["V_kms"], r["R_out_kpc"])[1] for r in rows]
        sU = [s_row(r, ft)[0] for r in U7]; dU = [dlaw(r, ft, r["V_kms"], r["R_out_kpc"])[1] for r in U7]
        MN, EN = wmean(dN, sN); MUN, EUN = wmean(dU, sU)
        o[key] = dict(ctrl=c, ctrl_word=cw, U7=cu, d=d, e_d=ed, diff_word=dw, d15=c15["M"] - c["M"], e_d15=math.sqrt(c15["E"] ** 2 + c["E"] ** 2),
                      newton=dict(M_ctrl=MN, E_ctrl=EN, M_U7=MUN, E_U7=EUN, d=MUN - MN, e_d=math.sqrt(EUN ** 2 + EN ** 2)))
    for r in INFO:
        o.setdefault("info", []).append(dict(galaxy=r["galaxy"], Delta=dlaw(r, ft, r["V_kms"], r["R_out_kpc"])[0],
                                             Delta_N=dlaw(r, ft, r["V_kms"], r["R_out_kpc"])[1], s_row=s_row(r, ft)[0]))
    RES["footings"][ft] = o
    a = o["all"]
    P(f"\n[{ft}] D1 CONTROL WORD: {a['ctrl_word']} | DIFFERENCE WORD: {a['diff_word']}")
    for key in ("all", "range_matched", "no_unreliable"):
        x = o[key]; c = x["ctrl"]; N = x["newton"]
        P(f"  {key:14s} n_ctrl {c['n']}  M_ctrl {c['M']:+.3f} +- {c['E']:.3f} [{x['ctrl_word']}]  U7 {x['U7']['M']:+.3f} +- {x['U7']['E']:.3f}  "
          f"d {x['d']:+.3f} +- {x['e_d']:.3f} [{x['diff_word']}]  (all 15 - ctrl {x['d15']:+.3f} +- {x['e_d15']:.3f})")
        P(f"  {'':14s} vs Newton baryons: ctrl {N['M_ctrl']:+.3f} +- {N['E_ctrl']:.3f}, U7 {N['M_U7']:+.3f} +- {N['E_U7']:.3f}, d {N['d']:+.3f} +- {N['e_d']:.3f}")
    for x in o["info"]: P(f"  information: {x['galaxy']}: Delta {x['Delta']:+.3f}, Delta_N {x['Delta_N']:+.3f}, s_row {x['s_row']:.3f}")
    P("  information: AGC 114905 (MP2024 text): skipped, the outermost ring radius is not stated numerically (five rings 6 arcsec apart; flat V_rot about 25 km/s)")
for k, r in enumerate(CTRL):
    t = dict(galaxy=r["galaxy"], i_deg=r["i_deg"], R_out_kpc=r["R_out_kpc"], V_kms=r["V_kms"], log_gN=round(lgN(r), 3),
             range_matched=r in CR, flags=r["flags"])
    for ft in FOOTS:
        d, dn = dlaw(r, ft, r["V_kms"], r["R_out_kpc"]); t[f"Delta_{ft}"] = round(d, 3); t[f"Delta_N_{ft}"] = round(dn, 3)
    t["s_row_canonical"] = round(s_row(r, "canonical")[0], 3); table.append(t)
    P(f"  ctrl {t['galaxy']:22s} i {t['i_deg']:3d} R {t['R_out_kpc']:5.1f} V {t['V_kms']:5.1f} log gN {t['log_gN']:+.2f}  Delta {t['Delta_canonical']:+.3f} / {t['Delta_alt']:+.3f}  "
      f"Delta_N {t['Delta_N_canonical']:+.3f}  s {t['s_row_canonical']:.3f}  {'in range' if t['range_matched'] else 'out of range'}  {t['flags']}")
RES["table"] = table
suf = "_MUTATE" if MODE == "mutate" else ""
json.dump(RES, open(os.path.join(HERE, f"hrc1_d1{suf}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"hrc1_d1{suf}.out"), "w").write("\n".join(OUT) + "\n" + TR + "\n")
if MODE == "main":
    with open(os.path.join(HERE, "hrc1_d1_table.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(table[0].keys())); w.writeheader(); w.writerows(table); f.write("# " + TR + "\n")
