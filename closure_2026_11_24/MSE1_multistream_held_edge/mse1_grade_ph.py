#!/usr/bin/env python3
"""MSE1 POST HOC grading of the A1 runs (mse1_shellsPH_*), same frozen word rules. MSE1 grading (FROZEN_CRITERIA.md sections 3-4). Reads mse1_shells_<GROUP>.json and mse1_numbers.json.
Usage: python3 -I -B mse1_grade.py OUT.json > mse1_grade.out
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
FOSC_MAX = {"canonical": 0.58, "alt": 0.57}
HRE2_ETA005 = {"canonical|2|9.4": 22.337596437640933, "canonical|2|11.5": 9.826939182192937, "alt|2|9.4": 24.383117941979684, "alt|2|11.5": 10.422045643117594}
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def load(g):
    p = os.path.join(HERE, f"mse1_shellsPH_{g}.json")
    return json.load(open(p))["rows"] if os.path.exists(p) else []
def key(o): return f"{o['footing']}|{o['k']}|{o['logMb']}"
num = {key(r): r for r in json.load(open(os.path.join(HERE, "mse1_numbers.json")))["rows"]}

def word(o):
    S = o["samples"]; win = [s for s in S if s["t_Gyr"] >= 1.0 - 1e-9]
    info = dict(cell=key(o), t_se_Gyr=o["t_se_Gyr"], t_end_Gyr=o["t_end_Gyr"], Pi_sup=o["Pi_sup"], drift=o["drift"],
                max_Re_Rk=max(s["Re"] / s["Rk"] for s in S) if S else None, min_Re_Rk=min(s["Re"] / s["Rk"] for s in S) if S else None,
                Dk_end=S[-1]["Dk"] if S else None, Dg_end=S[-1]["Dg"] if S else None, fosc_end=S[-1]["fosc"] if S else None,
                n_conv=o["ledger"]["n_conv"], n_apo=o["ledger"]["n_apo"], n_miss=o["ledger"]["n_miss"], mom_err=o["ledger"]["mom_err"],
                KE_lost=o["ledger"]["KE_lost"], KE_del=o["ledger"]["KE_del"], P_del=o["ledger"]["P_del"], t_end_u=o["t_end"], steps=o["steps"], capped=o["capped"])
    if o["drift"] > 1e-3 or (o["capped"] and o["t_se"] is None):
        info["word"] = "NOT EVALUABLE"; return info
    if o["t_se"] is not None or not win:
        info["word"] = "DOES NOT BALANCE"; return info
    q = np.array([s["Re"] / s["Rk"] for s in win]); mq = float(q.mean()); var = float((q.max() - q.min()) / mq)
    info.update(win_mean_Re_Rk=mq, win_var=var, win_Dg=float(np.mean([s["Dg"] for s in win])), win_fosc=float(np.mean([s["fosc"] for s in win])),
                fosc_w0=win[0]["fosc"], fosc_w1=win[-1]["fosc"])
    held = 0.8 <= mq <= 1.25 and var <= 0.2
    if not held:
        info["word"] = "EDGE RUNS OUT (OVERSUPPLIED)" if mq > 1.25 else "DOES NOT BALANCE"; return info
    e_ok = info["win_fosc"] <= FOSC_MAX[o["footing"]] and win[-1]["fosc"] <= 1.2 * win[0]["fosc"] + 0.02
    l_ok = info["win_Dg"] <= 0.054 and 0.794 <= S[-1]["Dk"] <= 1.26
    info["word"] = ("STATIONARY MULTI-STREAM EDGE EXISTS" if (e_ok and l_ok) else
                    "MOMENTUM BALANCES BUT ENERGY NEEDS AN OUTLET" if not e_ok else "MOMENTUM BALANCES, OFF THE LAW")
    return info

def foot_word(infos, need):
    ws = [i["word"] for i in infos]
    for w_ in set(ws):
        if ws.count(w_) >= need: return w_
    return "MIXED (" + ", ".join(f"{w_} x{ws.count(w_)}" for w_ in sorted(set(ws))) + ")"
def rng(vals, f="{:.3g}"):
    v = [x for x in vals if x is not None]
    return (f.format(min(v)) + "-" + f.format(max(v))) if v else "n/a"

res = {"groups": {}, "known_answers": {}, "mutate": {}}
sha = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
P(f"MSE1 grade; criteria {sha}. kappa = 1/2 FITTED; not theory closed.")
W = {}
for g in ("M", "T", "MI", "MD", "MF", "TG", "TH", "TR", "KA0", "KAS"):
    rows = load(g)
    if not rows: P(f"{g}: no output"); continue
    infos = [word(o) for o in rows]; W[g] = {i["cell"]: i for i in infos}
    res["groups"][g] = {}
    for fo in ("canonical", "alt"):
        ii = [i for i in infos if i["cell"].startswith(fo)]
        need = 5 if len(ii) == 6 else len(ii)
        fw = foot_word(ii, need); res["groups"][g][fo] = dict(word=fw, cells=ii)
        P(f"{g:4s} {fo:9s}: {fw} | t_se {rng([i['t_se_Gyr'] for i in ii])} Gyr | Pi_sup {rng([i['Pi_sup'] for i in ii])} | max R_e/R_k {rng([i['max_Re_Rk'] for i in ii])} "
          f"| D_k end {rng([i['Dk_end'] for i in ii])} | D_g end {rng([i['Dg_end'] for i in ii])} | f_osc end {rng([i['fosc_end'] for i in ii])} | drift max {rng([i['drift'] for i in ii], '{:.1e}')} "
          f"| conv {rng([i['n_conv'] for i in ii], '{:d}')} apo {rng([i['n_apo'] for i in ii], '{:d}')} miss {rng([i['n_miss'] for i in ii], '{:d}')}")
        for i in ii:
            extra = f" win R_e/R_k {i['win_mean_Re_Rk']:.3f} var {i['win_var']:.3f} D_g {i['win_Dg']:.3f} f_osc {i['win_fosc']:.3f} ({i['fosc_w0']:.3f}->{i['fosc_w1']:.3f})" if "win_mean_Re_Rk" in i else ""
            P(f"     {i['cell']:18s} {i['word']:45s} t_se {i['t_se_Gyr']} Pi_sup {i['Pi_sup']} D_k {i['Dk_end']:.3f}{extra}")
# known answers
ka = res["known_answers"]
if "KA0" in W:
    ws = [i["word"] for i in W["KA0"].values()]
    cmp_ = {c: (W["KA0"][c]["t_se_Gyr"], HRE2_ETA005[c]) for c in HRE2_ETA005 if c in W["KA0"]}
    rel = {}
    for c in cmp_:
        o = [x for x in load("KA0") if key(x) == c][0]
        rel[c] = abs(o["t_se"] / HRE2_ETA005[c] - 1) if o["t_se"] else None
    ka["KA0"] = dict(n_not_balance=ws.count("DOES NOT BALANCE"), n=len(ws), t_se_rel_vs_HRE2=rel,
                     PASS=ws.count("DOES NOT BALANCE") == len(ws) and all(v is not None and v <= 0.10 for v in rel.values()))
    P("KA0 (no streams -> HRE2 collapse):", ka["KA0"])
if "KAS" in W:
    devs = [o["KA_S_maxdev"] for o in load("KAS")]
    ka["KAS"] = dict(maxdev=max(devs), PASS=all(d <= 1e-3 for d in devs) and len(devs) == 12); P("KAS (edge force off -> static law):", ka["KAS"])
errs = [i["mom_err"] for g in ("M", "T", "MI", "MF", "TG", "TH", "TR", "MD") if g in W for i in W[g].values()]
ka["KA_L"] = dict(max_mom_err=max(errs) if errs else None, PASS=bool(errs) and max(errs) <= 1e-12); P("KA-L momentum ledger:", ka["KA_L"])
if "MD" in W:
    md = [i for i in W["MD"].values()]; ka["KA_L_MD"] = dict(Pi_sup=[i["Pi_sup"] for i in md], P_del=[i["P_del"] for i in md]); P("KA-L (MD): delivered 0, deleted", ka["KA_L_MD"])
dr = {g: max(i["drift"] for i in W[g].values()) for g in W}
ka["KA_E"] = dict(max_drift=dr, PASS=all(v <= 1e-3 for g, v in dr.items() if g != "KAS")); P("KA-E energy drift max per group:", ka["KA_E"])
if "TR" in W and "T" in W:
    same = {c: (W["TR"][c]["word"], W["T"][c]["word"]) for c in W["TR"]}
    ka["KA_R"] = dict(pairs=same, PASS=all(a == b for a, b in same.values())); P("KA-R (TR vs T):", ka["KA_R"])
# MUTATE (on T, k 2 cells)
if "T" in W:
    for fo in ("canonical", "alt"):
        tk2 = {c: i for c, i in W["T"].items() if c.startswith(fo + "|2|")}
        t_bal = all(i["word"] not in ("DOES NOT BALANCE", "NOT EVALUABLE") for i in tk2.values())
        for g in ("MI", "MD", "MF"):
            if g not in W: continue
            mm = {c: i for c, i in W[g].items() if c.startswith(fo + "|2|")}
            if t_bal:
                bite = all(i["word"] == "DOES NOT BALANCE" for i in mm.values()); how = "word flips to DOES NOT BALANCE"
            else:
                def moved(c, i):
                    ps, pt = i["Pi_sup"] or 0.0, tk2[c]["Pi_sup"] or 0.0
                    ok = (ps <= 0) if g == "MI" else (abs(ps) <= 1e-12) if g == "MD" else (ps <= 0.2 * pt)
                    te, tt = i["t_se_Gyr"], tk2[c]["t_se_Gyr"]
                    tok = (te is not None) and (tt is None or te <= 1.05 * tt)
                    return ok and tok
                bite = all(moved(c, i) for c, i in mm.items()); how = "Pi_sup moves as required and t_se not later (T itself does not balance)"
            res["mutate"][f"{g}|{fo}"] = dict(BITES=bite, rule=how, words=[i["word"] for i in mm.values()], Pi_sup=[i["Pi_sup"] for i in mm.values()],
                                             t_se=[i["t_se_Gyr"] for i in mm.values()], T_t_se=[tk2[c]["t_se_Gyr"] for c in mm], T_Pi=[tk2[c]["Pi_sup"] for c in mm])
            P(f"MUTATE {g} {fo}: {'BITES' if bite else 'DOES NOT BITE'} ({how}); words {[i['word'] for i in mm.values()]}; Pi_sup {[round(i['Pi_sup'] or 0, 4) for i in mm.values()]} vs T {[round(tk2[c]['Pi_sup'] or 0, 4) for c in mm]}; t_se {[i['t_se_Gyr'] for i in mm.values()]} vs T {[tk2[c]['t_se_Gyr'] for c in mm]}")
# TG outlet demand vs analytic P_out
if "TG" in W:
    for c, i in W["TG"].items():
        n = num[c]; rate = i["KE_lost"] / i["t_end_u"] if i["t_end_u"] > 0 else None
        P(f"TG outlet demand {c}: KE lost {i['KE_lost']:.3f} M_b v_f^2 over {i['t_end_Gyr']:.3f} Gyr = {rate:.3f} per t_unit vs analytic F_T v_k/2 = {n['P_out']:.3f} (ratio {rate / n['P_out']:.2f})")
        i["outlet_rate_over_Pout"] = rate / n["P_out"]
json.dump(dict(criteria_sha256=sha, result=res, W=W, log=LOG), open(sys.argv[1], "w"), indent=1, default=float)
