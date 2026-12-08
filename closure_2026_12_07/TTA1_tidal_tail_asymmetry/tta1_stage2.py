"""TTA1 stage 2 -- grade published Gaia tail counts against stage 1's N / U / B predictions.  Criteria FROZEN_CRITERIA.md.

Inputs: TTA1_INPUTS.md (counts typed here from its tables; the script re-reads the markdown table and asserts equality).
Reads tta1_stage1.json (or tta1_stage1_MUTATE.json is never used here: M2 is the grader's own MUTATE).
Run:  python3 -I -B tta1_stage2.py            -> tta1_stage2.out / .json  (exit 0 if gates and M2 pass)
kappa = 1/2 and 5.41 FITTED; footings never pooled; L* = 25 pc stays ADOPTED; adopts nothing.
"""
import os, sys, json, math
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


MUT = "--mutate" in sys.argv; A1 = "--a1" in sys.argv   # A1 (POST HOC): grade despite stage 1's K3 failure
TAG = ("_A1" if A1 else "") + ("_MUTATE" if MUT else "")
S1 = json.load(open(os.path.join(HERE, "tta1_stage1.json")))
if not S1["gates_ok"] and not A1:   # D11
    P("  stage 1 gates failed: stage 2 word NOT EVALUABLE"); open(os.path.join(HERE, f"tta1_stage2{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1)

# primary counts (P23 Table 1) and C-SEL second-catalogue eps (TTA1_INPUTS.md)
OPEN = {"Hyades": (351, 190), "Coma Ber": (348, 292), "Praesepe": (384, 449), "NGC 752": (163, 135)}
SECOND = {"Hyades": (86, 57), "Praesepe": (214, 124), "Coma Ber": (44, 21)}
PAL5_Q = (0.72, 0.04)
# re-read the inputs file: every primary row must be there verbatim
txt = open(os.path.join(HERE, "TTA1_INPUTS.md")).read()
for nm, (l, t) in OPEN.items():
    assert f"| {nm} | {l} | {t} | {l + t} |" in txt, f"inputs row {nm}"
for nm, (l, t) in SECOND.items():
    assert f"| {l} / {t} |" in txt, f"second row {nm}"
assert "0.72 +-\n  0.04" in txt or "0.72 +- 0.04" in txt


def eps_sig(l, t):
    n = l + t; e = (l - t) / n
    return e, math.sqrt((1 - e * e) / n)


def grade(obs, pred, extra_sig=None):
    """obs: {name: (A, sigma)}; pred: {name: {N, U, B}}; extra_sig: {name: s} in quadrature. Returns word and numbers."""
    names = list(obs)
    if len(names) < 2:
        return dict(word="NOT EVALUABLE (NO DATA)")
    sig = {k: math.sqrt(obs[k][1] ** 2 + (extra_sig.get(k, 0.0) if extra_sig else 0.0) ** 2) for k in names}
    chi = {X: sum((obs[k][0] - pred[k][X]) ** 2 / sig[k] ** 2 for k in names) for X in ("N", "U", "B")}
    p = {X: float(CHI2.sf(chi[X], len(names))) for X in chi}
    power = max(abs(pred[k]["U"] - pred[k]["B"]) for k in names); smin = min(sig.values())
    signs = sum(1 for k in names if (obs[k][0] - pred[k]["N"]) * (pred[k]["U"] - pred[k]["N"]) > 0)
    need = 3 if len(names) >= 4 else 2
    if all(p[X] < 0.05 for X in p):
        w = "NOT EVALUABLE (NEITHER DESCRIBES THE DATA)"
    elif power < smin:
        w = "NOT EVALUABLE (NO POWER)"
    elif chi["B"] - chi["U"] >= 3.84 and p["U"] >= 0.05 and signs >= need:
        w = "UNSCREENED PREFERRED"
    elif p["N"] >= 0.05 and chi["U"] - chi["N"] >= 3.84:
        w = "SYMMETRIC (NEWTON-LIKE)"
    elif p["B"] >= 0.05:
        tag = " (form B and Newton do not split here)" if all(abs(pred[k]["B"] - pred[k]["N"]) < 0.2 * sig[k] for k in names) else ""
        w = "FORM B CONSISTENT" + tag
    else:
        w = "NO WORD (RULE GAP)"   # D7: p_B < 0.05 but N or U describes the data and no preference line is met
    return dict(word=w, chi2=chi, p=p, power=power, sigma_min=smin, sign_agree=signs, n=len(names))


R = {}
ok_all = True
for foot in ("canonical", "alt"):
    P("=" * 100); P(f"  footing {foot}"); P("=" * 100)
    CL = S1["clusters"][foot]
    R[foot] = {}
    for eps in ("0.1", "0.05", "0.2"):
        pred = {k: {"N": CL[k]["eps"]["N"][eps], "U": CL[k]["eps"]["U"][eps], "B": CL[k]["eps"]["B"][eps]} for k in OPEN}
        obs = {k: eps_sig(*OPEN[k]) for k in OPEN}
        g0 = grade(obs, pred)
        sel = {k: (abs(eps_sig(*SECOND[k])[0] - obs[k][0]) if k in SECOND else 0.05) for k in OPEN}
        g1 = grade(obs, pred, {k: 0.05 for k in OPEN})
        g2 = grade(obs, pred, sel)
        R[foot][eps] = dict(base=g0, csel_005=g1, csel_second=g2, sel_sigma=sel)
        if eps == "0.1":
            for k in OPEN:
                P(f"   {k:9s} A_obs {obs[k][0]:+.4f} +- {obs[k][1]:.4f} (C-SEL second {sel[k]:.3f}) | A N {pred[k]['N']:+.5f} U {pred[k]['U']:+.5f} B {pred[k]['B']:+.5f}"
                  f" | pulls N {(obs[k][0] - pred[k]['N']) / obs[k][1]:+.2f} sigma")
            # Pal 5 information line (halo class has 1 usable cluster)
            q, sq = PAL5_Q; A5 = (q - 1) / (q + 1); s5 = 2 * sq / (q + 1) ** 2
            h = S1["clusters"][foot]["Pal 5"]["eps"]
            R[foot]["pal5_info"] = dict(A=A5, sigma=s5, N=h["N"]["0.1"], U=h["U"]["0.1"], B=h["B"]["0.1"])
            P(f"   Pal 5 (information; halo class NO DATA): A_obs {A5:+.4f} +- {s5:.4f} | N {h['N']['0.1']:+.5f} U {h['U']['0.1']:+.5f} B {h['B']['0.1']:+.5f}")
        P(f"  eps {eps}: open class: {g0['word']}  chi2 N/U/B {g0['chi2']['N']:.2f}/{g0['chi2']['U']:.2f}/{g0['chi2']['B']:.2f}  p {g0['p']['N']:.2e}/{g0['p']['U']:.2e}/{g0['p']['B']:.2e}"
          f"  power {g0['power']:.5f} vs sigma_min {g0['sigma_min']:.4f}; sign agree {g0['sign_agree']}/4")
        P(f"           C-SEL 0.05: {g1['word']} (p N {g1['p']['N']:.2e}) | C-SEL second: {g2['word']} (p N/U/B {g2['p']['N']:.3f}/{g2['p']['U']:.3f}/{g2['p']['B']:.3f})")
    halo = grade({"Pal 5": (R[foot]["pal5_info"]["A"], R[foot]["pal5_info"]["sigma"])}, None)
    R[foot]["halo"] = halo
    prim = R[foot]["0.1"]["base"]["word"]
    fr = [R[foot][e][g]["word"] for e in ("0.1", "0.05", "0.2") for g in ("base", "csel_005", "csel_second")]
    strip = lambda w: w.split(" (form B and")[0]   # D8: the tag alone does not make FRAGILE
    fragile = any(strip(w) != strip(prim) for w in fr)
    if any(w != prim for w in fr) and not fragile: P("  (only the 'form B and Newton do not split' tag changes across the controls)")
    R[foot]["word_open"] = prim + (" FRAGILE" if fragile else "")
    P(f"  [{foot}] OPEN-CLUSTER WORD: {R[foot]['word_open']}   | HALO WORD: {halo['word']}")
    # M2: planted data (grader MUTATE)
    pred = {k: {"N": CL[k]["eps"]["N"]["0.1"], "U": CL[k]["eps"]["U"]["0.1"], "B": CL[k]["eps"]["B"]["0.1"]} for k in OPEN}
    n = {k: sum(OPEN[k]) for k in OPEN}
    pa = grade({k: (pred[k]["B"], math.sqrt((1 - pred[k]["B"] ** 2) / n[k])) for k in OPEN}, pred)["word"]
    pb = grade({k: (0.30, math.sqrt((1 - 0.09) / n[k])) for k in OPEN}, pred)["word"]
    m2a = pa.split(" (form")[0] in ("NOT EVALUABLE (NO POWER)", "FORM B CONSISTENT", "SYMMETRIC (NEWTON-LIKE)")
    m2b = pb in ("NOT EVALUABLE (NEITHER DESCRIBES THE DATA)", "UNSCREENED PREFERRED")
    flip = (pa != prim) or (pb != prim)
    R[foot]["M2"] = dict(plant_B=pa, plant_030=pb, ok=bool(m2a and m2b and flip))
    P(f"  [{foot}] M2 planted A = A_B: {pa} ({'ok' if m2a else 'WRONG'}); planted A = +0.30: {pb} ({'ok' if m2b else 'WRONG'}); flips vs real: {flip}")
    ok_all &= R[foot]["M2"]["ok"]
P("  C-AGE: ages 680 / 750 / 770 / 1750 Myr (Hyades / Coma Ber / Praesepe / NGC 752) x ~1 pc/Myr: several hundred pc; no window flagged.")
P("  C-EXT: no primary paper names extinction as limiting; Thomas et al. 2023 warn the extinction-map choice could alter their Hyades result (cluster kept).")

P("  C-GMC / BAR: an encounter / bar origin is not excluded by this lane (printed with every NEITHER or UNSCREENED word).")
P("  U-lit (another team's code, never in the word): K22 Milgromian q_50-200 0.6-2.5 with orbital phase; Pal 5 MOND (Thomas 2018) leading/trailing 0.7-0.82.")
P("  kappa = 1/2 and 5.41 FITTED; L* = 25 pc stays ADOPTED; adopts nothing. No line here says the data confirm, support or rule out a theory.")
open(os.path.join(HERE, f"tta1_stage2{TAG}.out"), "w").write("\n".join(OUT) + "\n")
json.dump(R, open(os.path.join(HERE, f"tta1_stage2{TAG}.json"), "w"), indent=1)
if MUT:   # D9: M2 run -> exit 1 when the planted sets are caught (words flip as required) on both footings
    P(f"  M2 {'CAUGHT (exit 1)' if ok_all else 'NOT CAUGHT (exit 0): the lane fails'}")
    open(os.path.join(HERE, f"tta1_stage2{TAG}.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(1 if ok_all else 0)
sys.exit(0)
