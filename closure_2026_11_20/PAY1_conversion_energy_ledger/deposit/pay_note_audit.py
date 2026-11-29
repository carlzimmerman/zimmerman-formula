#!/usr/bin/env python3
"""Audit of the PAY1 + PAY2 deposit note: every number it quotes is rebuilt from the lanes' JSON outputs and must
appear in the TeX as written; the lanes' own audits must pass. kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Run: python3 -I pay_note_audit.py   (self-test: --mutate)"""
import json, os, re, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__))
P1 = os.path.join(H, ".."); P2 = os.path.join(H, "..", "..", "PAY2_field_beyond_the_edge")
J = lambda d, n: json.load(open(os.path.join(d, n)))
TEX = open(os.path.join(H, "PAY_conversion_energy_ledger_2026.tex"), encoding="utf-8").read()

def tokens():
    L, A, F = J(P1, "pay1_ledger.json"), J(P1, "pay1_amend_A1.json"), J(P2, "pay2_field.json")
    need = []
    rows = {float(r["Xs"]): r for r in L["main"]["table"]}
    m = lambda v: f"$-{abs(v):.4f}$" if v < 0 else f"{v:.4f}"
    for X in (0.5, 1.0, 2.0, 3.0, 5.41, 20.96, 59.5):
        r = rows[X]; dv = f"$+{r['D_vir']:.4f}$" if r["D_vir"] > 0 else f"$-{abs(r['D_vir']):.4f}$"
        need.append(f"& {r['xt']:.4f} & {m(r['E_H'])} & {r['D_fix']:.4f} & {dv} & {'absorbs' if r['D_vir'] > 0 else 'releases'}")
    need.append(f"X_0 = {L['main']['X0_roots'][0]:.12f}")
    need += [f"{L['main']['slope_Dvir_over_Xs']['100']:.4f} per unit", f"{L['main']['slope_Dvir_over_Xs']['1000']:.4f} at 1000"]
    d595 = lambda b: [r for r in L["BR_b"][b]["rows"] if abs(float(r["Xs"]) - 59.5) < 1e-9][0]["D_vir"]
    need.append(f"is {d595('0.3'):.4f} and {d595('1.0'):.4f}")
    need.append(f"$X_s < {L['BR_b']['0.3']['roots'][1]:.2f}$")
    rng = lambda k, t: [d["D_ta"][k] for d in L["D_ta"] if abs(d["t_Gyr"] - t) < 1e-9]
    a = rng("59.5", 13.8); b = rng("59.5", 2.6); c = rng("5.41", 13.8)
    need += [f"$+{min(a):.2f}$ to $+{max(a):.2f}$ at 13.8", f"$+{min(b):.2f}$ to $+{max(b):.2f}$ at 2.6",
             f"$-{abs(min(c)):.2f}$\nto $-{abs(max(c)):.2f}$ today"]
    c2 = rng("5.41", 2.6); need.append(f"($-{abs(min(c2)):.2f}$ to $-{abs(max(c2)):.2f}$ at 2.6")
    xt = [d["X_ta_roots"][0] for d in L["D_ta"] if abs(d["t_Gyr"] - 13.8) < 1e-9]
    need.append(f"{min(xt):.2f} to {max(xt):.2f}\\,$M_b$")
    need.append(f"$+{max(a):.2f}$ against the loosest")
    po = open(os.path.join(P1, "pay1_payers.out")).read()
    pw = re.findall(r"^payer .+?: (?:SHORT \(x ([0-9.]+)\)|SUFFICIENT) \(smallest payer / D_vir at X_s 59.5 over the 8 cases: ([0-9.e+-]+)\)", po, re.M)
    need.append(f"factors {float(pw[1][0]):.2f} to {float(pw[0][0]):.1f}")
    sn = [float(x) for x in re.findall(r"X_s  59\.50:.*?SN \S+ J = ([0-9.]+) D_vir", po)]
    need.append(f"give {min(sn):.3f} to {max(sn):.3f}")
    vac = float(pw[3][1]); need.append(f"${vac:.3e}".replace("e+0", "\\times10^{") + "}$")
    need += [f"{A['stage_compare']['n']} numbers to\n${A['stage_compare']['worst_rel']:.2e}".replace("e-1", "\\times10^{-1") + "}$"]
    r2 = [r for r in A["KA2_A1"]["rows"] if r["Xs"] == "1e-8"][0]["residual"]
    need.append(f"${r2:.2e}".replace("e-0", "\\times10^{-") + "}$")
    c = A["KA4_A1"]["c_runs"]
    need.append(f"${max(r['drift'] for r in c):.2e}".replace("e-1", "\\times10^{-1") + "}$")
    need.append(f"${min(r['drift_newtonian_twin'] for r in c):.2e}".replace("e-0", "\\times10^{-") + "}$")
    assert A["frozen_word"] == "NO VERDICT" and A["amended_word"] == "ENDOTHERMIC BEYOND X_0" and F["word"] == "GAUSS FORCED"
    need += ["\\textbf{NO VERDICT}", "\\textbf{ENDOTHERMIC BEYOND $X_0$}", "\\textbf{GAUSS FORCED}"]
    P3 = os.path.join(H, "..", "..", "PAY3_blind_ledger_rebuild"); C = J(P3, "pay3_compare.json"); T3 = J(P3, "pay3_ledger.json")
    assert C["agree"] and C["word"] == "ENDOTHERMIC BEYOND X_0" and T3["all_known_answers_pass"]
    need.append(f"{C['stageB_n']} numbers to\n${C['stageB_worst']:.2e}".replace("e-1", "\\times10^{-1") + "}$")
    br = T3["BR_b"]; need.append(f"the root moves to {br['0.3']['roots'][0]:.3f} or {br['1.0']['roots'][0]:.3f}")
    need.append(f"is {br['0.3']['D_vir_59p5']:.2f} or {br['1.0']['D_vir_59p5']:.2f}.")
    need.append("version 1.1}")
    need.append(f"In\n{len(F['rows'])} tested perturbations")
    need.append(f"$+{min(r['dE'] for r in F['rows']):.3e}".replace("e-0", "\\times10^{-") + "}$")
    need.append(f"creates charge ({F['Q3']['5.41_to_60']:.2f}")
    n1 = len(re.findall(r"^theorem ", open(os.path.join(P1, "PAY1.lean")).read(), re.M))
    n2 = len(re.findall(r"^theorem ", open(os.path.join(P2, "PAY2.lean")).read(), re.M))
    t1 = J(P1, "pay1_lean_mutants.json")["n_theorems"]; t2 = J(P2, "pay2_lean_mutants.json")["n_theorems"]
    need += [f"{n1} theorems for the ledger", f"and {n2} for the convexity step", f"each of {t1} and {t2} deliberately"]
    need += ["9.3603", "1.1312", "10.5281/zenodo.24249046", "10.5281/zenodo.24406486", "10.5281/zenodo.24405901",
             "$\\kappa = 1/2$ FITTED; not theory closed. Adopts nothing."]
    return need

def run(text, quiet=False):
    need = tokens()
    norm = lambda s: re.sub(r"\s+", " ", s)
    miss = [t for t in need if norm(t) not in norm(text)]
    bad = [w for w in ("cold dark matter", "CDM-like", "theory is closed", "favour", "/" + "Users/") if w in text]
    if not quiet:
        for t in miss: print("FAIL  missing: " + repr(t))
        for w in bad: print("FAIL  forbidden: " + w)
    return not miss and not bad, len(need)

if "--mutate" in sys.argv:
    cases = [("27.2731", "27.2371"), ("2.366767551578", "2.366767551587"), ("\\textbf{NO VERDICT}", "\\textbf{PASS}"),
             ("+10.04", "+10.40"), ("18 theorems", "19 theorems"), ("never a particle", "a particle (cold dark matter)")]
    k = sum(1 for a, b in cases if not run(TEX.replace(a, b), quiet=True)[0])
    print(f"pay_note_audit --mutate: {k} of {len(cases)} altered notes caught"); sys.exit(0 if k == len(cases) else 1)
ok, n = run(TEX)
subs = [(P1, ["pay1_result_audit.py"]), (P1, ["pay1_lean_audit.py"]), (P1, ["pay1_amend_A1.py", "--mutate"]),
        (P2, ["pay2_lean_audit.py"])]
for d, cmd in subs:
    r = subprocess.run([sys.executable, "-I"] + cmd, cwd=d, capture_output=True, text=True)
    print(("PASS  " if r.returncode == 0 else "FAIL  ") + " ".join(cmd) + ": " + (r.stdout.strip().splitlines() or ["?"])[-1])
    ok = ok and r.returncode == 0
print(f"pay_note_audit: {n} quoted numbers checked; {'all match' if ok else 'PROBLEMS'}")
sys.exit(0 if ok else 1)
