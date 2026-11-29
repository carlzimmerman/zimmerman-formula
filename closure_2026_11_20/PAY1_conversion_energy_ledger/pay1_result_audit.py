#!/usr/bin/env python3
"""PAY1: audit of RESULT.md. Every number it quotes is rebuilt from the lane's JSON outputs and must appear in the
text as written. kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Run: python3 -I pay1_result_audit.py      (self-test: python3 -I pay1_result_audit.py --mutate)"""
import json, os, re, sys
H = os.path.dirname(os.path.abspath(__file__))
J = lambda n: json.load(open(os.path.join(H, n)))
L, D, P, S, A = J("pay1_ledger.json"), J("pay1_dynamics.json"), J("pay1_payers.json"), J("pay1_sparc.json"), J("pay1_amend_A1.json")
TXT = open(os.path.join(H, "RESULT.md"), encoding="utf-8").read()
LEANOUT = open(os.path.join(H, "compile_MUTATE.txt"), encoding="utf-8").read()
LEANMUT = J("pay1_lean_mutants.json")


def build():
    need = []
    def add(what, token): need.append((what, token))
    rows = {float(r["Xs"]): r for r in L["main"]["table"]}
    for X in (0.5, 1.0, 2.0, 3.0, 5.41, 20.96, 59.5, 100.0):
        r = rows[X]
        sgn = (lambda v: f"{v:+.4f}") if X >= 3 else (lambda v: f"{v:.4f}")
        add(f"row {X}", f"| {r['xt']:.4f} | {r['E_H']:.4f} | {r['E_F']:.4f} | {r['D_fix']:.4f} | {sgn(r['D_vir'])} | {r['word']} |")
        if X >= 3:
            add(f"f_vac {X}", f"{r['f_vac']:.3e}")
    add("X_0", f"X_0 = {L['main']['X0_roots'][0]:.12f}")
    add("X_0 short", f"X_0 = {L['main']['X0_roots'][0]:.4f} M_b")
    add("X_marg", f"X_marg = {L['main']['Xmarg_roots'][0]:.12f}")
    add("slope 100", f"{L['main']['slope_Dvir_over_Xs']['100']:.4f} per unit at X = 100")
    add("slope 1000", f"{L['main']['slope_Dvir_over_Xs']['1000']:.4f} at 1000")
    add("D_vir 59.5 short", f"+{rows[59.5]['D_vir']:.2f} M_b v_f^2")
    add("D_vir 5.41 short", f"+{rows[5.41]['D_vir']:.2f} against")
    add("edge of the share", f"edge at {rows[5.41]['xt']:.2f} r_M")
    # D-ta ranges
    def rng(key, t):
        v = [d["D_ta"][key] for d in L["D_ta"] if abs(d["t_Gyr"] - t) < 1e-9]
        return min(v), max(v)
    def xta(t):
        v = [d["X_ta_roots"][0] for d in L["D_ta"] if abs(d["t_Gyr"] - t) < 1e-9]
        return min(v), max(v)
    assert len(L["D_ta"]) == 16 and all(len(d["X_ta_roots"]) == 1 for d in L["D_ta"])
    f = lambda a, b: f"{a:+.2f} to {b:+.2f}"
    add("D_ta 59.5 row", f"| D_ta at 59.5 M_b | {f(*rng('59.5', 13.8))} | {f(*rng('59.5', 2.6))} |")
    add("D_ta 20.96 row", f"| D_ta at 20.96 M_b | {f(*rng('20.96', 13.8))} | {f(*rng('20.96', 2.6))} |")
    add("D_ta 5.41 row", f"| D_ta at 5.41 M_b | {f(*rng('5.41', 13.8))} | {f(*rng('5.41', 2.6))} |")
    a, b = xta(13.8); c, d = xta(2.6)
    add("X_ta row", f"{a:.2f} to {b:.2f} M_b | {c:.2f} to {d:.2f} M_b |")
    add("X_ta overall", f"{c:.2f} to {b:.2f} M_b by the loosest bound")
    lo, hi = rng("59.5", 13.8)
    add("D_ta today in the verdict", f"{lo:+.2f} to {hi:+.2f} against the loosest dust")
    add("D_ta today in section 3", f"{lo:+.2f} to {hi:+.2f} today (loosest history)")
    allv = [d["D_ta"]["5.41"] for d in L["D_ta"]]
    add("D_ta share overall", f"{min(allv):.2f} to {max(allv):.2f}: energy-neutral")
    one = [d for d in L["D_ta"] if d["footing"] == "canonical" and abs(d["logMb"] - 10.45) < 1e-9 and abs(d["t_Gyr"] - 13.8) < 1e-9][0]
    add("hand-checked row", f"D_ta = {one['D_ta']['59.5']:.2f}")
    # payers: read the .out, which carries the words and shares as printed
    po = open(os.path.join(H, "pay1_payers.out"), encoding="utf-8").read()
    m = re.findall(r"^payer (.+?): (SHORT \(x ([0-9.]+)\)|SUFFICIENT) \(smallest payer / D_vir at X_s 59.5 over the 8 cases: ([0-9.e+-]+)\)", po, re.M)
    assert len(m) == 4, m
    add("binding 2", f"| {float(m[0][3]):.4f} | SHORT (x {float(m[0][2]):.1f}) |")
    add("binding 10", f"| {float(m[1][3]):.4f} | SHORT (x {float(m[1][2]):.2f}) |")
    sn = [float(x) for x in re.findall(r"X_s  59\.50:.*?SN \S+ J = ([0-9.]+) D_vir", po)]
    assert len(sn) == 8, sn
    add("supernovae", f"| {min(sn):.3f} to {max(sn):.3f} | SHORT (x {float(m[2][2]):.2f}) |")
    add("sn 9.4", f"({sn[0]:.2f} canonical, {sn[4]:.2f} alt)")
    add("sn 10.45", f"({sn[1]:.3f} / {sn[5]:.3f} at")
    add("sn 10.7", f"{sn[2]:.3f} / {sn[6]:.3f} at")
    add("sn 10.9", f"{sn[3]:.3f} / {sn[7]:.3f} at 10.9)")
    add("vacuum", f"{float(m[3][3]):.3e} times D_vir(59.5)")
    w = L["local_W_over_rhoDEc2"]
    add("local W", f"{w['0.1']:.3e}, {w['0.5']:.3e} and {w['0.9']:.3e} of rho_DE c^2")
    si = re.findall(r"^\[(canonical|alt)\] log M_b 10\.45 X_s  59\.50: r_M\s+([0-9.]+) kpc, v_f\s+([0-9.]+) km/s, eps0 \S+ J, D_vir (\S+) J", po, re.M)
    assert len(si) == 2, si
    for foot, rM, vf, dv in si:
        add(f"SI {foot}", f"{foot} r_M = {rM} kpc, v_f = {vf} km/s, D_vir(59.5) = {dv} J")
    # brackets
    b3, b1 = L["BR_b"]["0.3"], L["BR_b"]["1.0"]
    d595 = lambda b: [r for r in b["rows"] if abs(float(r["Xs"]) - 59.5) < 1e-9][0]["D_vir"]
    add("BR-b 0.3", f"moves the roots to {b3['roots'][0]:.4f} and {b3['roots'][1]:.4f}")
    add("BR-b 0.3 at 59.5", f"D_vir(59.5) = {d595(b3):.4f}; b = 1.0")
    add("BR-b 1.0", f"D_vir(59.5) = {d595(b1):.4f}. The frozen FRAGILE clause is not triggered")
    assert b1["roots"] == [] and L["BR_b_clause"]["fragile"] is False
    # stage S
    so = open(os.path.join(H, "pay1_sparc.out"), encoding="utf-8").read()
    g = re.findall(r"^\[(\S+) / (canonical|alt)\] x_last = R_last / r_M: min \S+ 16% \S+ 50% (\S+), 84% \S+ max (\S+); beyond x_t\(X_0\): \[(\d+)\] of 175", so, re.M)
    assert len(g) == 4, g
    add("stage S x_t", f"x_t(X_0) = {float(re.search(r'-> x_t .([0-9.]+).;', so).group(1)):.4f} r_M")
    add("stage S record", f"in {g[0][4]} (canonical) and\n  {g[1][4]} (alt) with the record's loader (median x_last {float(g[0][2]):.2f} and {float(g[1][2]):.2f} r_M, largest {float(g[0][3]):.2f} and {float(g[1][3]):.2f})")
    add("stage S literal", f"and in {g[2][4]} and\n  {g[3][4]} with the criteria's literal reading")
    # checks
    add("stage compare", f"{A['stage_compare']['n']} numbers both computed, worst\n  relative difference {A['stage_compare']['worst_rel']:.2e}")
    assert A["stage_compare"]["agree"] and A["frozen_word"] == "NO VERDICT" and A["amended_word"] == "ENDOTHERMIC BEYOND X_0"
    add("frozen word", "**Frozen word: NO VERDICT.**")
    add("amended word", "post hoc, no blind standing): ENDOTHERMIC BEYOND X_0**")
    add("two ways", f"agree to {A['KA4_A1']['a_max_rel']:.2e}")
    r2 = {(r["limit"], r["Xs"]): r for r in A["KA2_A1"]["rows"]}
    add("KA2-A1 small", f"residual {r2[('small charge', '1e-8')]['residual']:.2e} at 1e-8")
    add("KA2-A1 weak", f"residual {r2[('weak field', '1e6')]['residual']:.2e} at 1e6")
    dm = max(r["drift"] for r in A["KA4_A1"]["c_runs"]); dt = min(r["drift_newtonian_twin"] for r in A["KA4_A1"]["c_runs"])
    add("KA4-A1 drifts", f"at most {dm:.2e} while the motion is\n  defined, against {dt:.2e} or more")
    ka = L["summary"]["KA"]
    assert ka == {"KA1": True, "KA2": False, "KA3": True, "KA5": True, "KA6": True} and D["KA4_pass"] is False
    assert A["KA2_A1"]["pass"] and A["KA4_A1"]["pass"] and A["mutation_arms_all_bite"]
    arms = {k: v["summary"]["pattern"] for k, v in L["mutation_in_process"].items()}
    assert arms["M2"] == "EXOTHERMIC" and arms["M3"] == "EXOTHERMIC", arms
    am = J("pay1_amend_A1_MUTATE.json")["arms"]
    add("amend self-test", f"The amendment's self-test: {sum(am.values())} of {len(am)}.")
    src = open(os.path.join(H, "PAY1.lean"), encoding="utf-8").read()
    npub = len(re.findall(r"^theorem ", src, re.M)); nall = npub + len(re.findall(r"^private theorem ", src, re.M))
    add("Lean counts", f"`PAY1.lean`, {npub} theorems and one helper lemma, exit 0 with no output; twin {nall} mutants")
    assert LEANMUT["n_theorems"] == nall and LEANOUT.rstrip().endswith("exit 1")
    return need


def run(text, quiet=False):
    need = build()
    bad = [(w, t) for w, t in need if t not in text]
    extra = []
    if "kappa = 1/2 FITTED; not theory closed. Adopts nothing." not in text:
        extra.append("the standing line is missing")
    low = text.lower()
    for word in ("cold dark matter", "cdm-like", "theory is closed", "theory is complete", "favour", "favor "):
        if word in low:
            extra.append(f"forbidden wording: {word}")
    if ("/" + "Users" + "/") in text or ("/" + "private" + "/") in text:
        extra.append("an absolute path")
    if not quiet:
        for w, t in bad:
            print(f"FAIL  {w}: expected text not found: {t!r}")
        for e in extra:
            print("FAIL  " + e)
        print(f"pay1_result_audit: {len(need) - len(bad)} of {len(need)} quoted numbers match the outputs; "
              f"{len(extra)} wording problems")
    return not bad and not extra, len(need)


if "--mutate" in sys.argv:
    cases = [("a ledger entry", "+27.2731", "+27.2371"), ("the root", "2.366767551578", "2.366767551587"),
             ("a history bound", "+10.04 to +23.54 | ", "+10.40 to +23.54 | "), ("a payer", "SHORT (x 1.87)", "SUFFICIENT"),
             ("the frozen word", "**Frozen word: NO VERDICT.**", "**Frozen word: ENDOTHERMIC BEYOND X_0.**"),
             ("a stage S count", "in 139 (canonical)", "in 193 (canonical)"), ("the standing line", "kappa = 1/2 FITTED", "kappa = 1/2 DERIVED"),
             ("the component's name", "Cold dark energy is", "Cold dark matter is"), ("the Lean count", "18 theorems and one", "19 theorems and one")]
    n = 0
    for name, a, b in cases:
        assert TXT.count(a) >= 1, (name, a)
        ok, _ = run(TXT.replace(a, b), quiet=True)
        print(("CAUGHT  " if not ok else "MISSED  ") + name)
        n += (not ok)
    print(f"pay1_result_audit --mutate: {n} of {len(cases)} altered texts are caught")
    sys.exit(0 if n == len(cases) else 1)
ok, _n = run(TXT)
sys.exit(0 if ok else 1)
