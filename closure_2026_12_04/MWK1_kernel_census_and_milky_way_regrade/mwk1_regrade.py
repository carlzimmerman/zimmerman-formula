#!/usr/bin/env python3
"""MWK1 re-grade (criteria sections 5 and 6): published (nu_mono, reproduced) against nu_simple; twin nu_10.
Reads mwk1_rows_{mono,simple,nu10}.json, kzd1_rerun_{mono,simple,nu10}/kzd1_dr4.json, mwk1_tables_*.json.
Writes mwk1_regrade.json / .out. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, sys, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
KS = ("mono", "simple", "nu10")
FOOTS = ("canonical", "alt")
R = {k: json.load(open(os.path.join(HERE, f"mwk1_rows_{k}.json"))) for k in KS}
KZ = {k: json.load(open(os.path.join(HERE, f"kzd1_rerun_{k}", "kzd1_dr4.json"))) for k in KS}
TB = {k: json.load(open(os.path.join(HERE, f"mwk1_tables_{k}.json"))) for k in KS}
CENSUS = ["B1_s-", "B1_s-/2", "B1_s1", "B1_s+/2", "B1_s+"]
LOG = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


# ---------------------------------------------------------------- numbers (form B's) per kernel and footing
def numbers(k, foot):
    r = R[k]; n = {}
    L = r["LFL1"][foot]
    n["LFL1 chi2 form B"] = L["chi2_F"]; n["LFL1 Delta"] = L["delta"]; n["LFL1 s_best"] = L["s_F"]
    for q, v in L["scalars"].items():
        n[f"LFL1 {q} band lo"], n[f"LFL1 {q} band hi"] = v["F_band"]
    kd = r["KDR4"][foot]
    n["KDR4 kappa_best B1_s1"] = kd["variants"]["s1"]["kappa_best"]
    n["KDR4 envelope lo"], n["KDR4 envelope hi"] = kd["envelope68"]
    v = KZ[k]["primary_detail"][foot]["vector"]
    n["KZD1 chi2 RM-v"] = v["chi2"]["RMv"]; n["KZD1 Delta RM-v"] = v["lfl_RMv_delta"]; n["KZD1 Delta bracket"] = v["lfl_bracket_delta"]
    for kind in ("RMv", "RMphi", "PD"):
        vals = [TB[k]["kzd1"]["predictions"][foot][kind][s] for s in CENSUS]
        n[f"KZD1 K_z(R0,1.1) {kind} lo"] = min(x["Kz11_R0"] for x in vals); n[f"KZD1 K_z(R0,1.1) {kind} hi"] = max(x["Kz11_R0"] for x in vals)
    h = KZ[k]["headline"][f"H|{foot}"]
    n["KZD1 H band RM-v lo"], n["KZD1 H band RM-v hi"] = h["bands"]["RMv"]
    for j in ("J3", "J4"):
        J = r["DR4MJ1"][foot]["joint"][j]
        for i, r0 in enumerate((8.122, 8.178, 8.275, 8.34)):
            n[f"DR4MJ1 {j} Delta R0 {r0}"] = J["delta"][i]
        n[f"DR4MJ1 {j} raw lnBF"] = J["lnBF"]
    w = r["MWD1"]["words"][foot]
    n["MWD1 Delta"] = w["delta"]; n["MWD1 chi2 form B"] = w["chi2_F"]
    for f, x in sorted(r["MWD1"]["fragile"].items()):
        n["MWD1 bracket Delta " + f.replace("mwd1_dr4_mwb1_", "").replace(".json", "")] = x["delta"][foot]
    return n


def words(k, foot):
    r = R[k]; w = {}
    w["LFL1"] = json.dumps(r["LFL1"][foot]["labels"], sort_keys=True)
    w["MWB1"] = json.dumps(r["MWB1"][foot]["labels"], sort_keys=True)
    w["G12"] = r["G12"][foot]["word"]
    kd = r["KDR4"][foot]
    w["KDR4"] = ("kappa = 1/2 INSIDE" if kd["half_inside"] else "kappa = 1/2 OUTSIDE") + " the B1 envelope; 0.551 " + ("inside" if kd["record_0551_inside"] else "outside")
    w["KZD1"] = json.dumps({q: {f: v[f] for f in ("formB_kill", "lfl_bracket", "lfl_RMv")} for q, v in KZ[k]["labels"][foot].items()}, sort_keys=True)
    w["KZD1 headline"] = json.dumps({x: KZ[k]["headline"][f"{x}|{foot}"]["label"] for x in ("H", "H2")}, sort_keys=True)
    w["DR4MJ1 J3"] = r["DR4MJ1"][foot]["joint"]["J3"]["word"]
    w["DR4MJ1 J4"] = r["DR4MJ1"][foot]["joint"]["J4"]["word"]
    m = r["MWD1"]["words"][foot]
    w["MWD1"] = f"NO VERDICT (DISTANCE SCALE); as computed: {m['as_computed']}; " + ("FRAGILE" if m["fragile"] else "not FRAGILE")
    return w


P("MWK1 re-grade: published (nu_mono; reproduced, calibration) against nu_simple, form B's own law; twin nu_10.")
P("POST HOC information. Sealed predictions and registered labels unchanged. kappa = 1/2 and 5.41 FITTED; footings never pooled.\n")
OUT = {"numbers": {}, "words": {}, "twin": {}}
for foot in FOOTS:
    N = {k: numbers(k, foot) for k in KS}; W = {k: words(k, foot) for k in KS}
    OUT["numbers"][foot] = N; OUT["words"][foot] = {}
    P(f"=== {foot} (a0 = {'9.36e-11' if foot == 'canonical' else '1.13e-10'} m/s^2)")
    P(f"  {'number':<36} {'published':>11} {'nu_simple':>11} {'shift':>9} {'twin nu_10':>11} {'twin shift':>10}  twin bites")
    tw = []
    for q in N["mono"]:
        a, b, c = N["mono"][q], N["simple"][q], N["nu10"][q]
        ds, dt = b - a, c - a
        moved = abs(ds) > 1e-9
        bite = (abs(dt) >= 3 * abs(ds)) if moved else None
        tw.append(dict(number=q, published=a, simple=b, nu10=c, shift_simple=ds, shift_twin=dt, moved=moved, bites=bite))
        P(f"  {q:<36} {a:11.4f} {b:11.4f} {ds:+9.4f} {c:11.4f} {dt:+10.4f}  {'-' if bite is None else ('yes' if bite else 'NO')}")
    dirs = dict(
        V_c_R0_falls=all(N["nu10"][f"LFL1 P2_Vc_R0 band {e}"] < N["mono"][f"LFL1 P2_Vc_R0 band {e}"] for e in ("lo", "hi")),
        Kz11_falls=all(N["nu10"][f"KZD1 K_z(R0,1.1) {k} {e}"] < N["mono"][f"KZD1 K_z(R0,1.1) {k} {e}"] for k in ("RMv", "RMphi", "PD") for e in ("lo", "hi")),
        kappa_rises=N["nu10"]["KDR4 kappa_best B1_s1"] > N["mono"]["KDR4 kappa_best B1_s1"],
        simple_moves_other_way=all(N["simple"][f"LFL1 P2_Vc_R0 band {e}"] > N["mono"][f"LFL1 P2_Vc_R0 band {e}"] for e in ("lo", "hi")),
        simple_kappa_falls=N["simple"]["KDR4 kappa_best B1_s1"] < N["mono"]["KDR4 kappa_best B1_s1"])
    fails = [t["number"] for t in tw if t["bites"] is False]
    OUT["twin"][foot] = dict(rows=tw, directions=dirs, not_biting=fails)
    P(f"  twin directions (nu_10): V_c(R0) band falls {dirs['V_c_R0_falls']}; K_z(R0,1.1) bands fall (RM-v, RM-phi, PD) {dirs['Kz11_falls']}; "
      f"kappa_best rises {dirs['kappa_rises']}; (beside: nu_simple lifts V_c(R0) {dirs['simple_moves_other_way']}, lowers kappa_best {dirs['simple_kappa_falls']})")
    P(f"  twin |shift| >= 3 x nu_simple's on every moved number: {'YES' if not fails else 'NO, not on: ' + ', '.join(fails)}")
    P("  words (published -> nu_simple; twin):")
    for row in W["mono"]:
        a, b, c = W["mono"][row], W["simple"][row], W["nu10"][row]
        verdict = "WORD HOLDS" if a == b else f"WORD CHANGES ({a} -> {b})"
        OUT["words"][foot][row] = dict(published=a, simple=b, nu10=c, verdict=verdict, twin_changes=(c != a))
        P(f"    {row:<14} {verdict}")
        P(f"        published: {a}")
        if a != b:
            P(f"        nu_simple: {b}")
        P(f"        twin nu_10: {c if c != a else '(same as published)'}")
    fr = {k: R[k]["MWD1"]["words"][foot]["fragile"] for k in KS}
    P(f"  MWD1 FRAGILE through: published {fr['mono']}; nu_simple {fr['simple']}; nu_10 {fr['nu10']}")
    P("")
changed = [(f, r) for f in FOOTS for r, v in OUT["words"][f].items() if v["verdict"] != "WORD HOLDS"]
OUT["record_word"] = "THE MILKY WAY ROWS HOLD WITH FORM B'S OWN LAW" if not changed else "A WORD CHANGES (" + "; ".join(f"{r} {f}" for f, r in changed) + ")"
OUT["G12"] = {f: dict(published=OUT["words"][f]["G12"]["published"], simple=OUT["words"][f]["G12"]["simple"]) for f in FOOTS}
P("RECORD WORD: " + OUT["record_word"])
P("G12 with nu_simple: " + "; ".join(f"{f} {v['published']} -> {v['simple']}" for f, v in OUT["G12"].items()))
json.dump(OUT, open(os.path.join(HERE, "mwk1_regrade.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "mwk1_regrade.out"), "w").write("\n".join(LOG) + "\n")
