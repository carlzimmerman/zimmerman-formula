#!/usr/bin/env python3
"""XCF1 grader (FROZEN_CRITERIA.md, sha256 a205da55...). Reads runs/*.json, RRG1 rows and MBS1's A1 t*.
  python3 -I -B xcf1_grade.py OUT.json
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
C21 = os.path.join(ROOT, "closure_2026_11_21")
SHA = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
KIDS = (9.4, 10.45, 10.7, 10.9); DWARF = (8.0, 9.0); FOOT = ("canonical", "alt"); LINE = 0.794
rrg = json.load(open(os.path.join(C21, "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
a1 = json.load(open(os.path.join(C21, "MBS1_what_the_mechanism_must_be", "mbs1_posthoc_A1.json")))["rows"]
TSTAR = {(r["footing"], r["logMb"], r["z"], r["k"]): r["t_star_gyr"] for r in a1}
src = open(os.path.join(C21, "MBS1_what_the_mechanism_must_be", "mbs1_screen.py")).read()
ns = {"__file__": os.path.join(C21, "MBS1_what_the_mechanism_must_be", "mbs1_screen.py")}
exec(src.split("out = {")[0], ns); D_ta = ns["D_ta"]
def Xlaw(x): return 2 * x * x / (math.sqrt(1 + 4 * x * x) + 1)
def load(arm, fo, lM):
    p = os.path.join(HERE, "runs", f"xcf1_{arm}_{fo}_M{lM:g}.json")
    return json.load(open(p)) if os.path.exists(p) else None
def wq(t, w, q):
    o = np.argsort(t); c = np.cumsum(w[o]) / w.sum(); return float(t[o][min(np.searchsorted(c, q), len(t) - 1)])

out = dict(lane="XCF1", criteria_sha256=SHA, known_answers={}, note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
# ---------------- known answers ----------------
on = load("ON", "canonical", 10.45)
xj = json.load(open(os.path.join(ROOT, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface", "shells", "xj1_shells_canonical_M10.45.json")))
S = np.array(on["series"]); O = np.array(xj["series"])
d1 = float(np.max(np.abs(S - O) / np.maximum(np.abs(O), 1e-30))) if S.shape == O.shape else float("inf")
def at(Sr, z, c):
    o = np.argsort(Sr[:, 1]); return float(np.interp(z, Sr[o, 1], Sr[o, c]))
Rf, R2, R3 = at(S, 0.0, 2), at(S, 0.0, 6), at(S, 0.0, 7)
out["known_answers"]["KA1"] = dict(max_rel_vs_XJ1=d1, R_fold_z0=Rf, ok=bool(d1 <= 1e-9 and abs(Rf - 139.30) <= 0.05))
out["known_answers"]["KA2"] = dict(R2_over_Rfold=R2 / Rf, R3_over_Rfold=R3 / Rf, ok=bool(abs(R2 / Rf - 0.68) <= 0.005 and abs(R3 / Rf - 0.535) <= 0.005))
rec = load("REC", "canonical", 10.45)
fl = json.load(open(os.path.join(ROOT, "fable52_push", "FLD1_fold_reach", "runs", "hubble_canonical_M10.45_zi10_N2400_lawoff.json")))
S3 = np.array(rec["series"])[:, :5]; O3 = np.array(fl["series"])
d3 = float(np.max(np.abs(S3 - O3) / np.maximum(np.abs(O3), 1e-30))) if S3.shape == O3.shape else float("inf")
out["known_answers"]["KA3"] = dict(max_rel_vs_FLD1_lawoff=d3, R_fold_end=rec["R_fold_end_kpc"], ok=bool(d3 <= 1e-9 and abs(rec["R_fold_end_kpc"] - 160.87) <= 0.01))
ne = np.array(on["nhit_end"]); re_ = np.array(on["r_end"])
r2pc = float(re_[ne >= 2].max()); d4 = abs(r2pc / S[-1, 6] - 1)
out["known_answers"]["KA4"] = dict(R2_from_counts=r2pc, R2_series_last=float(S[-1, 6]), rel=d4, ok=bool(d4 <= 1e-9))
KA_OK = all(v["ok"] for v in out["known_answers"].values()); out["all_known_answers_pass"] = KA_OK

# ---------------- cells ----------------
def cell(run, fo, lM, z, k, kcount=None):
    kc = kcount or k
    r = rrg["%s|z%.1f|k%d|%s" % (fo, z, k, lM)]
    Cl = Xlaw(r["x_k"]); Rk = r["R_k_kpc"]
    dM = np.array(run["dM"]) / run["Mb"]; th = np.array(run["thit_cosmic_gyr"])
    tz = run["t_end_cosmic_gyr"] + 1e-9 if z == 0.0 else run["SNAP"]["0.3"]["t_cosmic_gyr"]
    rz = np.array(run["r_end"]) if z == 0.0 else np.array(run["SNAP"]["0.3"]["r"])
    tk = th[:, kc - 1]; sel = np.isfinite(tk) & (tk <= tz)
    Q = float(dM[sel].sum()); Qin = float(dM[sel & (rz < Rk)].sum()); Qall_in = float(dM[rz < Rk].sum())
    row = dict(footing=fo, logMb=lM, z=z, k=k, kcount=kc, R_k_kpc=Rk, C_law=Cl, Q_k=Q, f_k=Q / Cl, f_k_in=Qin / Cl,
               dust_inside_Rk_any_count_over_Claw=Qall_in / Cl, n_shells=int(sel.sum()))
    if sel.any():
        w = dM[sel]; t1 = th[sel, 0]; tkk = tk[sel]
        row.update(t_k_median=wq(tkk, w, 0.5), t_k_p10=wq(tkk, w, 0.1), t_k_p90=wq(tkk, w, 0.9),
                   t_1_median=wq(t1, w, 0.5), t_1_p10=wq(t1, w, 0.1), t_1_p90=wq(t1, w, 0.9))
        ts = TSTAR.get((fo, lM, z, k))
        row["t_star_MBS1"] = ts
        if ts is not None:
            row["A1_ok"] = bool(row["t_1_median"] >= ts); row["A1_ok_kth"] = bool(row["t_k_median"] >= ts)
            row["frac_collapsed_after_tstar"] = float(w[t1 >= ts].sum() / w.sum())
        try:
            row["t_star_for_Qk"] = brentq(lambda tg: D_ta(Q, lM, fo, tg), 0.05, 13.8) if Q > 0 else None
        except ValueError:
            row["t_star_for_Qk"] = None
    # W1 at z 3
    t3 = run["SNAP"]["3.0"]["t_cosmic_gyr"]; s3 = np.isfinite(tk) & (tk <= t3)
    row["Q_k_z3"] = float(dM[s3].sum()); row["Q_1_z3"] = float(dM[np.isfinite(th[:, 0]) & (th[:, 0] <= t3)].sum())
    row["Q_k_z3_over_Q_k_z0"] = row["Q_k_z3"] / max(float(dM[np.isfinite(tk)].sum()), 1e-30)
    return row

def grade(arm, kcount=None, demand_div=1.0):
    per = {}
    for fo in FOOT:
        rows = []
        for lM in KIDS + DWARF:
            run = load(arm, fo, lM)
            if run is None: continue
            for z in (0.0, 0.3):
                for k in (2, 3):
                    c = cell(run, fo, lM, z, k, kcount)
                    c["f_k_graded"] = c["f_k"] * demand_div
                    rows.append(c)
        kid = [c for c in rows if c["logMb"] in KIDS]
        nfail = sum(c["f_k_graded"] < LINE for c in kid)
        amt = ("ENOUGH HAS CROSSED" if nfail == 0 else "TOO LITTLE HAS CROSSED") if len(kid) == 16 else "INCOMPLETE"
        na1 = sum(not c.get("A1_ok", False) for c in kid)
        a1w = "A1 MET" if na1 == 0 else "A1 NOT MET"
        nw1 = sum(c["Q_k_z3"] > 0 for c in kid)
        w1w = "W1 MET AT z 3" if nw1 == 0 else "W1 NOT MET AT z 3"
        per[fo] = dict(amount=amt, n_fail=nfail, A1=a1w, n_A1_fail=na1, W1=w1w, n_W1_fail=nw1,
                       f_range_kids=[min(c["f_k_graded"] for c in kid), max(c["f_k_graded"] for c in kid)], rows=rows)
    return per

out["REC"] = grade("REC"); out["EX"] = grade("EX")
for fo in FOOT:
    for key in ("amount", "A1", "W1"):
        if out["REC"][fo][key] != out["EX"][fo][key]:
            out["REC"][fo][key] += " (NOT ROBUST)"
out["MU1_k4"] = grade("REC", kcount=4); out["MU2_demand_div10"] = grade("REC", demand_div=10.0)
bites = {}
for fo in FOOT:
    main = out["REC"][fo]["amount"].split(" (")[0]
    tw = "MU1_k4" if main == "ENOUGH HAS CROSSED" else "MU2_demand_div10"
    bites[fo] = dict(aimed=tw, main=main, twin=out[tw][fo]["amount"], bites=out[tw][fo]["amount"] != main,
                     other=out["MU2_demand_div10" if tw == "MU1_k4" else "MU1_k4"][fo]["amount"])
out["mutate"] = bites
MUT_OK = all(b["bites"] for b in bites.values())
out["lane_word"] = ("NO VERDICT (known answer failed)" if not KA_OK else "NO VERDICT (MUTATE did not bite)" if not MUT_OK else
                    {fo: dict(amount=out["REC"][fo]["amount"], A1=out["REC"][fo]["A1"], W1=out["REC"][fo]["W1"]) for fo in FOOT})
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)

print("XCF1 grade; criteria sha256", SHA)
for k, v in out["known_answers"].items(): print(k, "PASS" if v["ok"] else "FAIL", {a: b for a, b in v.items() if a != "ok"})
for arm in ("REC", "EX", "MU1_k4", "MU2_demand_div10"):
    print("== arm", arm)
    for fo in FOOT:
        P = out[arm][fo]
        print(" [%s] %s (%d/16 fail) | %s (%d fail) | %s (%d fail) | f (KiDS) %.3f-%.3f" % (fo, P["amount"], P["n_fail"], P["A1"], P["n_A1_fail"], P["W1"], P["n_W1_fail"], *P["f_range_kids"]))
        if arm in ("REC", "EX"):
            for c in P["rows"]:
                print("   lM %5.2f z %.1f k %d R_k %6.1f C_law %6.2f Q_k %6.2f f %.3f f_in %.3f (all dust<R_k %.3f) | t_k med %5.2f [%5.2f,%5.2f] t_1 med %5.2f [%5.2f,%5.2f] t* %s A1 %s fcoll>t* %s t*(Q_k) %s | z3: Q_k %.3f Q_1 %.3f (%.3f of Q_k z0)" % (
                    c["logMb"], c["z"], c["k"], c["R_k_kpc"], c["C_law"], c["Q_k"], c["f_k"], c["f_k_in"], c["dust_inside_Rk_any_count_over_Claw"],
                    c.get("t_k_median", float("nan")), c.get("t_k_p10", float("nan")), c.get("t_k_p90", float("nan")),
                    c.get("t_1_median", float("nan")), c.get("t_1_p10", float("nan")), c.get("t_1_p90", float("nan")),
                    "%.2f" % c["t_star_MBS1"] if c.get("t_star_MBS1") else "-", c.get("A1_ok", "-"),
                    "%.3f" % c["frac_collapsed_after_tstar"] if "frac_collapsed_after_tstar" in c else "-",
                    "%.2f" % c["t_star_for_Qk"] if c.get("t_star_for_Qk") else "-", c["Q_k_z3"], c["Q_1_z3"], c["Q_k_z3_over_Q_k_z0"]))
print("MUTATE:", json.dumps(bites))
print("LANE WORD:", json.dumps(out["lane_word"]))
print(out["note"])
