#!/usr/bin/env python3
"""PAY1 amendment A1 (POST HOC): the two replaced known answers, the stage A against stage B comparison, and the
frozen and the amended word, side by side.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Reads pay1_ledger.json and pay1_dynamics.json (stage A) and stage_B/calc.out, stage_B/sim2.out (the blind twin's
scripts, re-run by the lead). KA2-A1 is computed here from FROZEN_CRITERIA.md section 2's field-form quadratures;
no closed form of E_W is used for it. Thresholds are AMENDMENT_A1.md's, chosen after the numbers were seen.

Run:   python3 -I pay1_amend_A1.py              writes pay1_amend_A1.json / .out
       python3 -I pay1_amend_A1.py --mutate     self-test: every replaced check and the stage comparison must fail
                                                on a wrong target or a perturbed input; writes ..._MUTATE.json / .out
"""
import hashlib
import json
import os
import re
import sys

from mpmath import mp, mpf, sqrt, log, log1p, asinh, quad, inf

mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = "--mutate" in sys.argv
LINE = "kappa = 1/2 FITTED; not theory closed. Adopts nothing."
OUT = []


def say(s=""):
    OUT.append(s)
    print(s)


def sha(name):
    return hashlib.sha256(open(os.path.join(HERE, name), "rb").read()).hexdigest()


# ---------------------------------------------------------------- section 2's quadratures (field form)
def pieces(Xs):
    """x_t, E_W and E_hhN of the capped profile, by direct quadrature of section 2's definitions."""
    Xs = mpf(Xs)
    xt = sqrt(Xs * (1 + Xs))

    def f_in(x):            # [-w - ln(1 - w)] x^2 with w = 2/(1+s), 1 - w = 4 x^2/(1+s)^2, s = sqrt(1 + 4 x^2)
        s = sqrt(1 + 4 * x * x)
        return (-2 / (1 + s) - log(4 * x * x / (1 + s) ** 2)) * x * x

    def f_out(x):           # the same with w = X_s / x^2
        w = Xs / (x * x)
        return (-w - log1p(-w)) * x * x

    def n_in(x):            # w^2 x^2 inside
        s = sqrt(1 + 4 * x * x)
        return (2 / (1 + s)) ** 2 * x * x

    def n_out(x):
        return Xs * Xs / (x * x)

    b_in = [mpf(0)] + [xt * mpf(10) ** (-k) for k in range(9, 0, -1)] + [xt]
    b_out = [xt, 2 * xt, 10 * xt, 100 * xt, 10 ** 4 * xt, 10 ** 6 * xt, inf]
    EW = quad(f_in, b_in) + quad(f_out, b_out)
    EhhN = -(quad(n_in, b_in) + quad(n_out, b_out)) / 2
    return xt, EW, EhhN


def ka2_a1(target_small, target_weak):
    rows, ok = [], True
    for Xs in ("1e-6", "1e-8"):
        _xt, EW, EhhN = pieces(Xs)
        val = EW / abs(EhhN) - log(1 / mpf(Xs)) / 2
        good = abs(val - target_small) < mpf("1e-3")
        ok = ok and good
        rows.append({"limit": "small charge", "Xs": Xs, "ratio": float(EW / abs(EhhN)),
                     "ratio_minus_half_log": float(val), "target": float(target_small),
                     "residual": float(abs(val - target_small)), "pass": bool(good)})
    for Xs in ("1e4", "1e6"):
        _xt, EW, EhhN = pieces(Xs)
        urep = EW + EhhN
        val = urep - 2 * asinh(sqrt(mpf(Xs))) / 3
        r1 = abs(EW / abs(EhhN) - 1)
        good = abs(val - target_weak) < mpf("1e-3") and r1 < mpf("1e-3")
        ok = ok and good
        rows.append({"limit": "weak field", "Xs": Xs, "U_rep": float(urep), "ratio_minus_1": float(r1),
                     "U_rep_minus_two_thirds_asinh": float(val), "target": float(target_weak),
                     "residual": float(abs(val - target_weak)), "pass": bool(good)})
    return ok, rows


# ---------------------------------------------------------------- stage B, as the lead re-ran it
def read_stage_b(perturb=None):
    txt = open(os.path.join(HERE, "stage_B", "calc.out"), encoding="utf-8").read().split("\n")
    B = {"table": {}, "muH": [], "ratio": {}, "slope": {}}
    in_table = False
    for ln in txt:
        t = ln.split()
        if not t:
            continue
        if ln.startswith("Xs EH"):
            in_table = True
            continue
        if in_table and len(t) == 8 and t[0] not in ("Dvir", "muH", "mu", "ratio"):
            B["table"][t[0]] = {"E_H": float(t[1]), "E_F": float(t[3]), "E_F_quad": float(t[4]),
                                "D_vir": float(t[5]), "D_fix": float(t[6]), "xt": float(t[7])}
            continue
        in_table = False
        if t[0] == "Dvir" and t[1] == "root":
            B["X0"] = float(t[2])
        elif t[0] == "muH":
            B["muH"].append(float(t[1]))
        elif t[0] == "mu" and t[1] == "root":
            B["Xmarg"] = float(t[2])
        elif t[0] == "ratio":
            B["ratio"][t[1]] = float(t[2])
        elif t[0] == "Dvir/X":
            B["slope"][t[1]] = float(t[2])
    sim = open(os.path.join(HERE, "stage_B", "sim2.out"), encoding="utf-8").read()
    m1 = re.search(r"^E0 (\S+) max rel drift (\S+)", sim, re.M)
    m2 = re.search(r"^Newtonian-self-energy E0 (\S+) max rel drift (\S+)", sim, re.M)
    B["sim"] = {"drift_main": float(m1.group(2)), "drift_twin": float(m2.group(2))}
    if perturb:
        for k in B["table"]:
            B["table"][k]["D_vir"] *= (1 + perturb)
    return B


def compare_stages(L, B):
    """Every number both stages computed. Relative difference |a - b| / max(|a|, |b|); gate 1e-5 (frozen)."""
    rows = {float(r["Xs"]): r for r in L["main"]["table"]}
    diffs = []

    def add(name, a, b):
        d = abs(a - b) / max(abs(a), abs(b))
        diffs.append((name, a, b, d))

    for k, v in B["table"].items():
        r = rows[float(k)]
        for q in ("E_H", "E_F", "D_vir", "D_fix", "xt"):
            add(f"{q} at X_s {k}", r[q], v[q])
        add(f"E_F by quadrature at X_s {k}", r["E_F"], v["E_F_quad"])
    for Xs, mu in zip((1.0, 5.41, 59.5), B["muH"]):
        add(f"mu_H at X_s {Xs}", rows[Xs]["mu_H"], mu)
    add("X_0", L["main"]["X0_roots"][0], B["X0"])
    add("X_marg", L["main"]["Xmarg_roots"][0], B["Xmarg"])
    for k, v in B["ratio"].items():
        add(f"f_vac at X_s {k}", rows[float(k)]["f_vac"], v)
    add("D_vir / X_s at 1000", L["main"]["slope_Dvir_over_Xs"]["1000"], B["slope"]["1000.0"])
    worst = max(diffs, key=lambda d: d[3])
    return worst[3] < 1e-5, len(diffs), worst, diffs


# ---------------------------------------------------------------- KA4-A1
def ka4_a1(L, D, B, swap=False, grad_scale=1.0):
    two = [float(r["rel"]) for r in L["main"]["E_W_two_ways"]]
    a_ok = len(two) == 9 and max(two) < 1e-12
    grads = [D["part1_KA4_as_stated"]["bookkeeping"]["grad_maxrel"]]
    seen = set()
    for r in D["part2_supplementary_core"]["runs"]:
        if r["xc"] not in seen:
            seen.add(r["xc"])
            grads.append(r["bookkeeping"]["grad_maxrel"])
    grads = [g * grad_scale for g in grads]
    b_ok = max(grads) < 1e-4
    runs = [("as stated, amplitude " + k, v["drift_main"], v["drift_twin"])
            for k, v in D["part1_KA4_as_stated"]["runs"].items()]
    runs += [(f"static core x_c {r['xc']}, amplitude {r['amp']}", r["drift_main"], r["drift_twin"])
             for r in D["part2_supplementary_core"]["runs"]]
    runs.append(("stage B, fixed labels", B["sim"]["drift_main"], B["sim"]["drift_twin"]))
    if swap:
        runs = [(n, t, m) for n, m, t in runs]
    c_rows = [{"run": n, "drift": m, "drift_newtonian_twin": t, "pass": bool(m < 1e-8 and t >= 1e4 * m)}
              for n, m, t in runs]
    c_ok = all(r["pass"] for r in c_rows)
    return (a_ok and b_ok and c_ok), {"a_max_rel": max(two), "a_pass": bool(a_ok), "b_grad_maxrel": grads,
                                      "b_pass": bool(b_ok), "c_runs": c_rows, "c_pass": bool(c_ok)}


def words(L, D, ka2_ok, ka4_ok, stage_ok):
    """Section 3's rule. Frozen: KA2 and KA4 as stage A recorded them. Amended: KA2-A1 and KA4-A1 in their place."""
    ka = dict(L["summary"]["KA"])
    arms_ok = all(v["verdict"] == "BITES" for v in L["mutation_in_process"].values())
    pattern = L["Dvir_pattern_with_BRb"]

    def word(k2, k4):
        fails = [n for n, okk in (("KA1", ka["KA1"]), ("KA2", k2), ("KA3", ka["KA3"]), ("KA4", k4),
                                  ("KA5", ka["KA5"]), ("KA6", ka["KA6"])) if not okk]
        if fails or not arms_ok or not stage_ok:
            why = [f + " fails" for f in fails] + ([] if arms_ok else ["a mutation arm does not bite"]) \
                + ([] if stage_ok else ["stage B disagrees with stage A beyond 1e-5"])
            return "NO VERDICT", why
        return pattern, []

    return word(ka["KA2"], bool(D["KA4_pass"])), word(ka2_ok, ka4_ok), arms_ok, pattern


def main():
    L = json.load(open(os.path.join(HERE, "pay1_ledger.json")))
    D = json.load(open(os.path.join(HERE, "pay1_dynamics.json")))
    crit, amend = sha("FROZEN_CRITERIA.md"), sha("AMENDMENT_A1.md")
    seal_ok = crit in open(os.path.join(HERE, "SEAL.md")).read() and amend in open(os.path.join(HERE, "SEAL_A1.md")).read()
    say("PAY1 amendment A1 (POST HOC). " + LINE)
    say(f"seals: FROZEN_CRITERIA.md and AMENDMENT_A1.md match SEAL.md and SEAL_A1.md: {seal_ok}")
    if not seal_ok or L["criteria_sha256"] != crit:
        raise SystemExit("seal mismatch")
    t_small = mpf(1) / 3 + log(2)
    t_weak = -mpf(4) / 9

    if MUT:
        res = {}
        ok, _ = ka2_a1(mpf(1) / 3, t_weak)
        res["S1 small-charge target 1/3 in place of 1/3 + ln 2"] = not ok
        ok, _ = ka2_a1(t_small, -mpf(1) / 2)
        res["S2 weak-field target -1/2 in place of -4/9"] = not ok
        B = read_stage_b()
        ok, _ = ka4_a1(L, D, B, swap=True)
        res["S3 the two drifts of every run exchanged"] = not ok
        ok, _ = ka4_a1(L, D, B, grad_scale=1e3)
        res["S4 gradient residuals multiplied by 1000"] = not ok
        ok, _n, _w, _d = compare_stages(L, read_stage_b(perturb=1e-4))
        res["S5 stage B's D_vir moved by 1e-4 relative"] = not ok
        for k, v in res.items():
            say(("BITES  " if v else "DOES NOT BITE  ") + k)
        say(f"pay1_amend_A1 --mutate: {sum(res.values())} of {len(res)} arms bite")
        say(LINE)
        json.dump({"lane": "PAY1", "script": "pay1_amend_A1.py --mutate", "arms": res, "note": LINE},
                  open(os.path.join(HERE, "pay1_amend_A1_MUTATE.json"), "w"), indent=1)
        open(os.path.join(HERE, "pay1_amend_A1_MUTATE.out"), "w").write("\n".join(OUT) + "\n")
        return 0 if all(res.values()) else 1

    # stage A against stage B (frozen gate)
    B = read_stage_b()
    stage_ok, n, worst, _diffs = compare_stages(L, B)
    say(f"stage A against stage B: {n} numbers both computed; worst relative difference {worst[3]:.3e} "
        f"({worst[0]}: {worst[1]!r} against {worst[2]!r}); gate 1e-5 -> {'AGREE' if stage_ok else 'DISAGREE'}")

    # KA2-A1
    ka2_ok, rows2 = ka2_a1(t_small, t_weak)
    say(f"KA2-A1 targets: small charge 1/3 + ln 2 = {mp.nstr(t_small, 12)}; weak field -4/9 = {mp.nstr(t_weak, 12)}")
    for r in rows2:
        if r["limit"] == "small charge":
            say(f"KA2-A1 small charge X_s {r['Xs']}: E_W/|E_hhN| {r['ratio']:.9f}; minus (1/2) ln(1/X_s) "
                f"{r['ratio_minus_half_log']:.9f}; residual {r['residual']:.3e} (tol 1e-3) -> "
                f"{'PASS' if r['pass'] else 'FAIL'}")
        else:
            say(f"KA2-A1 weak field X_s {r['Xs']}: U_rep {r['U_rep']:.9f}; minus (2/3) asinh(sqrt X_s) "
                f"{r['U_rep_minus_two_thirds_asinh']:.9f}; residual {r['residual']:.3e}; |E_W/|E_hhN| - 1| "
                f"{r['ratio_minus_1']:.3e} (tol 1e-3 each) -> {'PASS' if r['pass'] else 'FAIL'}")
    say(f"KA2-A1 -> {'PASS' if ka2_ok else 'FAIL'}")

    # KA4-A1
    ka4_ok, d4 = ka4_a1(L, D, B)
    say(f"KA4-A1 (a) E_W two ways, max relative difference over 9 X_s {d4['a_max_rel']:.2e} (tol 1e-12) -> "
        f"{'PASS' if d4['a_pass'] else 'FAIL'}")
    say("KA4-A1 (b) force against - grad (E_bh + U_rep) / m, max relative residual per block: "
        + ", ".join(f"{g:.2e}" for g in d4["b_grad_maxrel"]) + f" (tol 1e-4) -> {'PASS' if d4['b_pass'] else 'FAIL'}")
    for r in d4["c_runs"]:
        say(f"KA4-A1 (c) {r['run']}: drift {r['drift']:.3e}; with the Newtonian self-energy "
            f"{r['drift_newtonian_twin']:.3e} -> {'PASS' if r['pass'] else 'FAIL'}")
    say(f"KA4-A1 -> {'PASS' if ka4_ok else 'FAIL'}")

    (frozen, why_f), (amended, why_a), arms_ok, pattern = words(L, D, ka2_ok, ka4_ok, stage_ok)
    say(f"mutation arms M1 to M4 (stage A, frozen): {'all bite' if arms_ok else 'NOT all bite'}")
    say(f"D_vir pattern by section 3's rule, point-mass baryons, with the BR-b clause: {pattern}")
    say(f"FROZEN word (section 3 as sealed): {frozen}" + (" (" + "; ".join(why_f) + ")" if why_f else ""))
    say(f"AMENDED word (A1, post hoc; KA2 -> KA2-A1, KA4 -> KA4-A1, nothing else changed): {amended}"
        + (" (" + "; ".join(why_a) + ")" if why_a else ""))
    say("Both words are reported. The frozen word is the lane's word; the amended one is a post hoc reading.")
    say(LINE)
    json.dump({"lane": "PAY1", "script": "pay1_amend_A1.py", "status": "POST HOC", "criteria_sha256": crit,
               "amendment_sha256": amend, "stage_compare": {"n": n, "worst_rel": worst[3], "worst": worst[0],
                                                            "agree": bool(stage_ok)},
               "KA2_A1": {"pass": bool(ka2_ok), "rows": rows2}, "KA4_A1": dict(d4, **{"pass": bool(ka4_ok)}),
               "mutation_arms_all_bite": bool(arms_ok), "Dvir_pattern": pattern,
               "frozen_word": frozen, "frozen_reasons": why_f, "amended_word": amended, "amended_reasons": why_a,
               "note": LINE}, open(os.path.join(HERE, "pay1_amend_A1.json"), "w"), indent=1)
    open(os.path.join(HERE, "pay1_amend_A1.out"), "w").write("\n".join(OUT) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
