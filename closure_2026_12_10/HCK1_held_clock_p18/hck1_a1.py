"""HCK1 A1: the mirror-clock completion M (FROZEN_CRITERIA_A1.md section 2, item C), sympy.
Machinery: HCK1 base hck1_derive.py (itself PNX1 D2's), executed up to its K1 marker (no outputs written).
M adds to the screened region's action  - sqrt(-g) mu_K^2 (Q' - 1)^2 / (2K) + sqrt(-g) lambda (tau - tau'):
in the R-normalised quadratic Lagrangian  -2 m_K2 dQ'^2 + lambda (chi - chi'),  dQ' = h00/2 + d_t chi'.
MUTATE=1: the mirror with the wrong sign (+2 m_K2 dQ'^2) must not give GR.
Run from the repository root: /usr/bin/python3 closure_2026_12_10/HCK1_held_clock_p18/hck1_a1.py
"""
import json, os
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "hck1_derive.py")).read()
marker = "# ================================================================== K1 controls"
ns = {"__file__": os.path.join(HERE, "hck1_derive.py")}
mut = os.environ.get("MUTATE") == "1"
os.environ["MUTATE"] = "0"          # the base machinery has no mutant before its K1 marker; keep it clean
exec(src[:src.index(marker)], ns)
MUTATE = mut
P = lambda *a: print(*a, flush=True)
F, D, t, z = ns["F"], ns["D"], ns["t"], ns["z"]
mK2, S4, LG, G1, GRAV = ns["mK2"], ns["S4"], ns["LG"], ns["G1"], ns["GRAV"]
solve, readout, vec_quadratic, run, fj = ns["solve"], ns["readout"], ns["vec_quadratic"], ns["run"], ns["fj"]
OUT = {"lane": "HCK1 A1", "mutate": MUTATE}

# K1: base controls
gr = run((0, 0, 0, 0), False)
ok_gr = all(sp.simplify(gr[q] - v) == 0 for q, v in (("GN_over_G", 1), ("gamma", 1), ("alpha1", 0), ("alpha2", 0)))
pt_ = tuple(sp.Rational(p, q) for p, q in ((1, 7), (2, 9), (1, 11), (1, 13)))
r_ = run(pt_, False, subs={S4: -1}); ref = fj(*pt_)
ok_fj = bool(sp.simplify(r_["gamma"] - 1) == 0 and all(sp.simplify(r_[q] - ref[q]) == 0 for q in ref))
L_lit = (LG + vec_quadratic(G1, (0, 0, 0, 0), True, True)).subs({S4: -1})
ok_d1 = readout(*solve(L_lit.subs(F["chi"], 0), GRAV))["status"] == "INCONSISTENT"
rH = readout(*solve(L_lit.subs(F["chi"], 0), GRAV, variant="H"))
ok_d2 = rH["status"] == "UNIQUE" and sp.simplify(rH["GN_over_G"] - 1) == 0
P(f"K1: GR {ok_gr}, FJ {ok_fj}, D1 INCONSISTENT {ok_d1}, D2 H UNIQUE+GR {ok_d2}")
OUT["K1"] = {"GR": bool(ok_gr), "FJ": ok_fj, "D1": bool(ok_d1), "D2": bool(ok_d2)}

# the mirror
for nm in ("chip", "lam"):
    F[nm] = sp.Function(nm)(t, z)
sgn = +1 if MUTATE else -1
dQp = F["h00"] / 2 + D(F["chip"], 0)
L_M = sgn * 2 * mK2 * dQp**2 + F["lam"] * (F["chi"] - F["chip"])
res = {}
cases = {
    "M, clock free (chi varied)": (L_lit + L_M, GRAV + ["chi", "chip", "lam"]),
    "M, clock held (chi = 0 imposed)": ((L_lit + L_M).subs(F["chi"], 0), GRAV + ["chip", "lam"]),
}
for lab, (L, fields) in cases.items():
    sol, unk, amp = solve(sp.expand(L), fields)
    r = readout(sol, unk, amp)
    row = {"status": r["status"], "free": r.get("free")}
    if r["status"] != "INCONSISTENT":
        for q in ("GN_over_G", "gamma", "alpha1", "alpha2"):
            row[q] = str(sp.factor(sp.simplify(r[q])))
        d = r["_d"]
        metric_free = any(bool(d[amp[n]].free_symbols & set(unk)) for n in ("h00", "h0x", "hyy") if amp[n] in d)
        row["metric_depends_on_free_amplitudes"] = metric_free
        if "chip" in fields:
            row["chip_minus_chi"] = str(sp.simplify(d[amp["chip"]] - (d[amp["chi"]] if amp.get("chi") in d else 0)))
    res[lab] = row
    P(f"  {lab}: {row}")
OUT["mirror"] = res
gr_ok = all(res[c].get("status") != "INCONSISTENT" and all(res[c].get(q) == v for q, v in
            (("GN_over_G", "1"), ("gamma", "1"), ("alpha1", "0"), ("alpha2", "0")))
            and not res[c].get("metric_depends_on_free_amplitudes") for c in res)
OUT["mirror_consistent_and_GR"] = gr_ok
P(f"mirror consistent and GR at linear order, moving source, symbolic m_K2: {gr_ok}")
if MUTATE:
    OUT["mutant_bites"] = not gr_ok
    P(f"MUTATE (mirror sign +): bites = {not gr_ok}")
json.dump(OUT, open(os.path.join(HERE, f"hck1_a1{'_MUTATE' if MUTATE else ''}.json"), "w"), indent=1, default=str)
P("HCK1 A1 sympy done")
