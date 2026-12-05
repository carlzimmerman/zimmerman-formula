"""DOF1 routes R1 (linear Dirac-Bergmann) and R2 (gauge-fixed determinant) per Fourier mode.
Known answers KA1-KA6 first, then graded cases on B1 (Minkowski) and the frozen dust point B3, then twins TW1-TW3.
Criteria cc33dcff9c.  Information only; adopts nothing.  Usage: python3 dof1_linear.py [--mutate]
--mutate plants a wrong known answer (GR expected 3) so that the KA gate must fail."""
import json, sys, time
import sympy as sp
from dof1_lib import build_L, matrices, dirac, det_route, kk

MUT = "--mutate" in sys.argv
t0 = time.time()
w = sp.Symbol("omega")
mu2, g2, eta, N0 = sp.symbols("mu2 g2 eta N0")
al, be, lh = sp.symbols("alpha beta lamh")
out = {"rows": [], "mutate": MUT}
KS = [sp.Integer(1), sp.Rational(2, 3), sp.Rational(5, 2)]
SPATIAL = ["H13", "H23", "H33"]


def log(*a):
    print(*a, flush=True)


def run(name, built, subs, gauge, expect=None, ks=KS):
    qs, qds, L2 = built
    res = []
    for kv in ks:
        s = dict(subs); s[kk] = kv
        M, C, V = matrices(qs, qds, L2, s)
        r = dirac(M, C, V)
        D, deg = det_route(M, C, V, qs, gauge)
        res.append({"k": str(kv), "dirac": {k_: str(v) for k_, v in r.items()}, "dof_R1": str(r["dof_doubled"] / 2),
                    "deg_det": deg, "dof_R2": str(sp.Rational(deg, 4)) if deg >= 0 else "det=0", "det": str(D)})
    dofs = sorted(set(x["dof_R1"] for x in res)); dofs2 = sorted(set(x["dof_R2"] for x in res))
    ok = None
    if expect is not None:
        ok = dofs == [str(expect)] and dofs2 == [str(expect)]
    row = {"row": name, "subs": {str(k_): str(v) for k_, v in subs.items()}, "dof_R1": dofs, "dof_R2": dofs2,
           "expect": None if expect is None else str(expect), "pass": ok, "per_k": res}
    out["rows"].append(row)
    log(f"{name:46s} R1 {dofs} R2 {dofs2} expect {expect} {'' if ok is None else ('PASS' if ok else 'FAIL')}"
        f"  [{res[0]['dirac']['primary']} prim, {res[0]['dirac']['constraints']} cons, FC {res[0]['dirac']['FC']}, "
        f"SC {res[0]['dirac']['SC']}, stages {res[0]['dirac']['stages']}]  ({time.time()-t0:.0f}s)")
    log("    det(k=1):", res[0]["det"])
    return row


def spectrum(name, built, subs, gauge):
    """det with symbolic k (numbers elsewhere), factorised."""
    qs, qds, L2 = built
    M, C, V = matrices(qs, qds, L2, subs)
    D, deg = det_route(M, C, V, qs, gauge)
    out.setdefault("spectra", {})[name] = str(D)
    log(f"  SPECTRUM {name}: {D}")
    return D


# ---------------- known answers ----------------
log("== building GR"); GR = build_L({"model": "GR"})
run("KA1 GR Minkowski", GR, {}, SPATIAL + ["s3"], expect=3 if MUT else 2)
log("== building GR + scalar"); GRS = build_L({"model": "GR", "scalar": True})
run("KA2 GR + minimal scalar", GRS, {}, SPATIAL + ["s3"], expect=3)
spectrum("KA2", GRS, {}, SPATIAL + ["s3"])
log("== building khronometric"); KH = build_L({"model": "khrono", "alpha": al, "beta": be, "lamh": lh})
for (a_, b_, l_) in [(sp.Rational(1, 3), sp.Rational(1, 5), sp.Rational(1, 7)), (sp.Rational(1, 2), 0, sp.Rational(1, 3))]:
    r = run(f"KA3 khronometric a={a_} b={b_} l={l_}", KH, {al: a_, be: b_, lh: l_}, SPATIAL, expect=3)
    D = spectrum(f"KA3 a={a_} b={b_} l={l_}", KH, {al: a_, be: b_, lh: l_}, SPATIAL)
    cs2 = (b_ + l_) * (2 - a_) / (a_ * (1 - b_) * (2 + b_ + 3 * l_)); cT2 = 1 / (1 - b_)
    roots = set(sp.simplify(r_ ** 2 / kk ** 2) for r_ in sp.solve(sp.numer(sp.together(D)), w) if r_ != 0)
    ok = (sp.nsimplify(cs2) in roots) and (sp.nsimplify(cT2) in roots)
    out["rows"].append({"row": f"KA3 speeds a={a_} b={b_} l={l_}", "roots_w2_over_k2": [str(x) for x in roots],
                        "BPS_cs2": str(cs2), "cT2": str(cT2), "pass": ok})
    log(f"  KA3 speeds: roots w^2/k^2 {roots}; BPS c_s^2 {cs2}, c_T^2 {cT2} -> {'PASS' if ok else 'FAIL'}")
run("KA3' khronometric alpha=2 beta=lamh=0 (form B's analogue)", KH, {al: 2, be: 0, lh: 0}, SPATIAL)
spectrum("KA3' alpha=2", KH, {al: 2, be: 0, lh: 0}, SPATIAL)
log("== building projectable"); PR = build_L({"model": "khrono", "alpha": 0, "beta": 0, "lamh": 0, "projectable": True})
run("KA4 projectable GR (N = N(t))", PR, {}, SPATIAL, expect=3)
spectrum("KA4 projectable", PR, {}, SPATIAL)

# KA5 P(X) in flat space, phi = t + pi, X = -(d phi)^2
PX, PXX = sp.symbols("P_X P_XX", positive=True)
pi0, pid, piz = sp.symbols("pi pid piz")
Xq = (1 + pid) ** 2 - piz ** 2
L5 = sp.expand(PX * (Xq - 1) + PXX * (Xq - 1) ** 2 / 2)
L5_2 = sum(c for c in [L5.coeff(pid, 2) * pid ** 2, L5.coeff(piz, 2) * piz ** 2])
L5_2 = sp.expand(L5_2).subs({pid ** 2: pid ** 2})
Mk, Vk = sp.diff(L5, pid, 2).subs({pid: 0, piz: 0}), -sp.diff(L5, piz, 2).subs({pid: 0, piz: 0}) * kk ** 2
cs2_5 = sp.simplify(Vk / Mk / kk ** 2)
ok5 = sp.simplify(cs2_5 - PX / (PX + 2 * PXX)) == 0
out["rows"].append({"row": "KA5 P(X)", "cs2": str(cs2_5), "dof": 1, "pass": bool(ok5)})
log(f"KA5 P(X): one field, kinetic {Mk}, c_s^2 = {cs2_5} -> {'PASS' if ok5 else 'FAIL'}")

ka_ok = all(r["pass"] for r in out["rows"] if r.get("pass") is not None)

# ---------------- graded: form B on B1 and the frozen dust point B3 ----------------
builds = {}
for form in ("U", "S"):
    for lam_on in (True, False):
        log(f"== building form {form} lambda {'on' if lam_on else 'OFF'}")
        builds[(form, lam_on)] = build_L({"model": "formB", "form": form, "mu2": mu2, "g2": g2, "eta": eta,
                                          "N0": N0, "lam_on": lam_on})
B = builds[("U", True)]; BS = builds[("S", True)]
base = {eta: 0, N0: 1}
graded = [
    ("(a) B1 mu_K=0 gamma_L=0 [form U]", B, {**base, mu2: 0, g2: 0}),
    ("(a) B1 mu_K=0 gamma_L=0 [form S]", BS, {**base, mu2: 0, g2: 0}),
    ("(b) B1 soft side / Pi^6 at Pi=0: F''=0 (= (a))", B, {**base, mu2: 0, g2: 0}),
    ("(b) B1 F''>0 stand-in (quadratic branch symbol) [U]", B, {**base, mu2: 0, g2: 1}),
    ("(b) B1 F''>0 stand-in [form S]", BS, {**base, mu2: 0, g2: 1}),
    ("(c) B1 P9 mu_K>0, F''=0 [U]", B, {**base, mu2: 1, g2: 0}),
    ("(c) B1 P9 mu_K>0, F''=0 [S]", BS, {**base, mu2: 1, g2: 0}),
    ("(c) B1 mu_K>0, F''>0 [U]", B, {**base, mu2: 1, g2: 1}),
    ("(d) B3 frozen dust point Qbar=10/9, mu_K>0 [U] (off-shell bg)", B, {eta: 0, N0: sp.Rational(9, 10), mu2: 1, g2: 0}),
    ("(d) B3 frozen dust point Qbar=10/9, mu_K>0 [S] (off-shell bg)", BS, {eta: 0, N0: sp.Rational(9, 10), mu2: 1, g2: 0}),
]
for name, bl, s in graded:
    run(name, bl, s, SPATIAL)
for name, bl, s in [("SPEC (a) B1", B, {**base, mu2: 0, g2: 0}), ("SPEC (c) B1", B, {**base, mu2: 1, g2: 0}),
                    ("SPEC (b) B1 F''>0", B, {**base, mu2: 0, g2: 1}),
                    ("SPEC (d) B3 Qbar=10/9 mu2=1", B, {eta: 0, N0: sp.Rational(9, 10), mu2: 1, g2: 0}),
                    ("SPEC (d) B3 Qbar=10/9 mu2=100", B, {eta: 0, N0: sp.Rational(9, 10), mu2: 100, g2: 0})]:
    spectrum(name, bl, s, SPATIAL)

# ---------------- twins ----------------
run("TW1 eta (d_t P)^2, eta=1, mu_K=0 [U]", B, {eta: 1, N0: 1, mu2: 0, g2: 0}, SPATIAL)
spectrum("TW1 eta=1", B, {eta: 1, N0: 1, mu2: 0, g2: 0}, SPATIAL)
run("TW2 mu_K^2 -> -mu_K^2 on B1 [U]", B, {**base, mu2: -1, g2: 0}, SPATIAL)
spectrum("TW2 B1 mu2=-1", B, {**base, mu2: -1, g2: 0}, SPATIAL)
spectrum("TW2 B3 mu2=-1 Qbar=10/9", B, {eta: 0, N0: sp.Rational(9, 10), mu2: -1, g2: 0}, SPATIAL)
for form in ("U", "S"):
    for gv in (0, 1):
        run(f"TW3 lambda n.P dropped, F''={gv} [form {form}]", builds[(form, False)], {**base, mu2: 0, g2: gv}, SPATIAL)
        spectrum(f"TW3 form {form} F''={gv}", builds[(form, False)], {**base, mu2: 0, g2: gv}, SPATIAL)

out["known_answers_pass"] = ka_ok
out["seconds"] = round(time.time() - t0, 1)
log("KNOWN ANSWERS", "PASS" if ka_ok else "FAIL", f"({out['seconds']} s)")
fn = "dof1_linear_MUTATE.json" if MUT else "dof1_linear.json"
json.dump(out, open(fn, "w"), indent=1, default=str)
sys.exit(0 if ka_ok else 1)
