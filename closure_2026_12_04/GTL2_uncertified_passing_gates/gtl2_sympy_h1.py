#!/usr/bin/env python3
"""GTL2 hypothesis H1 (G5): the O(epsilon) Psi equation of the record's reduced Lagrangian has no P-sector term.

Executes the record's own expression lines of rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.py read at the pinned
commit (git show), expands (Phi, Psi, P) -> epsilon (phi, psi, p) to second order, and compares the epsilon^2 part with
the lane's written quadratic Lagrangian L2 (the same string the Lean file is built from). Three stiffness cases: the
record's raw (gamma_L/2)(D.P)^2, a generic F with F(0) = F'(0) = 0 (c2 S^2 + c3 S^3, the blend's class), and a twin
with a planted P Psi' coupling that must fail. Lambda = mu_K = 0 as in the record's O(GM) expansion (w1_ppn.py line 96);
the mu_K term's Psi-independence at second order is checked and reported, the Lambda term is reported as a background
term the record bounds separately.
Run: nice -n 15 python3 gtl2_sympy_h1.py [--mutate]
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import subprocess, sys, hashlib, json, os
import sympy as sp

PIN = "38e43279fa41ac1426fe07b412bdadef81271d9f"
SRC = "rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.py"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv
# the quadratic Lagrangian the Lean file uses (jet variables: phid = Phi', psid = Psi', P, Pd = P', s = stiffness)
L2_STRING = "r**2*(psid**2 - 2*phid*psid)/(2*K) + r**2*(P*phid - K*P**2/2) - s*r**2*(Pd + 2*P/r)**2/2"
LINES = [27, 28, 29, 30, 31, 34, 35, 36, 39, 40, 44, 45, 46, 47, 48, 49, 50]

raw = subprocess.run(["git", "show", f"{PIN}:{SRC}"], cwd=ROOT, capture_output=True, check=True).stdout
text = raw.decode().split("\n")
sha = hashlib.sha256(raw).hexdigest()
OUT = []


def P_(s):
    print(s, flush=True); OUT.append(s)


P_(f"GTL2 H1 sympy check{' [MUTATE: planted P Psi coupling]' if MUT else ''}")
P_(f"source {SRC} @ {PIN[:10]} sha256 {sha}")
code = "\n".join(text[i - 1] for i in LINES)
for i in LINES:
    P_(f"  L{i}: {text[i - 1]}")
ns = {"sp": sp, "MUT": False}
exec(code, ns)   # the record's own expression lines, unchanged

r, G, Lst, eps, Lam, muK = (ns[k] for k in ("r", "G", "Lst", "eps", "Lam", "muK"))
Phi, Psi, Pr, K, gL = ns["Phi"], ns["Psi"], ns["Pr"], ns["K"], ns["gL"]
phi, psi, p = sp.Function("phi")(r), sp.Function("psi")(r), sp.Function("p")(r)
phid, psid, Pd, PP, s, c2, c3 = sp.symbols("phid psid Pd P s c2 c3")
JET = {sp.Derivative(phi, r): phid, sp.Derivative(psi, r): psid, sp.Derivative(p, r): Pd}


def quad(L, zero_bg=True):
    sub = {Phi: eps * phi, Psi: eps * psi, Pr: eps * p}
    if zero_bg:
        sub.update({Lam: 0, muK: 0})
    e = L.subs(sub).doit()
    ser = sp.series(e, eps, 0, 3).removeO()
    c = [sp.simplify(ser.coeff(eps, n)) for n in range(3)]
    return c


def jet(e):
    e = sp.expand(e)
    for k, v in JET.items():
        e = e.subs(k, v)
    return e.subs({p: PP, phi: sp.Symbol("phi0"), psi: sp.Symbol("psi0")})


L2 = sp.sympify(L2_STRING, locals={"r": r, "K": K, "phid": phid, "psid": psid, "P": PP, "Pd": Pd, "s": s})
results = {}
Smod, L_GR = ns["Smod"], ns["L_GR"]
pre = r ** 2 * sp.exp(Phi - 3 * Psi)
L_P_raw = ns["L_P"]
L_P_F = pre * (sp.exp(2 * Psi) * Pr * sp.diff(Phi, r) - ns["Wfun"](ns["uP"]) - (c2 * Smod ** 2 + c3 * Smod ** 3))
cases = [("raw stiffness (gamma_L/2)(D.P)^2", L_GR + L_P_raw, {s: gL}),
         ("generic F, F(0) = F'(0) = 0 (blend class)", L_GR + L_P_F, {s: 2 * c2})]
if MUT:
    cases = [("TWIN planted r^2 P Psi'", L_GR + L_P_raw + r ** 2 * Pr * sp.diff(Psi, r), {s: gL})]
allok = True
for name, L, sv in cases:
    c0, c1, c2q = quad(L)
    diff = sp.simplify(jet(c2q) - L2.subs(sv))
    has_psi0 = sp.Symbol("psi0") in jet(c2q).free_symbols
    ok = (c0 == 0) and (c1 == 0) and (diff == 0) and not has_psi0
    allok &= ok
    P_(f"{name}: eps^0 {c0}, eps^1 {c1}; eps^2 - L2 = {diff}; undifferentiated Psi in eps^2 part: {has_psi0} -> {'H1 HOLDS' if ok else 'H1 FAILS'}")
    # the linearised Psi equation from the record's EL operator on the eps^2 part
    EPsi = sp.simplify(ns["EL"](c2q, psi))
    target = -sp.diff(r ** 2 * (sp.diff(psi, r) - sp.diff(phi, r)), r) / K
    d2 = sp.simplify(EPsi - target)
    P_(f"   linearised Psi equation (record's EL operator) minus -(r^2 (psi' - phi'))'/K = {d2}")
    allok &= (d2 == 0) if not MUT else True
    results[name] = dict(eps0=str(c0), eps1=str(c1), diff_vs_L2=str(diff), psi_free=not has_psi0, psi_eq_residual=str(d2), ok=bool(ok))

if not MUT:
    LKQ = ns["L_KQ"]
    ckq = quad(LKQ, zero_bg=False)
    kq2 = jet(ckq[2])
    P_(f"mu_K term at eps^2: {sp.simplify(kq2)}; undifferentiated Psi present: {sp.Symbol('psi0') in kq2.free_symbols}")
    cl = quad(ns["L_LAM"], zero_bg=False)
    P_(f"Lambda term at eps^1: {sp.simplify(jet(cl[1]))} (a background Psi source; the record sets Lambda = 0 at O(GM) and bounds it separately)")
    results["muK_eps2_psi_free"] = sp.Symbol("psi0") not in kq2.free_symbols

verdict = ("TWIN BITES (H1 comparison fails)" if not allok else "TWIN DOES NOT BITE") if MUT else ("H1 HOLDS on both stiffness cases" if allok else "H1 FAILS")
P_(verdict)
tag = "_MUTATE" if MUT else ""
json.dump(dict(pin=PIN, source=SRC, sha256=sha, lines=LINES, L2=L2_STRING, results=results, verdict=verdict),
          open(os.path.join(HERE, f"gtl2_sympy_h1{tag}.json"), "w"), indent=1)
open(os.path.join(HERE, f"gtl2_sympy_h1{tag}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if (allok != MUT) else 1)
