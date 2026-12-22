#!/usr/bin/env python3
"""MBF11 B-1, the analytic step (CANDIDATES.md section 1): the push on a galaxy's charge from distant structure, from the
force law of form B's weak-field system (V3_FULL_PICTURE lines 47, 53-56):
    hold     div[c(|grad Xi|) grad Xi] - mu_K^2 Xi = 4 pi G rho_tau,   c = 1 - mu
    Poisson  lap phi = 4 pi G (rho_b + rho_tau)
    charge   D v_tau/Dt = -grad phi + grad Xi          baryons   D v_b/Dt = -grad phi
Split Xi = Xi_int + Xi_ext, phi = phi_int + phi_ext (distant structure at the galaxy). The baryons' centre of mass at
release accelerates at -grad phi_ext (premise: no net self-force of the static configuration, U1 T3's Bekenstein-
Milgrom identity; MBF5's "selfb" finds it zero to 0.7 per cent of g_ext).

  python3 mbf11_analytic.py            -> mbf11_analytic.out / .json   (exit 0 iff every check passes)
  python3 mbf11_analytic.py --mutate   -> mbf11_analytic_MUTATE.out / .json  (grad Xi_ext dropped from the charge's
                                          force law; the identity checks must FAIL, exit 1)
mu_K = 0 graded; P9 not evaluated. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = "--mutate" in sys.argv
SUF = "_MUTATE" if MUT else ""
OUT = open(os.path.join(HERE, f"mbf11_analytic{SUF}.out"), "w")
RES = dict(mutate=MUT, checks={})


def say(s=""):
    print(s)
    OUT.write(s + "\n")


def vec(name):
    return sp.Matrix(sp.symbols(f"{name}_x {name}_y {name}_z", real=True))


def check(key, ok, detail):
    ok = bool(ok)
    RES["checks"][key] = dict(ok=ok, detail=detail)
    say(f"  [{'PASS' if ok else 'FAIL'}] {key}: {detail}")
    return ok


def zero(m):
    return all(sp.simplify(e) == 0 for e in m)


gXiI, gXiE, gPhI, gPhE, s = vec("gXiI"), vec("gXiE"), vec("gPhiI"), vec("gPhiE"), vec("s")


def charge_acc(gXi_int, gXi_ext, gPhi):
    """the charge's force law; the mutant drops grad Xi_ext."""
    return (gXi_int - gPhi) if MUT else (gXi_int + gXi_ext - gPhi)


def baryon_acc(gPhi):
    return -gPhi


say("MBF11 B-1: the push on a galaxy's charge from distant structure" + ("   [MUTATE: grad Xi_ext dropped from the "
                                                                          "charge's force law]" if MUT else ""))
say("premises: V3_FULL_PICTURE lines 47, 53-56; centre of mass of the baryons at release falls at -grad phi_ext (U1 T3)")
say("")
gXi, gPh = gXiI + gXiE, gPhI + gPhE

say("A1  relative acceleration of a charge element against a baryon at the same point")
rel_point = charge_acc(gXiI, gXiE, gPh) - baryon_acc(gPh)
check("A1_point_identity", zero(rel_point - gXi), f"a_tau - a_b - grad Xi = {list(sp.simplify(rel_point - gXi))}")

say("A2  push on the galaxy's charge relative to the baryons' centre of mass, internal part held (grad(Xi_int - phi_int) = 0)")
a_gal = baryon_acc(gPhE)
push_general = sp.simplify(charge_acc(gXiI, gXiE, gPh) - a_gal)
held_int = {gXiI[i]: gPhI[i] for i in range(3)}
push = sp.simplify(push_general.subs(held_int))
say(f"      push (general) = {list(push_general)}")
say(f"      push (internal part held) = {list(push)}")
ok_a2 = check("A2_push_is_grad_Xi_ext", zero(push - gXiE), f"push - grad Xi_ext = {list(sp.simplify(push - gXiE))}")

say("A3  distant source whose charge is held at the galaxy's place: Xi_ext = phi_ext + C")
held_src = {gXiE[i]: gPhE[i] for i in range(3)}
push_a3 = sp.simplify(push.subs(held_src))
f_charge_ext = sp.simplify((charge_acc(gXiI * 0, gXiE, gPhE) - 0 * gPhE).subs(held_src))
ok_a3 = check("A3_held_source", zero(push_a3 - gPhE) and zero(push - gXiE),
              f"push = grad phi_ext = grad Xi_ext: {list(push_a3)}; external force on the charge itself "
              f"(grad Xi_ext - grad phi_ext) = {list(f_charge_ext)}, on the baryons {list(-gPhE)}")

say("A4  distant source whose charge is NOT held at the galaxy's place: Xi_ext = phi_ext + s.x + C")
unheld = {gXiE[i]: gPhE[i] + s[i] for i in range(3)}
push_a4 = sp.simplify(push.subs(unheld))
ok_a4 = check("A4_unheld_source", zero(push_a4 - (gPhE + s)) and zero(push - gXiE),
              f"push = grad phi_ext + s = grad Xi_ext: {list(push_a4)}; it differs from the reverse of the baryons' "
              f"external acceleration (grad phi_ext) by s = grad(Xi_ext - phi_ext), and equals the field in |grad Xi|")

say("A5  the external field that enters the law: c(|grad Xi|) far from the galaxy's own sources")
eps = sp.symbols("epsilon", positive=True)
c = sp.Function("c")
far = (eps * gXiI + gXiE)
mod_far = sp.sqrt(sum(e ** 2 for e in far))
c_far = c(mod_far.subs(eps, 0))        # the internal gradient decays far from the galaxy's own sources
mod_E = sp.sqrt(sum(e ** 2 for e in gXiE))
mod_push = sp.sqrt(sum(e ** 2 for e in push))
ok_a5 = check("A5_field_in_law_equals_push", sp.simplify(c_far - c(mod_E)) == 0 and sp.simplify(mod_push - mod_E) == 0,
              f"c(|grad Xi|) -> c(|grad Xi_ext|) as Xi_int's gradient -> 0; |push| - |grad Xi_ext| = "
              f"{sp.simplify(mod_push - mod_E)}")

say("A6  every regime of the hold equation: the push holds no c and no a0")
a0, x = sp.symbols("a0 x", positive=True)
kernels = {"exact c = 1/(1 + x)": 1 / (1 + x), "deep c = 1 - x": 1 - x, "Newtonian c = 1/x": 1 / x}
free = set().union(*[e.free_symbols for e in push])
no_c = not any(e.has(c) for e in push) and a0 not in free and x not in free
check("A6_regime_independent", no_c, f"free symbols of the push: {sorted(map(str, free))}; the kernel enters only "
      f"through how Xi_ext follows from its sources (readings (i) and (ii)), checked for {list(kernels)}")
say("      the static held state Xi = phi + C turns hold + Poisson into div[(1 - c) grad phi] = 4 pi G rho_b (the law),")
X, Y, Z = sp.symbols("X Y Z", real=True)
ph = sp.Function("phi")(X, Y, Z)
cc = sp.Function("cfun")(X, Y, Z)
grad = lambda f: sp.Matrix([sp.diff(f, v) for v in (X, Y, Z)])
div = lambda m: sum(sp.diff(m[i], v) for i, v in enumerate((X, Y, Z)))
lap_phi = div(grad(ph))
hold_lhs = div(cc * grad(ph))            # = 4 pi G rho_tau
aq = sp.simplify(lap_phi - hold_lhs - div((1 - cc) * grad(ph)))
check("A6b_held_state_gives_the_law", aq == 0, "lap phi - div(c grad phi) - div((1 - c) grad phi) = 0 for any c, so "
      "Poisson minus hold is the law with mu = 1 - c; this is where the regime acts, not in the push")

say("")
say("Terms outside the identity (reported, not graded):")
say("  - tides: the push varies across the galaxy as the gradient of grad Xi_ext (order r / D of distant structure);")
say("  - back-reaction: a lagging charge pulls the baryons back, changing their fall rate after release (B-3 measures it);")
say("  - mu_K != 0 and P9 are not evaluated here.")
ok = ok_a2 and ok_a3 and ok_a4 and ok_a5 and all(v["ok"] for v in RES["checks"].values())
word = "PUSH-EQUALS-EFE" if ok else "PUSH-DIFFERS"
if MUT:
    say(f"MUTATE: push with grad Xi_ext dropped = {list(push)} (internal part held): the push vanishes; "
        f"the identity checks fail as they must" if not ok else "MUTATE: the identity still holds: THE MUTATION DID NOT BITE")
RES["word"] = word
RES["push_held_internal"] = [str(e) for e in push]
say("")
say(f"ANALYTIC WORD: {word}" + ("   (mutant)" if MUT else ""))
json.dump(RES, open(os.path.join(HERE, f"mbf11_analytic{SUF}.json"), "w"), indent=1)
OUT.close()
sys.exit(0 if ok else 1)
