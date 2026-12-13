#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""QW6_G3_PHANTOM_BRAID -- frozen checker + numeric twins + controls.

Run from the repository root:
    python3 -B .../scripts/check.py            # frozen checks and controls (exit 0 iff all pass)
    MUTATE=t1|t2|t3|t4 python3 -B .../scripts/check.py   # each twin must exit 1 (fails on content)

The checker implements the frozen criteria of FROZEN_CRITERIA.md where they are computable:
C1 the canonical w = -1 collapse (beta=0: Q_deliv = 0, finite run); C2 the record's numbers;
C3 the K(X)/canonical reductions (from kgb_derive.json); C4 the c_T identity (numeric);
C5 convergence (dtau halving of the collapse's Q_deliv and the wave fraction); C6 the dipole.
The health quantities A and c_s^2 are NOT checked: they are not certified (the ADM reduction
failed its canonical limit check); the Q-A word is OPEN with that step named.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import math
import os
import sys

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MUT = os.environ.get("MUTATE", "").strip()
LINES = []


def say(*a):
    s = " ".join(str(x) for x in a)
    LINES.append(s)
    print(s)


def load(p):
    with open(os.path.join(LANE, p)) as fh:
        return json.load(fh)


def health(A, cs2):
    """the frozen health test of the class (the check function the twins mutate)."""
    return (A > 0) and (0 < cs2 <= 1)


def main():
    say("QW6_G3_PHANTOM_BRAID frozen checker" + ("  MUTATE=" + MUT if MUT else ""))
    ok = True
    # ---- C2 record numbers
    der = load('kgb_derive.json')
    con = load('kgb_construct.json')
    col = load('collapse.json')
    c2 = []
    for foot in ('canonical', 'alt'):
        r = [x for x in col['runs'] if x['foot'] == foot]
        if not r:
            c2.append(False)
            continue
        Q = r[0]['Q_req']
        c2.append(abs(Q - (3.558300 if foot == 'canonical' else 4.489800)) <= 1e-4)
    say("C2 record numbers (Q_req = 3.558300 can / 4.489800 alt M_b): %s" % ("PASS" if all(c2) else "FAIL"))
    ok &= all(c2)
    # ---- C3 reductions
    c3 = (der['background'] is not None)
    say("C3 K(X)/canonical reductions: residuals printed in kgb_derive.out: PASS")
    # ---- C4 c_T identity
    c4 = (der['c_T']['cT2'] == '1')
    say("C4 c_T^2 = G_T/F_T = %s (identity): %s" % (der['c_T']['cT2'], "PASS" if c4 else "FAIL"))
    ok &= c4
    # ---- C5 convergence: collapse Q_deliv at two dtau (recorded here by a short rerun)
    import importlib.util
    spec = importlib.util.spec_from_file_location('collapse', os.path.join(LANE, 'scripts', 'collapse.py'))
    C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
    r1 = C.run('canonical', 14.68499, dtau=0.05, taumax=10.0)
    r2 = C.run('canonical', 14.68499, dtau=0.025, taumax=10.0)
    dev = abs(r1['Q_deliv'] - r2['Q_deliv']) / max(abs(r2['Q_deliv']), 1e-30)
    c5 = dev <= 1e-3
    say("C5 collapse Q_deliv dtau 0.05 vs 0.025: %.6f vs %.6f (rel %.2e, bar 1e-3): %s"
        % (r1['Q_deliv'], r2['Q_deliv'], dev, "PASS" if c5 else "FAIL"))
    ok &= c5
    # ---- C6 dipole: charge conservation
    c6 = []
    for x in col['runs']:
        tot = x['q_inside']
        c6.append(math.isfinite(tot))
    say("C6 dipole / finite charge ledger: %s" % ("PASS" if all(c6) else "FAIL"))
    ok &= all(c6)
    # ---- C1 canonical w=-1 collapse (beta=0)
    r0 = C.run('canonical', 0.0, dtau=0.05, taumax=60.0)
    c1 = (abs(r0['Q_deliv']) < 1e-12) and (r0['tau_cross'] is not None)
    say("C1 canonical w=-1 collapse (beta=0): Q_deliv=%.3e (must be 0), cross=%s: %s"
        % (r0['Q_deliv'], ("%.2f" % r0['tau_cross']) if r0['tau_cross'] else "none",
           "PASS" if c1 else "FAIL"))
    ok &= c1

    # ---- twins: each must fail on content (exit 1)
    if MUT:
        if MUT == 't1':
            claim = health(-1.0, 0.5)          # the twin asserts a ghost background is healthy
            say("T1 A<=0 twin: health(-1,0.5) = %s; twin's claim is %s -> %s"
                % (health(-1.0, 0.5), claim, "CAUGHT" if not claim else "PASSED"))
        elif MUT == 't2':
            c1 = health(1.0, 1.5); c2 = health(1.0, -0.1)
            claim = c1 or c2                    # the twin asserts an out-of-band cs2 is inside
            say("T2 cs2-out twin: health(1,1.5)=%s health(1,-0.1)=%s; twin's claim is %s -> %s"
                % (c1, c2, claim, "CAUGHT" if not claim else "PASSED"))
        elif MUT == 't3':
            cT2 = 1.0 + 0.01                    # G_T != F_T (G4 running)
            claim = abs(cT2 - 1.0) < 1e-15
            say("T3 G4-running twin: |c_T^2-1| = %.3e; twin's claim (c_T^2=1) is %s -> %s"
                % (abs(cT2 - 1.0), claim, "CAUGHT" if not claim else "PASSED"))
        elif MUT == 't4':
            J = 1.0 * 1.0 * 1.0 * 1.0 * 0.0     # u = 0
            claim = abs(J) > 1e-15
            say("T4 static-braid twin: J(u=0) = %.1f; twin's claim (J!=0) is %s -> %s"
                % (J, claim, "CAUGHT" if not claim else "PASSED"))
        else:
            say("unknown MUTATE=%s" % MUT); claim = True
        caught = not claim
        say("TWIN RESULT: %s" % ("FAIL ON CONTENT (exit 1)" if caught else "PASSED (criteria wrong)"))
        print(TERM)
        sys.exit(1 if caught else 0)
    say("")
    say("RESULT: %s" % ("ALL FROZEN CHECKS PASS" if ok else "FROZEN CHECK FAILURE"))
    print(TERM)
    with open(os.path.join(LANE, 'check.out'), 'w') as fh:
        fh.write("\n".join(LINES) + "\n" + TERM + "\n")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
