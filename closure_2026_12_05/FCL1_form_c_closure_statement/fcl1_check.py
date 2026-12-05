#!/usr/bin/env python3
"""FCL1 check: every [Fnn] quote of FORM_C_CLOSURE_STATEMENT.md is verbatim (whitespace-normalised) in its attributed
file at a pinned origin commit and verbatim in the statement; every id in the statement has a check and every check's id
is in the statement.
  python3 -I -B fcl1_check.py            -> fcl1_check.out
  python3 -I -B fcl1_check.py --mutate   -> fcl1_check_MUTATE.out (every quote altered; every check must fail)
Computes nothing new; adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import os, re, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
PIN = "3f92025ac329b95864ab9616f78106f93f4a58b6"          # origin/main after FMC6 (2026-12-05)
DOC = os.path.join(HERE, "FORM_C_CLOSURE_STATEMENT.md"); MUT = "--mutate" in sys.argv; OUT = []; N = [0, 0]
def P(s): print(s); OUT.append(s)
def git_show(path):
    r = subprocess.run(["git", "show", f"{PIN}:{path}"], cwd=REPO, capture_output=True, text=True)
    if r.returncode: raise SystemExit(f"cannot read {path} at {PIN[:10]}: {r.stderr.strip()}")
    return r.stdout
JCL = "closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md"
JSS = "closure_2026_12_03/JSS1_joint_ingredient_screen/RESULT.md"
AEK = "closure_2026_11_28/AEK1_aether_kinetic_law_frame/FROZEN_CRITERIA.md"
F2 = "closure_2026_12_05/FMC2_law_clock_on_the_web/RESULT.md"; F3 = "closure_2026_12_05/FMC3_form_c_phantom_charge_compensation/RESULT.md"
F4 = "closure_2026_12_05/FMC4_law_on_a_constraint_defined_clock/RESULT.md"; F5 = "closure_2026_12_05/FMC5_keep_out_keys_health_and_hysteresis/RESULT.md"
F6 = "closure_2026_12_05/FMC6_kids_line_for_form_c_layouts/RESULT.md"
Q = [("F01", JCL, "**The joint is CLOSED in the member sense: it is NOT CONSTRUCTIBLE in form B's action family.**"),
     ("F02", JSS, "sigma's conserved charge is the phantom itself"),
     ("F03", F2, "the law-clock's linear equation is d_t(a^3 rho_Q) = 0"),
     ("F04", F4, "**Overall word (C1): EMPTY**, first failing question **Q1**"),
     ("F05", F4, "**The cuscuton's stiffness is the cosmos's.**"),
     ("F06", AEK, "CLOSED (fails) if the key's quadratic term on u has the AKD1 weight R > 1 at z 3400 or 1100"),
     ("F07", F2, "V0'S BARRIER FLIPS THE CLOCK'S A^2 SIGN AT z = 0.0097"),
     ("F08", F5, "**Would-be overall word, both footings: EMPTY, first failing part = Part 4 (hysteresis).**"),
     ("F09", F5, "the step's plateau forms around the cold field, so no gradient reaches it."),
     ("F10", F3, "**Under D1-D6: W1 [canonical, mu_K 0.1]: NOT BYPASSED: THE COMPENSATION CUTS THE LAW INSIDE 3 Mpc.**"),
     ("F11", JSS, "**FAILS AT N2 / FAILS AT N2** (N1 met)"),
     ("F12", F5, "the cold field leads the collapse and no key acting through a rising plateau can remove it.")]
Q += [Q6 for Q6 in []]   # FMC6 quotes are appended below the placeholder when the statement is completed
FMC6_Q = [("F13", F6, "KiDS asks for rule 6's structure."), ("F14", F6, "Lensing alone does not need the law.")]
Q += FMC6_Q
norm = lambda s: re.sub(r"\s+", " ", s)
doc = open(DOC).read(); docn = norm(doc)
def in_doc(s): return any(v in doc or norm(v) in docn for v in (s, s.replace("|", r"\|")))
P(f"FCL1 check {'(MUTATE twin)' if MUT else ''}: {len(Q)} quotes against origin {PIN[:10]}")
cache = {}
for qid, path, s in Q:
    src = cache.setdefault(path, git_show(path)); t = (s + " ~planted~") if MUT else s
    oks = t in src or norm(t) in norm(src); okd = in_doc(t); ok = oks and okd; N[0] += ok; N[1] += 1
    P(f"  [{qid}] {'PASS' if ok else 'FAIL'}  source {oks}, statement {okd}  ({path})")
ids_doc = set(re.findall(r"\[(F\d\d)\]", doc)); ids_q = {q[0] for q in Q}; okid = ids_doc == ids_q and not MUT
P(f"  ids: statement {len(ids_doc)}, checked {len(ids_q)}; missing {sorted(ids_doc - ids_q)}, unused {sorted(ids_q - ids_doc)} -> {'PASS' if okid else 'FAIL'}")
N[0] += okid; N[1] += 1
okall = (N[0] == N[1]) if not MUT else (N[0] == 0)
P(f"RESULT: {N[0]} of {N[1]} checks pass" + (" (MUTATE twin: every check must FAIL)" if MUT else "")); P(f"CHECK: {'PASS' if okall else 'FAIL'}")
open(os.path.join(HERE, "fcl1_check_MUTATE.out" if MUT else "fcl1_check.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if okall else 1)
