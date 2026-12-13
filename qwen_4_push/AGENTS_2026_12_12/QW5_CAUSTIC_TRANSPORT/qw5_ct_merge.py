#!/usr/bin/env python3
"""QW5_CAUSTIC_TRANSPORT / qw5_ct_merge.py

Assembles QW5_CAUSTIC_TRANSPORT_results.json from this lane's committed captures:
_scratch/qw5_ct_theory.json, _scratch/qw5_ct_record.json, _scratch/qw5_ct_dist.json,
qw5_ct_build.out, qw5_ct_axioms.out, qw5_ct_twins.out (Lean) and qw5_ct_twins_py.out.
No number is invented: every value is read from a capture printed by a committed script.

Verdict rule (FROZEN_CRITERIA.md section 6, applied literally): CAUSTIC TRANSPORT
PROVED (scope) iff P1-P9 PASS and P10 PASS, with the scope stated exactly as frozen.  The
supplementary exact identities D1-D4 (S2 and S3c) are also required here: if one of them
failed, no word would be written.

Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCR = os.path.join(HERE, "_scratch")


def load(name):
    return json.load(open(os.path.join(SCR, name)))


theory = load("qw5_ct_theory.json")
record = load("qw5_ct_record.json")
dist = load("qw5_ct_dist.json")
build = open(os.path.join(HERE, "qw5_ct_build.out")).read() if os.path.exists(
    os.path.join(HERE, "qw5_ct_build.out")) else ""
twin_lean = open(os.path.join(HERE, "qw5_ct_twins.out")).read() if os.path.exists(
    os.path.join(HERE, "qw5_ct_twins.out")) else ""
twin_py = open(os.path.join(HERE, "qw5_ct_twins_py.out")).read() if os.path.exists(
    os.path.join(HERE, "qw5_ct_twins_py.out")) else ""
axioms = open(os.path.join(HERE, "qw5_ct_axioms.out")).read() if os.path.exists(
    os.path.join(HERE, "qw5_ct_axioms.out")) else ""

TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")

# ---- the checks, by their printed names
checks = {}
for src, pre in ((theory, "P"), (record, "P"), (dist, "D")):
    for k, v in src.items():
        if isinstance(v, dict) and "pass_" in v:
            checks[k] = dict(measured=v["measured"], threshold=v["threshold"],
                             pass_=bool(v["pass_"]), extra=v.get("extra", ""))
# ---- P10 from the Lean build capture
def find(pat, txt, cast=str, default=None):
    m = re.search(pat, txt)
    return cast(m.group(1)) if m else default


p10 = {}
p10["build_ok"] = "QW5_CAUSTIC_TRANSPORT BUILD OK" in build
p10["module_lines"] = [ln for ln in build.splitlines() if ln.startswith(("QW5CT_Core ", "QW5CT_Witness "))]
p10["errors"] = sum(int(find(r"errors (\d+)", ln, int, 1)) for ln in p10["module_lines"])
p10["sorry_warnings"] = sum(int(find(r"sorry-warnings (\d+)", ln, int, 1)) for ln in p10["module_lines"])
p10["axiom_summary"] = find(r"(AUDIT .*non-standard \d+)", axioms, str, "missing")
p10["axioms_standard"] = bool(p10["axiom_summary"]) and p10["axiom_summary"].endswith("non-standard 0")
p10["twins_lean"] = find(r"twins failing as required: (\d+/\d+)", twin_lean, str, "missing")
p10["controls_lean"] = find(r"controls compiling as required: (\d+/\d+)", twin_lean, str, "missing")
p10["twins_py"] = find(r"twins failing as required: (\d+/\d+)", twin_py, str, "missing")
p10["controls_py"] = find(r"controls passing: (\d+/\d+)", twin_py, str, "missing")
p10["anchors_unchanged"] = "before = after: True" in (
    open(os.path.join(HERE, "qw5_ct_anchors.out")).read()
    if os.path.exists(os.path.join(HERE, "qw5_ct_anchors.out")) else "")
p10["pass_"] = (p10["build_ok"] and p10["errors"] == 0 and p10["sorry_warnings"] == 0
                and p10["axioms_standard"]
                and p10["twins_lean"] == "4/4" and p10["controls_lean"] == "4/4"
                and p10["twins_py"] == "4/4" and p10["controls_py"] == "4/4"
                and p10["anchors_unchanged"])
checks["P10 Lean build, axioms, twins, controls, anchors"] = dict(
    measured=(f"modules {len(p10['module_lines'])} with errors {p10['errors']} and sorry-warnings "
              f"{p10['sorry_warnings']}; {p10['axiom_summary']}; Lean twins {p10['twins_lean']}, "
              f"controls {p10['controls_lean']}; Python twins {p10['twins_py']}, controls "
              f"{p10['controls_py']}; anchors unchanged {p10['anchors_unchanged']}"),
    threshold="zero errors, zero sorry, axioms exactly [propext, Classical.choice, Quot.sound], "
              "twins 4/4 fail, controls 4/4 compile, anchors unchanged, BUILD OK",
    pass_=bool(p10["pass_"]), extra="")

names = sorted(checks)
failed = [n for n in names if not checks[n]["pass_"]]
word = "CAUSTIC TRANSPORT PROVED (scope)" if not failed else "OPEN (exact step)"
if failed:
    first = failed[0]
    open_step = (f"the check '{first}' failed: measured {checks[first]['measured']} against "
                 f"{checks[first]['threshold']}")
else:
    open_step = None

scope = ("finite shell measure (D1/D2), C^1 and indicator tests, per-shell mass conservation; "
         "the refinement limit of the device measure (D2 with N -> infinity) is named OPEN and "
         "is not used by any statement or number of this lane.")

identity = ("d_t mu + d_r (v mu) = 0 in D'((0,inf) x (t0,t1)) for the finite shell measure "
            "mu_t = sum_i m_i delta_{r_i(t)}: for every zeta in C_c^1((t0,t1)) and psi in C^1, "
            "-int zeta'(t) <mu_t, psi> dt = int zeta(t) <mu_t, v psi'> dt.  Its exact discrete "
            "content is the count ledger Q_{k+1} - Q_k = q_in,k - q_out,k (S3a, inclusive tie), "
            "equivalently the jump formula dQ/dt = sum_i m_i sigma_i delta(t - t_i), "
            "sigma_i = sign(R' - r_i') (S3c), a tangential fold shell contributing no atom.")

verdict = dict(word=word, open_step=open_step, scope=scope,
               rule="FROZEN_CRITERIA.md section 6: PROVED (scope) iff P1-P9 PASS and P10 PASS; "
                    "the exact identities D1-D4 (S2, S3c) are required in addition and all pass",
               lean_carries=["S1: pairing_change_mvt, pairing_transport",
                             "S2: shell_weak_form, pairing_weak_form",
                             "S3a: ledger_exact, ledger_telescope, single_crossing_in, single_crossing_out",
                             "S3b: single_crossing_in, single_crossing_out",
                             "S3c: shell_jump_leaving, shell_jump_entering, shell_no_jump_inside, "
                             "shell_no_jump_outside, shell_jump_any, ledger_jumps",
                             "S4a/S4b: no_density_at_fold (the atom is the def pairing)",
                             "S4c: band_density_divergence"],
               certificate_carries=["S4d: qw5_ct_theory.py P5 (exact cusp formula on the exact "
                                    "quadratic map, hypothesis A != 0 as frozen section 7.3)"],
               adopts="nothing; writes no gate word; regrades no lane")

out = dict(lane="QW5_CAUSTIC_TRANSPORT", wave="2026-12-12",
           identity=identity,
           checks=checks,
           P1_rows=theory.get("P1_rows"), P2_rows=theory.get("P2_rows"),
           P4_rows=theory.get("P4_rows"), P5_rows=theory.get("P5_rows"),
           P6_rows=theory.get("P6_rows"), P9_rows=theory.get("P9_rows"),
           P3_rows=record.get("P3_rows"), P7_rows=record.get("P7_rows"),
           P8_rows=record.get("P8_rows"),
           D1_rows=dist.get("D1_rows"), D2_rows=dist.get("D2_rows"),
           D2b_rows=dist.get("D2b_rows"), D3_rows=dist.get("D3_rows"),
           D4_rows=dist.get("D4_rows"),
           P10=p10, verdict=verdict,
           termination=TERMINATION)
path = os.path.join(HERE, "QW5_CAUSTIC_TRANSPORT_results.json")
json.dump(out, open(path, "w"), indent=1)
print(f"{path}: {len(checks)} checks, {len(failed)} failed")
print(f"word: {word}")
if open_step:
    print(f"open step: {open_step}")
print(TERMINATION)
sys.exit(0 if not failed else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
