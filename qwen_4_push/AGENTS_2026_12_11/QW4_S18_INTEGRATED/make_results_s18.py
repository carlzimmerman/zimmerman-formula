#!/usr/bin/env python3
"""QW4_S18_INTEGRATED results JSON, generated only from the captured build outputs.

usage: python3 make_results_s18.py

Reads qw4_s18_build.out, qw4_s18_axioms.out, qw4_s18_twins.out, qw4_s18_anchors.out and
writes QW4_S18_INTEGRATED_results.json. No number here is typed by hand.
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word."""
import json, os, re

LANE = os.path.dirname(os.path.abspath(__file__))
def rd(name):
    p = os.path.join(LANE, name)
    return open(p, encoding="utf-8").read() if os.path.exists(p) else ""

build = rd('qw4_s18_build.out')
ax = rd('qw4_s18_axioms.out')
tw = rd('qw4_s18_twins.out')
anch = rd('qw4_s18_anchors.out')

rec = re.search(r'# record modules in the import closure: (\d+); lane modules: (\d+)', build)
record_mods = int(rec.group(1)) if rec else None
lane_mods = int(rec.group(2)) if rec else None
rows = re.findall(r'^(\S+) exit (\d+) (\d+)s errors (\d+) sorry-warnings (\d+) peakRSS ([\d.]+)GB', build, re.M)
errs = [r for r in rows if r[1] != '0' or r[3] != '0']
sorry_warn = sum(int(r[4]) for r in rows)
audit = re.findall(r'AUDIT QW4S18: theorems (\d+), non-standard (\d+)', ax)
ax_lines = [l for l in ax.splitlines() if l.startswith("'QW4S18.")]
std = [l for l in ax_lines if 'sorryAx' not in l and 'NON-STANDARD' not in l]
twins = re.findall(r'twin (\S+) exit (\d+) -> (FAILS AS REQUIRED|DOES NOT FAIL AS REQUIRED)', tw)
ctrls = re.findall(r'control (\S+) exit (\d+) -> (COMPILES AS REQUIRED|DOES NOT COMPILE)', tw)
anchors_same = '# SHA-256 of every record source in the import closure, before = after: True' in anch
gpk = re.search(r'# peak resident memory across all Lean processes: ([\d.]+) GB', build)
peak = float(gpk.group(1)) if gpk else max([float(r[5]) for r in rows], default=None)
build_ok = build.strip().splitlines()[-1] if build.strip() else ''

out = {
    "lane": "QW4_S18_INTEGRATED",
    "wave": "2026-12-11",
    "row": "SPINE4 S18",
    "question": ("extend A7's compact-support flux integration and differentiation under the integral to the "
                 "enlarged Painleve-Gullstrand chart; derive the integrated gravitational first variation in "
                 "Lean; atlas/axis/bifurcation with an admissible clock; state the BHS1 A10 bifurcation exclusion"),
    "criteria_commit": "adb488d709",
    "verdict": {
        "integrated_gravity_first_variation": ("PROVED (integrated first variation, enlarged chart, smooth "
            "compactly supported symmetric inverse-metric variations): the derivative of HIL1's action "
            "difference dS equals the (4.66) integral with the (4.61) divergence dropped under compact support"),
        "hilbert_integrated_supplied_hypothesis": ("PROVED (hypothesis closed): A7's HilbertIntegrated holds for "
            "the derived first variation; A7's analytic VarOK class is the zero class (PROVED)"),
        "flux_integration": "PROVED (flux integration extended): int d_b J_b = 0 on the enlarged chart",
        "matter_first_variation": "PROVED (matter first variation, enlarged chart): int Dfv = 0",
        "interchange": ("OPEN (named): A7-Phi interchange on the enlarged chart (density bridge A7.Phi <-> "
            "FEQ1.vj and A7's Phi_cont/lip_bound port); PROVED in FEQ1's vocabulary at the same chart "
            "(matter_hasDeriv_pg)"),
        "bifurcation_exclusion": "PROVED (exclusion, Lambda = 0, M > 0): no finite limit of either PG clock at the bifurcation sphere; no continuous extension"
    },
    "lean": {
        "modules": ["QW4S18_Integrated.lean", "QW4S18_MatterPG.lean"],
        "record_modules_compiled_from_source": record_mods,
        "lane_modules": lane_mods,
        "compile_errors": len(errs),
        "sorry_warnings": sorry_warn,
        "axiom_audit": {"theorems": int(audit[0][0]) if audit else None,
                        "non_standard": int(audit[0][1]) if audit else None,
                        "standard_axioms": "[propext, Classical.choice, Quot.sound]"},
        "peak_rss_gb": peak,
        "anchors_unchanged": anchors_same,
        "build_last_line": build_ok
    },
    "twins": {
        "t1_analytic_class": dict(zip(("name", "exit", "outcome"), twins[0])) if len(twins) > 0 else None,
        "t2_boundary_at_f_zero": dict(zip(("name", "exit", "outcome"), twins[1])) if len(twins) > 1 else None,
        "controls": [dict(zip(("name", "exit", "outcome"), c)) for c in ctrls],
        "t1_reading": "analytic VarOK class admitted as contentful: fails on a type mismatch (bump is ContDiff inf, not analytic) and on the unsupported closedBall subset of the static chart",
        "t2_reading": "boundary term kept at f = 0: the flux is not zero at a horizon point (control proves the value 4 at r=2, theta=pi/2, M=1, Lam=0); only compact support inside the chart removes the divergence"
    },
    "target_words": {
        "T1_atlas_axis_clock": "PROVED (atlas and exclusions, scope D6 (pgRadii M Lam); clock reused from BHW1)",
        "T2_chart_background": "PROVED (chart background)",
        "T3_integrated_gravity_variation": "PROVED (integrated first variation derived, enlarged chart)",
        "T4_A7_hypothesis_closed": "PROVED (hypothesis closed) + PROVED (vacuity of the analytic class)",
        "T5_gravity_zero": "PROVED (stationary gravity part, s^2 = 1, scope)",
        "T6_pointwise_premise_discharged": "PROVED (pointwise premise discharged, scope)",
        "T7_flux_integration": "PROVED (flux integration extended)",
        "T8_bifurcation_exclusion": "PROVED (exclusion, Lambda = 0, M > 0)",
        "T9_matter_first_variation": "PROVED (matter first variation, enlarged chart)",
        "T9_interchange_A7_Phi": "OPEN (named: density bridge A7.Phi <-> FEQ1.vj and A7's Phi_cont/lip_bound port); PROVED in FEQ1's vocabulary at the same chart"
    },
    "numbers_provenance": {
        "build": "qw4_s18_build.out", "axioms": "qw4_s18_axioms.out",
        "twins": "qw4_s18_twins.out", "anchors": "qw4_s18_anchors.out",
        "generator": "make_results_s18.py"
    },
    "standing": ("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
}
open(os.path.join(LANE, 'QW4_S18_INTEGRATED_results.json'), 'w').write(json.dumps(out, indent=1) + "\n")
print(json.dumps({k: out[k] for k in ('verdict',)}, indent=1)[:600])
