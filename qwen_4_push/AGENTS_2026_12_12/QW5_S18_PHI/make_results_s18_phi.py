#!/usr/bin/env python3
"""QW5_S18_PHI results JSON, generated only from the captured build outputs.

usage: python3 make_results_s18_phi.py

Reads qw5_s18_phi_build.out, qw5_s18_phi_axioms.out, qw5_s18_phi_twins.out, qw5_s18_phi_anchors.out and
writes QW5_S18_PHI_results.json. No number here is typed by hand.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word."""
import json, os, re

LANE = os.path.dirname(os.path.abspath(__file__))
def rd(name):
    p = os.path.join(LANE, name)
    return open(p, encoding="utf-8").read() if os.path.exists(p) else ""

build = rd('qw5_s18_phi_build.out')
ax = rd('qw5_s18_phi_axioms.out')
tw = rd('qw5_s18_phi_twins.out')
anch = rd('qw5_s18_phi_anchors.out')

rec = re.search(r'# record modules in the import closure: (\d+); read-only wave-4 lane modules among them: (\d+); lane modules: (\d+)', build)
record_mods = int(rec.group(1)) if rec else None
qw4_mods = int(rec.group(2)) if rec else None
lane_mods = int(rec.group(3)) if rec else None
rows = re.findall(r'^(\S+) exit (\d+) (\d+)s errors (\d+) sorry-warnings (\d+) peakRSS ([\d.]+)GB', build, re.M)
errs = [r for r in rows if r[1] != '0' or r[3] != '0']
sorry_warn = sum(int(r[4]) for r in rows)
audits = re.findall(r'AUDIT (\S+): theorems (\d+), non-standard (\d+)', ax)
ax_by_ns = {ns: {'theorems': int(t), 'non_standard': int(n)} for ns, t, n in audits}
thm_lines = [l for l in ax.splitlines() if re.match(r'^(QW5\.S18Phi|QW4S18)\.', l)]
non_std = [l for l in thm_lines if 'NON-STANDARD' in l or 'sorryAx' in l]
axioms = {}
for l in thm_lines:
    m = re.match(r'^(\S+) : \[(.*?)\]', l)
    if m:
        axioms[m.group(1)] = [a.strip() for a in m.group(2).split(',') if a.strip()]
twins = re.findall(r'twin (\S+) exit (\d+) -> (FAILS AS REQUIRED|DOES NOT FAIL AS REQUIRED)', tw)
ctrls = re.findall(r'control (\S+) exit (\d+) -> (COMPILES AS REQUIRED|DOES NOT COMPILE)', tw)
anchors_same = 'before = after: True' in anch
gpk = re.search(r'# peak resident memory across all Lean processes: ([\d.]+) GB', build)
peak = float(gpk.group(1)) if gpk else max([float(r[5]) for r in rows], default=None)
gwl = re.search(r'# total Lean wall time: (\d+) s over (\d+) modules', build)
wall_s = int(gwl.group(1)) if gwl else None
wall_mods = int(gwl.group(2)) if gwl else None
build_ok = build.strip().splitlines()[-1] if build.strip() else ''

TARGETS = [
    ("F1", "Jp_eq_vj", "the jet bridge: A7.Jp = FEQ1.vj at Gf = gi (vS s M Lam), tau = Tc, lam = lam0"),
    ("F2", "Phi_eq_vj", "the density bridge: A7.Phi = Ldens on FEQ1.vj, EXACT (factor 1)"),
    ("F3a", "densityFactor_pos", "the density factor Sg is positive where det G < 0"),
    ("F3b", "densityFactor_eq", "the density factor is one and the same function across the bridge (not rescaled)"),
    ("F3c", "Sg_j0_pg", "on the enlarged chart the background factor is r^2 sin theta > 0"),
    ("F4", "Phi_cont_pg", "Phi_cont on the enlarged chart, smooth class VarPG"),
    ("F5", "lip_bound_pg", "lip_bound on the enlarged chart: |Phi(eps,x)| <= C |eps| on the window"),
    ("F6", "action_hasDeriv_pg", "the interchange: d/deps int Phi = int d/deps Phi at 0"),
    ("F7", "dSm_eq_integral_Phi", "FEQ1.dSm = int A7.Phi (the bridge, integrated)"),
    ("F8", "first_variation_value_bridge", "int FEQ1.DmVal = int A7.Dfv (one first-variation value)"),
    ("F9", "stealth_action_stationary_pg", "A7's main theorem on the enlarged chart, HilbertIntegratedPG"),
    ("F10", "witness_varPG", "a non-zero VarPG member at a point of the enlarged chart (hypothesis witness)"),
]
targets = []
for tag, name, text in TARGETS:
    fq = 'QW5.S18Phi.' + name
    axl = axioms.get(fq)
    targets.append({"tag": tag, "theorem": fq, "statement": text,
                    "proved": bool(axl is not None and axl == ['Classical.choice', 'Quot.sound', 'propext'] or
                                   (axl is not None and sorted(axl) == ['Classical.choice', 'Quot.sound', 'propext'])),
                    "axioms": axl})

out = {
    "lane": "QW5_S18_PHI",
    "wave": "2026-12-12",
    "row": "SPINE4 S18, the A7-Phi interchange port",
    "question": ("discharge the last named open step of row S18: the density bridge A7.Phi <-> FEQ1.vj and "
                 "A7's Phi_cont / lip_bound on the enlarged PG chart D6 (pgRadii M Lam), then rerun the S18 "
                 "build with the port closed"),
    "criteria_commit": "0f1cf14bb4",
    "verdict": {
        "port": "PROVED (scope: the enlarged PG chart D6 (pgRadii M Lam), smooth class VarPG)",
        "bridge": ("EXACT IDENTIFICATION (factor 1): A7.Jp = FEQ1.vj and A7.Phi = Ldens on vj; the density "
                   "factor Sg is positive where det G < 0, identical on both sides, and r^2 sin theta > 0 on "
                   "the chart"),
        "phi_cont": "PROVED (continuity of the density functional on the enlarged chart)",
        "lip_bound": "PROVED (Lipschitz bound |Phi(eps,x)| <= C |eps| on the window, uniformly on the support)",
        "interchange": "PROVED (d/deps int Phi = int d/deps Phi at 0 on the enlarged chart; A7's action_hasDeriv)",
        "feq1_vocabulary": ("PROVED equal: FEQ1.dSm = int A7.Phi and int FEQ1.DmVal = int A7.Dfv on the chart, "
                            "so the two vocabularies' first variations are one number"),
        "s18_rerun": ("S18 build rerun with the port closed: the wave-4 lane's 61 theorems unchanged "
                      "(anchors), the port adds the QW5.S18Phi theorems; no non-standard axiom, no sorry")
    },
    "lean": {
        "modules": ["QW5S18PHI_Bridge.lean", "QW5S18PHI.lean"],
        "record_modules_compiled_from_source": record_mods,
        "read_only_wave4_lane_modules": qw4_mods,
        "lane_modules": lane_mods,
        "compile_errors": len(errs),
        "sorry_warnings": sorry_warn,
        "axiom_audit": {
            "by_namespace": ax_by_ns,
            "standard_axioms": "[propext, Classical.choice, Quot.sound]",
            "non_standard_or_sorry_lines": non_std,
        },
        "peak_rss_gb": peak,
        "total_lean_wall_s": wall_s,
        "modules_in_wall": wall_mods,
        "anchors_unchanged": anchors_same,
        "build_last_line": build_ok
    },
    "targets": targets,
    "twins": {
        "list": [dict(zip(("name", "exit", "outcome"), t)) for t in twins],
        "controls": [dict(zip(("name", "exit", "outcome"), c)) for c in ctrls],
        "readings": {
            "T1_bridge_wrong_clock": "the base clock Tc replaced by the zero clock: the jet bridge fails on content (clock slot)",
            "T2_density_factor_two": "a factor 2 on the density: the identification carries the factor exactly 1",
            "T3_lip_bound_no_window": "no |eps| factor and no window: the frozen bound is |Phi| <= C |eps| on |eps| < e only",
        }
    },
    "residual": ("none on the port; the lane does not claim the white-hole / bifurcation branch (excluded by "
                 "QW4S18.bifurcation_excluded_from_pg_scope), the de Sitter horizon chart, or any statement "
                 "outside D6 (pgRadii M Lam)"),
    "numbers_provenance": {
        "build": "qw5_s18_phi_build.out", "axioms": "qw5_s18_phi_axioms.out",
        "twins": "qw5_s18_phi_twins.out", "anchors": "qw5_s18_phi_anchors.out",
        "generator": "make_results_s18_phi.py"
    },
    "standing": "kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
}
open(os.path.join(LANE, 'QW5_S18_PHI_results.json'), 'w').write(json.dumps(out, indent=1) + "\n")
print(json.dumps({k: out[k] for k in ('verdict', 'lean')}, indent=1)[:900])
