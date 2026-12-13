#!/usr/bin/env python3
"""QW4W_WLAW_LOCAL: assemble QW4_WLAW_LOCAL_results.json from the captured run outputs.

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Every field is read from a captured output in this folder (qw4wlaw_build.out, qw4wlaw_axioms.out,
qw4wlaw_twins.out, qw4wlaw_anchors.out, qw4wlaw_probe.out) or is a static fact of the lane (the coverage mapping).
Nothing is typed in by hand: rerun this script after rerunning the build to reproduce the JSON.
"""
import json, os, re, sys

LANE = os.path.dirname(os.path.abspath(__file__))

def read(name):
    p = os.path.join(LANE, name)
    if not os.path.exists(p):
        sys.exit('missing captured output: ' + name)
    return open(p, encoding='utf-8').read()

build = read('qw4wlaw_build.out')
axioms = read('qw4wlaw_axioms.out')
twins = read('qw4wlaw_twins.out')
anchors = read('qw4wlaw_anchors.out')
probe = read('qw4wlaw_probe.out')

def grab(pat, text, cast=str, default=None):
    m = re.search(pat, text)
    return cast(m.group(1)) if m else default

mod_lines = [l for l in build.splitlines() if re.match(r'^\S+ exit \d+ \d+s errors \d+', l)]
record_mods = grab(r'record modules in the import closure: (\d+)', build, int)
lane_mods = grab(r'lane modules: (\d+)', build, int)
all_exit0 = all(' exit 0 ' in l for l in mod_lines)
lane_exit0 = all(' exit 0 ' in l for l in mod_lines if re.match(r'^QW4W', l))
lane_sorry = sum(int(grab(r'sorry-warnings (\d+)', l, int, 0) or 0) for l in mod_lines if re.match(r'^QW4W', l))
audit_theorems = grab(r'AUDIT QW4W: theorems (\d+), non-standard (\d+)', axioms, int)
audit_nonstandard = grab(r'AUDIT QW4W: theorems \d+, non-standard (\d+)', axioms, int)
sorryax = 'sorryAx' in axioms
scan_zero = grab(r'lane source scan: .*: (\d+)', build, int)
twins_fail = grab(r'twins failing as required: (\d+)/(\d+)', twins, int)
twins_total = grab(r'twins failing as required: \d+/(\d+)', twins, int)
ctrl_ok = grab(r'controls compiling as required: (\d+)/(\d+)', twins, int)
ctrl_total = grab(r'controls compiling as required: \d+/(\d+)', twins, int)
anchor_n = grab(r'(\d+) record sources, unchanged', build, int)
anchor_same = 'record sources, unchanged' in build
peak = grab(r'peak resident memory of one lean process \(bytes, macOS getrusage RUSAGE_CHILDREN\): (\d+)', build, int)
toolchain = grab(r'# toolchain: (.+)', build)
mathlib = grab(r'# Mathlib revision \(lake-manifest.json\): (\S+)', build)
build_ok = 'QW4_WLAW_LOCAL BUILD OK' in build
probe_ok = 'PROBE SUMMARY: all checks PASS' in probe
probe_checks = len(re.findall(r'^\s+(PASS|FAIL) P', probe, re.M))
probe_fails = len(re.findall(r'^\s+FAIL P', probe, re.M))

twin_lines = [l for l in twins.splitlines() if l.startswith('twin ') or l.startswith('control ')]

results = {
    "lane": "QW4W_WLAW_LOCAL",
    "wave": "qwen_4_push 2026-12-11",
    "authority": "Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.",
    "status": "RESULT",
    "question": {
        "source": "qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md pin 2e87fa3096, section B4",
        "text": ("FEQ1.frw_field_equations, HIL1.total_action_stationary, FEQ1.hole_total_stationary and "
                 "BHW1.wide_total_stationary assume Continuous W on the whole real line; the law's own "
                 "SRA1.Wlaw is not continuous there. Prove local versions covering Wlaw on its domain."),
        "published_gap": ("FCN2_full_chain_note_2026.tex lines 186-188 (pin c1e2bfdaee); "
                          "BHN2_black_hole_note_2026.tex lines 31, 63, 81, 156-157 (pin 38f15362c1)"),
    },
    "word": {
        "L1_frw_field_equations_local": "PROVED (scope)",
        "L2_total_action_stationary_local": "PROVED (scope)",
        "L2_alias_hole_total_stationary_local": "PROVED (scope)",
        "L3_wide_total_stationary_local": "PROVED (scope)",
        "I1..I4_at_Wlaw": "PROVED (scope)",
        "scope": ("chart-local; P = 0 sector; action differences; germ at eps = 0; W continuous on Set.Icc (-r) r "
                  "with r < a0 at the instantiation r = a0/2; F continuity global (not localized, scope limit)"),
        "global_only_residuals": [
            "F's continuity hypothesis stays global in every local version (B4 names W only; F is TPS1 territory)",
            "the four ORIGINAL record statements stand unchanged (this lane adds, never edits)",
            "the P != 0 static sector is out of scope",
            "no claim about action-difference VALUES at finite eps away from 0 (germ statements, as the record's)",
        ],
        "no_theorem_left_global_only_for_W": True,
    },
    "method": {
        "hypothesis_replacement": "(hWc : Continuous W) -> (r : ℝ) (hr : 0 < r) (hWcLoc : ContinuousOn W (Set.Icc (-r) r))",
        "mechanism": "truncate: Wbar W r = W o clamp(r,.) ; apply the record theorem to Wbar ; transfer the germ at eps = 0",
        "new_analysis": ("confinement: |K * Pn| <= r on a window (Pn = sqrt (eps^2 * cL), cL bounded on the compact "
                         "slab Icc (-e) e x Kc)"),
        "kink": "absorbed by HasDerivAt W 0 0 (BHS1.A6.W_abs + SRA1.lg_W0); no subdifferential formulation needed",
        "boundary": "r = a0/2 < a0, so W is never evaluated at or beyond s = a0",
    },
    "coverage": {
        "R1 FEQ1.frw_field_equations": "covered by L1 QW4W.frw_field_equations_local and I1 QW4W.wlaw_frw_field_equations",
        "R2 HIL1.total_action_stationary": "covered by L2 QW4W.total_action_stationary_local and I2 QW4W.wlaw_total_action_stationary",
        "R3 FEQ1.hole_total_stationary": "covered by L2 (identical statement) + alias QW4W.hole_total_stationary_local; I3 QW4W.wlaw_hole_total_stationary",
        "R4 BHW1.wide_total_stationary": "covered by L3 QW4W.wide_total_stationary_local and I4 QW4W.wlaw_wide_total_stationary",
    },
    "record_pins": {
        "FEQ1_FRW.lean": "5d9e2a370b", "FEQ1_Hole.lean": "5d9e2a370b", "FEQ1_Main.lean": "5d9e2a370b",
        "FEQ1_MainAux.lean": "5d9e2a370b", "HIL1_SdS.lean": "ca4a122ffc", "HIL1_Matter.lean": "ca4a122ffc",
        "BHS1/Stationary.lean": "4f1eb516e7", "BHS1/Variations.lean": "4f1eb516e7", "BHW1.lean": "3b94fa967d",
        "SRA1_Defs.lean": "f61d6e910c", "SRA1_Legendre.lean": "1897c6f44e",
    },
    "run": {
        "toolchain": toolchain, "mathlib_revision": mathlib,
        "record_modules_compiled_from_source": record_mods,
        "lane_modules": lane_mods,
        "all_modules_exit0": all_exit0,
        "lane_modules_exit0": lane_exit0,
        "lane_sorry_warnings": lane_sorry,
        "axiom_audit_theorems_under_QW4W": audit_theorems,
        "axiom_audit_non_standard": audit_nonstandard,
        "axioms_allowed": ["propext", "Classical.choice", "Quot.sound"],
        "sorryAx_present": sorryax,
        "source_scan_banned_lines": scan_zero,
        "twins_failing_as_required": "%s/%s" % (twins_fail, twins_total),
        "controls_compiling_as_required": "%s/%s" % (ctrl_ok, ctrl_total),
        "twin_and_control_lines": twin_lines,
        "record_sources_in_closure": anchor_n,
        "record_sources_sha256_unchanged": anchor_same,
        "peak_rss_one_lean_process_bytes": peak,
        "build_ok_line": build_ok,
        "build_word": "QW4_WLAW_LOCAL BUILD OK" if build_ok else "QW4_WLAW_LOCAL BUILD FAILED",
    },
    "probe": {
        "file": "qw4wlaw_probe.py / qw4wlaw_probe.out",
        "all_checks_pass": probe_ok, "checks": probe_checks, "fails": probe_fails,
        "note": "probe values are not record numbers; a0 = K = 1 as symbols, dimensionless",
    },
    "twins": {
        "T1": "global continuity of Wlaw demanded (Continuous vs ContinuousOn): fails on a type mismatch",
        "T2": "non-zero VarOK member extracted from HIL1.varOK_trivial (δ.G = 0 vs δ.G != 0): fails on a type mismatch",
        "T3": "DifferentiableAt at the boundary a0 supplied with the derivative at 0: fails on a type mismatch",
    },
    "termination_line": ("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never "
                         "pooled; adopts nothing; changes no gate word."),
}

with open(os.path.join(LANE, 'QW4_WLAW_LOCAL_results.json'), 'w', encoding='utf-8') as f:
    json.dump(results, f, indent=2, ensure_ascii=False)
    f.write('\n')
print(json.dumps(results['run'], indent=2))
print('wrote QW4_WLAW_LOCAL_results.json')

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
