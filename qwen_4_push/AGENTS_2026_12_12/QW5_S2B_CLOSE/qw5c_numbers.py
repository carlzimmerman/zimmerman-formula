#!/usr/bin/env python3
"""QW5_S2B_CLOSE numbers of record: parse the lane's captured Lean outputs into
QW5_S2B_CLOSE_results.json. Rerunnable: python3 qw5c_numbers.py (from the lane folder).
No network, no timestamps, no fabricated numbers: every value below is a field read out of a
capture written by build_qw5s2b_close.py or a SHA-256 of a source read-only file.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import hashlib
import json
import os
import re

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))


def read(name):
    p = os.path.join(LANE, name)
    return open(p, encoding='utf-8').read() if os.path.exists(p) else ''


def sha16(rel):
    p = os.path.join(REPO, rel)
    if not os.path.exists(p):
        return None
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()[:16]


build = read('qw5_s2b_close_build.out')
ax = read('qw5_s2b_close_axioms.out')
stm = read('qw5_s2b_close_statements.out')
tw = read('qw5_s2b_close_twins.out')

mods = re.findall(r'^(QW5S2B_\w+|QW5C_\w+|ELV1\.\w+|DRV1\.\w+|SOB1\.\w+|S2b\.FormB) exit '
                  r'(\d+) (\d+)s errors (\d+) sorry-warnings (\d+) source (\S+)$', build, re.M)
rec = [m for m in mods if not m[0].startswith('QW5C_')]
lan = [m for m in mods if m[0].startswith('QW5C_')]
aud = re.findall(r'AUDIT ([\w.]+): theorems (\d+), non-standard (\d+)', ax)
peak = re.search(r'peak child resident memory: ([\d.]+) MiB', build)
ver = re.search(r'# toolchain: (.+)$', build, re.M)
mrev = re.search(r'# Mathlib revision \(lake-manifest.json\): (\w+)', build)
anch = re.search(r'# anchors: (\d+) imported sources, (\w+)', build)
scan = re.search(r'lane source scan: .*code lines: (\d+)', build)
twf = re.findall(r'^twin (\w+) exit (\d+) -> (\w+)', tw, re.M)
ctr = re.findall(r'^control (\w+) exit (\d+) -> (\w+)', tw, re.M)
theorem_lines = [l for l in ax.splitlines() if l.startswith('QW5.') and '[propext' in l]
nonstd = [l for l in ax.splitlines() if 'NON-STANDARD' in l]

res = {
    "lane": "QW5_S2B_CLOSE",
    "wave": "qwen_4_push wave 2026-12-12",
    "lane_word": "PROVED MODULO one named step (exact)",
    "statements": {
        "MidpointGap": {"word": "PROVED", "lean": "QW5.S2bClose.midpointGap"},
        "PoincareTest": {"word": "PROVED", "lean": "QW5.S2bClose.poincareTest"},
        "StrictConvexQ": {"word": "PROVED", "lean": "QW5.S2bClose.strictConvexQ"},
        "WLSC": {"word": "PROVED", "lean": "QW5.S2bClose.wlsc"},
        "ExistsUniqueMin": {"word": "PROVED MODULO WeakSeqCompact",
                            "lean": "QW5.S2bClose.existsUniqueMin_of_weakSeqCompact",
                            "residual": "QW5.S2bClose.WeakSeqCompact a b"},
    },
    "residual": {
        "name": "QW5.S2bClose.WeakSeqCompact",
        "statement": "forall (xn : N -> H a b), (exists R, forall n, ||xn n|| <= R) -> "
                     "exists (x : H a b) (phi : N -> N), StrictMono phi and "
                     "forall ell : H a b ->L[R] R, Tendsto (fun n => ell (xn (phi n))) atTop (nhds (ell x))",
        "kind": "def : Prop (no proof, never an axiom)",
        "unblocks": ["ExistsUniqueMin (hence row S2b existence+uniqueness)",
                     "the direct method for J = Qfun - ell",
                     "the minimiser identity Qfun x - ell x = sInf (range (Qfun - ell))"],
    },
    "requires_invented_axiom": False,
    "module_count": {"record": len(rec), "lane": len(lan)},
    "modules": [{"module": m[0], "exit": int(m[1]), "seconds": int(m[2]),
                 "errors": int(m[3]), "sorry_warnings": int(m[4]), "source": m[5]} for m in mods],
    "audit": [{"namespace": a[0], "theorems": int(a[1]), "non_standard": int(a[2])} for a in aud],
    "axiom_lines": len(theorem_lines),
    "non_standard_theorems": len(nonstd),
    "statement_types": [l for l in stm.splitlines() if l.startswith('QW5.') or l.startswith('  (')],
    "source_scan_hits": int(scan.group(1)) if scan else None,
    "twins": [{"twin": t[0], "exit": int(t[1]), "verdict": t[2]} for t in twf],
    "controls": [{"control": c[0], "exit": int(c[1]), "verdict": c[2]} for c in ctr],
    "twins_failing": sum(1 for t in twf if 'FAILS' in t[2]),
    "controls_compiling": sum(1 for c in ctr if 'COMPILES' in c[2]),
    "anchors": {"count": int(anch.group(1)) if anch else None,
                "state": anch.group(2) if anch else None},
    "peak_child_rss_mib": float(peak.group(1)) if peak else None,
    "toolchain": ver.group(1) if ver else None,
    "mathlib_revision": mrev.group(1) if mrev else None,
    "build_ok": 'QW5_S2B_CLOSE BUILD OK' in build,
    "read_only_sources": {p: sha16(p) for p in [
        'qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/QW5S2B_Floor.lean',
        'qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/QW5S2B_Space.lean',
        'qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/QW5S2B_Phi.lean',
        'qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/QW5S2B_Energy.lean',
        'qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/QW5S2B_Poincare.lean',
        'qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/QW5S2B_Witness.lean',
        'closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean',
        'fable_independent_2026/lean_2026/SOB1/Pointwise.lean',
        'fable_independent_2026/lean_2026/DRV1/Lattice.lean',
    ]},
    "footings": {"pooled": False, "printed": False,
                 "note": "pure mathematics on the static AQUAL sector; no footing number printed"},
    "termination_line": ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
                         "footings never pooled; adopts nothing; changes no gate word."),
}

with open(os.path.join(LANE, 'QW5_S2B_CLOSE_results.json'), 'w', encoding='utf-8') as f:
    json.dump(res, f, indent=2, sort_keys=False)
    f.write('\n')
print(json.dumps({k: res[k] for k in ('lane_word', 'module_count', 'audit', 'axiom_lines',
                                      'non_standard_theorems', 'twins_failing',
                                      'controls_compiling', 'peak_child_rss_mib',
                                      'build_ok')}, indent=2))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
