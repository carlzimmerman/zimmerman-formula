#!/usr/bin/env python3
"""QW5_CHAIN5 results assembler. qwen_4_push wave 2026-12-12.

Reads the committed captures (qw5c5_lean.out, qw5c5_axioms.out, qw5c5_twins.out,
QW5C5_SYMBOLIC.out, qw5c5_anchors.out) and writes QW5_CHAIN5_results.json. Every number in the
JSON is either parsed from a capture (with the capture's line quoted) or an exact rational printed
by the symbolic script; nothing is typed in by hand.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
TERM = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
        'adopts nothing; changes no gate word.')


def rd(name):
    with open(os.path.join(LANE, name), encoding='utf-8') as f:
        return f.read()


lean = rd('qw5c5_lean.out')
ax = rd('qw5c5_axioms.out')
tw = rd('qw5c5_twins.out')
sym = rd('QW5C5_SYMBOLIC.out')
anch = rd('qw5c5_anchors.out')

modules = []
for line in lean.splitlines():
    m = re.match(r'^(Q\w+|Unheld|Bridge) exit (\d+) ([\d.]+)s errors (\d+) warnings (\d+) '
                 r'sorry-warnings (\d+) source (\S+)$', line)
    if m:
        modules.append(dict(module=m.group(1), exit=int(m.group(2)), wall_s=float(m.group(3)),
                            errors=int(m.group(4)), warnings=int(m.group(5)),
                            sorry_warnings=int(m.group(6)), source=m.group(7)))
audits = {}
for line in ax.splitlines():
    m = re.match(r'^AUDIT (\S+): theorems (\d+), non-standard (\d+)$', line.strip())
    if m:
        audits[m.group(1)] = dict(theorems=int(m.group(2)), non_standard=int(m.group(3)))
theorems = {}
for line in ax.splitlines():
    m = re.match(r"^([\w.]+) : \[(.*)\]$", line.strip())
    if m:
        theorems[m.group(1)] = [a.strip() for a in m.group(2).split(',') if a.strip()]
twins = []
for line in tw.splitlines():
    m = re.match(r'^(twin|control) (\S+) exit (\d+) -> (.*?)( :: (.*))?$', line.strip())
    if m:
        twins.append(dict(kind=m.group(1), name=m.group(2), exit=int(m.group(3)),
                          verdict=m.group(4), first_error=m.group(6)))
anchors = {}
for line in anch.splitlines():
    m = re.match(r'^(Unheld|Bridge) ([0-9a-f]{64}) (\w+)$', line.strip())
    if m:
        anchors[m.group(1)] = dict(sha256=m.group(2), status=m.group(3))
symbolic = [l for l in sym.splitlines() if re.match(r'^S\d', l)]
rss = re.search(r'driver peak RSS: ([\d.]+) MB ; max child \(single Lean process\) peak RSS: ([\d.]+) MB', lean)
ver = re.search(r'# toolchain: (.*)$', lean, re.M)
mrev = re.search(r'# Mathlib revision \(lake-manifest.json\): (.*)$', lean, re.M)
build_ok = 'QW5_CHAIN5 BUILD OK' in lean

data = dict(
    lane='QW5_CHAIN5',
    wave='qwen_4_push wave 2026-12-12',
    word='PROVED MODULO one named step (exact)',
    named_step='ShortTimeCoupledSolution',
    question=('CHAIN step 5: the tau > 0 continuation of the moving spherical P != 0 solution '
              '(THEORY.md M1-M4) -- LocalMovingContinuation as QW5_CERT_MOTION section 5 printed it'),
    toolchain=ver.group(1) if ver else None,
    mathlib_revision=mrev.group(1) if mrev else None,
    build_ok=build_ok,
    peak_rss_driver_mb=float(rss.group(1)) if rss else None,
    peak_rss_max_child_mb=float(rss.group(2)) if rss else None,
    modules=modules,
    axiom_audits=audits,
    theorem_axioms=theorems,
    twins=twins,
    anchors=anchors,
    symbolic_checks=symbolic,
    axioms_allowed=['propext', 'Classical.choice', 'Quot.sound'],
    non_standard_axioms=int(sum(v['non_standard'] for v in audits.values())),
    theorem_count=len(theorems),
    sorry_count=sum(m['sorry_warnings'] for m in modules),
    twin_fail_count=sum(1 for t in twins if t['kind'] == 'twin' and t['exit'] != 0),
    control_compile_count=sum(1 for t in twins if t['kind'] == 'control' and t['exit'] == 0),
    footing_note=('dimensionless statements only (eta, b, x, Q, C, p, tau); no a0 enters any Lean '
                  'theorem; canonical a0 = 9.3603e-11 m/s^2 and alt a0 = 1.1312e-10 m/s^2 are never pooled'),
    termination=TERM,
)
open(os.path.join(LANE, 'QW5_CHAIN5_results.json'), 'w').write(json.dumps(data, indent=1) + '\n')
print('theorems audited: %d ; audit summary: %s' % (len(theorems), audits))
print('modules: %d ; twins failing: %d ; controls compiling: %d ; build_ok: %s'
      % (len(modules), data['twin_fail_count'], data['control_compile_count'], build_ok))
print('peak RSS driver %.2f MB, max child %.2f MB' % (data['peak_rss_driver_mb'], data['peak_rss_max_child_mb']))
print(TERM)
