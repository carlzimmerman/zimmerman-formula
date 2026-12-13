#!/usr/bin/env python3
"""QW12_LEAN_CERT_V4 Part B checker (criteria B4).

usage: python3 -B check_qw12_card.py [--override <record path>=<local file>] [--out <capture>]

Re-reads EVERY source of `EmpiricalClosureCert.lean` (the spec in `qw12_sources.json`) from git at
its recorded commit, recomputes its sha256, re-extracts the value with this script's own reader, and
compares it to the literal that stands in the Lean file:
  * values printed as decimals in a record file: the Lean rational must EQUAL the printed decimal;
  * JSON floats: the Lean rational must agree with the float to 1e-12 relative.
Decision / data-label rows: the stated text must be present in the file at the recorded commit.
`--override` replaces one record file's bytes by a local file (the T3 twin); the checker must then
exit non-zero. Exit 0 only if every source hash and every literal agree.
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from fractions import Fraction

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
TERM = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
        'adopts nothing; changes no gate word.')


def san(s):
    return s.replace(REPO + '/', '').replace(os.path.expanduser('~'), '<home>')


ap = argparse.ArgumentParser()
ap.add_argument('--override', action='append', default=[])
ap.add_argument('--out', default=None)
a = ap.parse_args()
over = {}
for o in a.override:
    k, v = o.split('=', 1)
    over[k] = open(v, 'rb').read()

spec = json.load(open(os.path.join(LANE, 'qw12_sources.json'), encoding='utf-8'))
lean = open(os.path.join(LANE, 'EmpiricalClosureCert.lean'), encoding='utf-8').read()
lits = dict((m.group(1), m.group(2)) for m in
            re.finditer(r'^def (\w+) : ℚ := \((-?[0-9.eE+-]+) : ℚ\)\s+-- SRC (\w+)$', lean, re.M)
            if m.group(1) == m.group(3))


def raw_of(path, commit):
    if path in over:
        return over[path]
    return subprocess.run(['git', '-C', REPO, 'show', '%s:%s' % (commit, path)],
                          capture_output=True, check=True).stdout


def value_of(s, raw):
    txt = raw.decode('utf-8')
    if s['kind'] == 'json':
        d = json.loads(txt)
        for k in s['key']:
            d = max(d) if k == 'max' else (len(d) if k == 'len' else d[k])
        if 'rx' in s:
            return re.search(s['rx'], d).group(s.get('g', 1))
        return d
    ln = txt.splitlines()[s['line'] - 1]
    if s['kind'] == 'present':
        return s['value'] if re.search(s['rx'], ln) else None
    if s['kind'] == 'count':
        return str(len(re.findall(s['rx'], ln)))
    m = re.search(s['rx'], ln)
    return m.group(s.get('g', 1)).replace('−', '-') if m else None


out = ['# QW12_LEAN_CERT_V4 Part B checker (B4). qwen_4_push wave 2026-12-12. Information only; adopts '
       'nothing; changes no gate word.',
       '# per source: id | record path @ commit | sha256 (recomputed) | hash as generated | source value | '
       'Lean literal | comparison']
bad = 0
seen_paths = {}
for s in spec['sources']:
    raw = raw_of(s['path'], s['commit'])
    h = hashlib.sha256(raw).hexdigest()
    seen_paths[s['path']] = (s['commit'], h)
    try:
        v = value_of(s, raw)
    except Exception as e:        # noqa: BLE001
        v = None
    lit = lits.get(s['id'])
    ok_hash = h == s['sha256']
    if v is None or lit is None:
        ok, how = False, 'MISSING (source value %r, Lean literal %r)' % (v, lit)
    elif s['fmt'] == 'float' and isinstance(v, float):
        L = Fraction(lit)
        F = Fraction(v)
        rel = abs(L - F) / abs(F) if F != 0 else abs(L)
        ok = rel <= Fraction(1, 10 ** 12)
        how = 'float rel %.3e (<= 1e-12)' % float(rel)
    else:
        ok = Fraction(str(v)) == Fraction(lit)
        how = 'exact rational %s' % ('equal' if ok else 'DIFFERS')
    ok = ok and ok_hash
    bad += not ok
    out.append('%-20s | %s @ %s | %s | %s | %s | %s | %s%s' % (
        s['id'], s['path'], s['commit'], h[:16], 'same' if ok_hash else 'HASH DIFFERS', v, lit, how,
        '' if ok else '  <-- MISMATCH'))
for l in spec['labels']:
    raw = raw_of(l['path'], l['commit'])
    h = hashlib.sha256(raw).hexdigest()
    ok = h == l['sha256'] and re.search(l['rx'], raw.decode('utf-8'), re.M) is not None
    bad += not ok
    out.append('%-20s | %s @ %s | %s | word %s: text %s%s' % (
        l['id'], l['path'], l['commit'], h[:16], l['word'], 'present' if ok else 'ABSENT or hash differs',
        '' if ok else '  <-- MISMATCH'))
    seen_paths[l['path']] = (l['commit'], h)
# every Lean literal must come from a source entry (no hand-typed number)
extra = sorted(set(lits) - set(s['id'] for s in spec['sources']))
if extra:
    bad += len(extra)
    out.append('# Lean literals with no source entry: ' + ', '.join(extra) + '  <-- MISMATCH')
# working tree vs the commit read (information: a dirty record file would be reported here)
dirty = [p for p in seen_paths
         if subprocess.run(['git', '-C', REPO, 'diff', '--quiet', 'HEAD', '--', p]).returncode != 0]
out.append('# record files read: %d distinct; literals compared: %d; decision/label texts: %d'
           % (len(seen_paths), len(spec['sources']), len(spec['labels'])))
out.append('# record files differing from HEAD in the working tree: %s' % (', '.join(dirty) or 'none'))
out.append('# overrides: %s' % (', '.join(sorted(over)) or 'none'))
out.append('# result: %s (%d mismatch%s)' % ('CHECK OK' if bad == 0 else 'CHECK FAILED', bad,
                                            '' if bad == 1 else 'es'))
out.append(TERM)
txt = san('\n'.join(out) + '\n')
print(txt, end='')
if a.out:
    open(a.out, 'w', encoding='utf-8').write(txt)
sys.exit(0 if bad == 0 else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
