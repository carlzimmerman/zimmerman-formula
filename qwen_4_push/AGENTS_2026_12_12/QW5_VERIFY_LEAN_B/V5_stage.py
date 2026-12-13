#!/usr/bin/env python3
"""QW5_VERIFY_LEAN_B stage: copy each audited lane to scratch and patch ONE line.

usage: python3 V5_stage.py <scratch_root> <repo_root>

Every lane under qwen_4_push/AGENTS_2026_12_11/<LANE> is copied to
<scratch_root>/lanes/<LANE> (byte-identical outside its own untracked _scratch), and the
copy's build script gets exactly one line changed so the copy, which sits outside the
repository, still resolves the record sources and the Lake project:

    REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))   ->   REPO = os.environ['QW5B_REPO']

Both sha256 digests and the single changed line are written to <scratch_root>/manifest.json.
Nothing in the repository is written.
"""
import hashlib
import json
import os
import shutil
import sys

LANES = ['QW4_S12D_HELD', 'QW4_ELV1_CENTER', 'QW4_B7_NOVIKRUSAL', 'QW4_GAMMA_LIMIT',
         'QW4_HEALTH_CONST', 'QW4_CARRIER_BUILD', 'QW4_MOVING_ACTION', 'QW4_A1_CENTRES']
SCRIPTS = {'QW4_S12D_HELD': 'build_s12d.py', 'QW4_ELV1_CENTER': 'build_qw4ec.py',
           'QW4_B7_NOVIKRUSAL': 'build_qw4b7.py', 'QW4_GAMMA_LIMIT': 'build_qw4gl.py',
           'QW4_HEALTH_CONST': 'build_qw4hc.py', 'QW4_MOVING_ACTION': 'build_qw4.py',
           'QW4_A1_CENTRES': 'build_qw4a1.py'}
OLD = "REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))"


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def main():
    scratch, repo = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    base = os.path.join(repo, 'qwen_4_push', 'AGENTS_2026_12_11')
    for d in ('lanes', 'builds', 'captures'):
        os.makedirs(os.path.join(scratch, d), exist_ok=True)
    man = {'repo_name': os.path.basename(repo), 'lane': 'QW5_VERIFY_LEAN_B', 'lanes': {}}
    for L in LANES:
        src, dst = os.path.join(base, L), os.path.join(scratch, 'lanes', L)
        if os.path.isdir(dst):
            shutil.rmtree(dst)
        shutil.copytree(src, dst)
        rec = {'mismatches': []}
        for root, _, files in os.walk(src):
            for f in files:
                p = os.path.join(root, f)
                rel = os.path.relpath(p, src)
                if '_scratch' in rel.split(os.sep):
                    continue
                q = os.path.join(dst, rel)
                if not os.path.exists(q) or sha(p) != sha(q):
                    rec['mismatches'].append(rel)
        if L in SCRIPTS:
            sp, orig = os.path.join(dst, SCRIPTS[L]), os.path.join(src, SCRIPTS[L])
            rec['script'] = SCRIPTS[L]
            rec['sha_committed'] = sha(orig)
            rec['sha_untouched_copy'] = sha(sp)
            txt = open(sp, encoding='utf-8').read()
            if txt.count(OLD) != 1:
                raise SystemExit('%s: expected exactly one REPO line, found %d'
                                 % (L, txt.count(OLD)))
            open(sp, 'w', encoding='utf-8').write(txt.replace(OLD, "REPO = os.environ['QW5B_REPO']"))
            rec['sha_patched'] = sha(sp)
            a = open(orig, encoding='utf-8').read().splitlines()
            b = open(sp, encoding='utf-8').read().splitlines()
            rec['changed_lines'] = [[i + 1, x, y] for i, (x, y) in enumerate(zip(a, b)) if x != y]
            if len(a) != len(b):
                raise SystemExit('%s: patch changed the line count' % L)
        man['lanes'][L] = rec
        print('%s staged; copy mismatches %d; changed lines %s'
              % (L, len(rec['mismatches']), rec.get('changed_lines')))
    json.dump(man, open(os.path.join(scratch, 'manifest.json'), 'w'), indent=1)
    print('manifest written')


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('usage: python3 V5_stage.py <scratch_root> <repo_root>')
    main()
