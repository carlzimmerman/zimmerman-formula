"""DR4LED2: verify LEDGER_2026-12-03.md by reading the ledger itself (not rows.py).

Run from the repository root:  python3 -I -B closure_2026_12_03/DR4LED2_lane_ledger/verify_ledger.py
For every row: each quoted word ([[...]]) must appear verbatim in the cited result file, both in the version at the cited
result commit and in the working copy; the criterion excerpt must appear verbatim in the cited criteria file; each hash
marked (origin) must be an ancestor of origin/main; a LOCAL ONLY hash must exist locally and not be on origin/main.
Hashes in the owner-decision and other-folder sections are checked the same way. The lane's own files are checked for an
absolute home-directory prefix. Prints the counts and every mismatch; exit 1 if any mismatch remains.
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEDGER = os.path.join(HERE, sys.argv[1] if len(sys.argv) > 1 else 'LEDGER_2026-12-03.md')
BAD = []


def git_ok(*a):
    return subprocess.run(['git'] + list(a), capture_output=True, text=True).returncode == 0


def git_out(*a):
    return subprocess.run(['git'] + list(a), capture_output=True, text=True).stdout


def check_hash(field, label):
    """field: '<h> (origin)' | 'LOCAL ONLY <h>' | 'NOT COMMITTED' | 'none (no file)'."""
    m = re.match(r'^([0-9a-f]{10}) \(origin\)$', field)
    if m:
        h = m.group(1)
        if not git_ok('merge-base', '--is-ancestor', h, 'origin/main'):
            BAD.append('%s: %s not on origin/main' % (label, h))
        return 'origin', h
    m = re.match(r'^LOCAL ONLY ([0-9a-f]{10})$', field)
    if m:
        h = m.group(1)
        if not git_ok('cat-file', '-e', h + '^{commit}'):
            BAD.append('%s: local %s missing' % (label, h))
        elif git_ok('merge-base', '--is-ancestor', h, 'origin/main'):
            BAD.append('%s: %s marked LOCAL ONLY but is on origin' % (label, h))
        return 'local', h
    if field in ('NOT COMMITTED', 'none (no file)'):
        return field, None
    BAD.append('%s: unreadable commit field %r' % (label, field))
    return None, None


def main():
    text = open(LEDGER, encoding='utf-8').read()
    blocks = re.split(r'^### ', text, flags=re.M)[1:]
    rows = words = crits = hashes = noword = 0
    for b in blocks:
        lines = b.split('\n')
        rid = lines[0].strip()
        get = {}
        wl = []
        for ln in lines[1:]:
            if ln.startswith('## '):
                break
            m = re.match(r'^- Word \((.*?)\): \[\[(.*)\]\]$', ln)
            if m:
                wl.append((m.group(1), m.group(2)))
                continue
            m = re.match(r'^- Criterion \(`(.*?)`\): "(.*)"$', ln)
            if m:
                get['crit'] = (m.group(1), m.group(2))
                continue
            for key in ('Result file', 'Criteria commit', 'Result commit', 'Word', 'ROW'):
                if ln.startswith('- %s: ' % key):
                    get[key] = ln[len('- %s: ' % key):]
        if 'ROW' not in get:
            continue
        rows += 1
        # criterion excerpt
        cpath, cex = get.get('crit', (None, None))
        if not cpath or not os.path.isfile(cpath):
            BAD.append('%s: criteria file missing %r' % (rid, cpath))
        else:
            core = cex[:-4] if cex.endswith(' ...') else cex
            if core not in open(cpath, encoding='utf-8').read():
                BAD.append('%s: criterion excerpt not verbatim in %s' % (rid, cpath))
            crits += 1
        kind_c, _ = check_hash(get.get('Criteria commit', ''), rid + ' criteria commit')
        hashes += 1
        rfield = get.get('Result file', '')
        kind_r, hr = check_hash(get.get('Result commit', ''), rid + ' result commit')
        hashes += 1
        if not wl:
            if not get.get('Word', '').startswith('none ('):
                BAD.append('%s: no word and no stated reason' % rid)
            noword += 1
            continue
        rpath = rfield.strip('`')
        if not os.path.isfile(rpath):
            BAD.append('%s: result file missing %s' % (rid, rpath))
            continue
        live = open(rpath, encoding='utf-8').read()
        committed = git_out('show', '%s:%s' % (hr, rpath)) if hr else ''
        for foot, w in wl:
            words += 1
            if w not in live:
                BAD.append('%s (%s): word not in working copy of %s: %r' % (rid, foot, rpath, w[:80]))
            if hr and w not in committed:
                BAD.append('%s (%s): word not in %s at %s: %r' % (rid, foot, rpath, hr, w[:80]))
    # sections H and I: decision files and other folders
    extra = 0
    for m in re.finditer(r'^\| `(.*?)` \| (.*?) \|$', text, flags=re.M):
        check_hash(m.group(2), m.group(1))
        extra += 1
    for m in re.finditer(r'^- `(.*?)`: .*; ((?:[0-9a-f]{10} \(origin\))|(?:LOCAL ONLY [0-9a-f]{10})|NOT COMMITTED|folder)$',
                         text, flags=re.M):
        if m.group(2) != 'folder':
            check_hash(m.group(2), m.group(1))
            extra += 1
    # hygiene of this lane's own files
    prefix = '/' + 'Users' + '/'
    for fn in sorted(os.listdir(HERE)):
        p = os.path.join(HERE, fn)
        if os.path.isfile(p) and not fn.endswith('.pyc'):
            if prefix in open(p, encoding='utf-8', errors='replace').read():
                BAD.append('%s: absolute home-directory prefix present' % fn)
    print('ledger: %s' % os.path.basename(LEDGER))
    print('rows checked: %d (words %d, criterion excerpts %d, row hashes %d, rows with no word yet %d)' %
          (rows, words, crits, hashes, noword))
    print('decision / other-folder hashes checked: %d' % extra)
    print('mismatches: %d' % len(BAD))
    for x in BAD:
        print('  MISMATCH', x)
    return 1 if BAD else 0


if __name__ == '__main__':
    sys.exit(main())
