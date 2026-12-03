"""DR4LED2: write LEDGER_2026-12-03.md from rows.py. Bookkeeping only; computes no physics number.

Run from the repository root:  python3 -I -B closure_2026_12_03/DR4LED2_lane_ledger/build_ledger.py
Commit hashes come from `git log origin/main`: the criteria commit is the origin commit that added the criteria file;
the result commit is the latest origin commit that touched the result file (the version whose word is quoted).
A file that is not on origin is printed as LOCAL ONLY with its local hash.
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rows as R  # noqa: E402

V2 = len(sys.argv) > 1 and sys.argv[1] == 'v2'
OUT = os.path.join(HERE, 'LEDGER_2026-12-03_v2.md' if V2 else 'LEDGER_2026-12-03.md')
if len(sys.argv) > 2:
    OUT = sys.argv[2]
ALL = R.ROWS + (R.ROWS2 if V2 else [])
PASS2 = set(id(r) for r in (R.ROWS2 if V2 else []))


def git(*a):
    return subprocess.run(['git'] + list(a), capture_output=True, text=True).stdout.strip()


def added(ref, path):
    h = git('log', ref, '--diff-filter=A', '--format=%h', '--abbrev=10', '--', path).split()
    return h[-1] if h else ''


def latest(ref, path):
    return git('log', ref, '-1', '--format=%h', '--abbrev=10', '--', path)


def commit_text(kind, path):
    if not path:
        return 'none (no file)'
    f = added if kind == 'crit' else latest
    o = f('origin/main', path)
    if o:
        return o + ' (origin)'
    loc = f('HEAD', path)
    if loc:
        return 'LOCAL ONLY ' + loc
    return 'NOT COMMITTED'


def excerpt(path, key):
    with open(path, encoding='utf-8') as fh:
        for line in fh:
            if key in line:
                s = line.strip().lstrip('#>*-| ').rstrip()
                toks = s.split()
                if len(toks) <= 25:
                    return s
                # cut at the end of the 25th token, keeping the original spacing (verbatim substring)
                pos, n = 0, 0
                for t in toks[:25]:
                    pos = s.index(t, pos) + len(t)
                return s[:pos] + ' ...'
    raise SystemExit('criterion key not found: %r in %s' % (key, path))


def main():
    L = []
    w = L.append
    w('# DR4LED2: every Gaia DR4 lane of 2026-12-01, 12-02 and 12-03, in one place' + (' (version 2)' if V2 else ''))
    w('')
    if V2:
        w('Version 2, written later on 2026-12-03: the first-pass rows of `LEDGER_2026-12-03.md` (unchanged in that file) plus')
        w('%d rows for lanes that landed afterwards, each marked "(added in pass 2)". The closing lists are refreshed from the' % len(R.ROWS2))
        w('files as they stand now; items since settled are listed with where they were settled (section L).')
        w('')
    w('Bookkeeping only. This ledger copies; it computes no number, interprets nothing and gives no verdict. kappa = 1/2 and')
    w('5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. The registered-results ledger of release day is')
    w('`closure_2026_12_02/DR4LED1_result_ledger/LEDGER_dr4_2026_12_02_final.md` (unchanged).')
    w('')
    w('How to read a row:')
    w('- **Class**: REGISTERED (criteria committed before the DR4 data), POST HOC (criteria committed first, data already seen),')
    w('  RED TEAM, AUDIT / TRANSPORT, THEORY, DEPOSIT, DRAFT / WAITING. The class is this ledger\'s bookkeeping tag; the')
    w('  lane\'s own status words are in its files.')
    w('- **Criterion**: a verbatim excerpt (at most 25 words) of the first line of the criteria file that holds the lane\'s word')
    w('  or rule; read the cited file for the full rule.')
    w('- **Word**: copied verbatim from the cited result file, between `[[` and `]]` (markdown emphasis kept as in the file).')
    w('- **Criteria commit**: the origin commit that added the criteria file. **Result commit**: the latest origin commit that')
    w('  touched the result file. LOCAL ONLY means the file is in a local commit not on origin/main.')
    w('- `verify_ledger.py` (beside this file) re-checks every word against the result file at the cited result commit and')
    w('  that every hash is on origin/main; its output is `verify_ledger.out`.')
    w('')
    counts = {}
    for g, title in R.GROUPS:
        rows = [r for r in ALL if r['group'] == g]
        counts[g] = len(rows)
        w('## %s. %s (%d rows)' % (g, title, len(rows)))
        w('')
        for r in rows:
            w('### %s%s' % (r['id'], ' (added in pass 2)' if id(r) in PASS2 else ''))
            w('- ROW: `%s`' % r['id'])
            w('- Folder: `%s`' % r['folder'])
            w('- Question: %s' % r['question'])
            w('- Class: %s' % r['cls'])
            w('- Criterion (`%s`): "%s"' % (r['crit'], excerpt(r['crit'], r['crit_key'])))
            if r['words']:
                w('- Result file: `%s`' % r['res'])
                for foot, word in r['words']:
                    w('- Word (%s): [[%s]]' % (foot, word))
            else:
                w('- Result file: none')
                w('- Word: none (%s)' % r['none'])
            if r['head']:
                w('- Headline: %s' % r['head'])
            w('- Criteria commit: %s' % commit_text('crit', r['crit']))
            w('- Result commit: %s' % commit_text('res', r['res']))
            w('- Failed twin or check: %s' % (r['twin'] or 'none named in the result file'))
            if r.get('waits'):
                w('- Waits for: %s' % r['waits'])
            w('')
    # owner decisions of 12-02 / 12-03
    w('## H. Owner decision files dated 2026-12-02 and 2026-12-03 (titles copied from line 1)')
    w('')
    w('| file | origin commit (added) |')
    w('|---|---|')
    dec = sorted(p for p in os.listdir('prep_2026/gaia_dr4_prep') if p.startswith('OWNER_DECISION_2026-12-0') and
                 p[len('OWNER_DECISION_2026-12-0')] in '23')
    decs = ['prep_2026/gaia_dr4_prep/' + p for p in dec]
    decs += ['closure_2026_12_03/' + p for p in sorted(os.listdir('closure_2026_12_03')) if p.startswith('OWNER_DECISION_')]
    for p in decs:
        w('| `%s` | %s |' % (p, commit_text('crit', p)))
    w('')
    w('## I. Folders of these three days with no criteria, result, pre-registration or decision file (listed, no row)')
    w('')
    for p, why in R.OTHER + (R.OTHER2 if V2 else []):
        w('- `%s`: %s; %s' % (p, why, commit_text('crit', p) if os.path.isfile(p) else 'folder'))
    if V2:
        for line in R.NOT_FOUND:
            w('- Not found: ' + line)
    w('')
    w('## J. Decisions that are the owner\'s and still open (copied from the files named)')
    w('')
    for line in (R.OPEN_DECISIONS2 if V2 else R.OPEN_DECISIONS):
        w('- ' + line)
    w('')
    w('## K. Checks that are owed (copied from the files named)')
    w('')
    for line in (R.OWED2 if V2 else R.OWED):
        w('- ' + line)
    w('')
    if V2:
        w('## L. Settled since the first pass (with where it was settled)')
        w('')
        for line in R.SETTLED2:
            w('- ' + line)
        w('')
        w('## M. Status of first-pass rows that moved (the rows above are unchanged)')
        w('')
        for line in R.STATUS_UPDATES:
            w('- ' + line)
        w('')
    w('Row count by group: ' + ', '.join('%s %d' % (g, counts[g]) for g, _ in R.GROUPS) +
      '; total %d.' % sum(counts.values()))
    w('')
    with open(OUT, 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(L))
    print('wrote', os.path.relpath(OUT), 'rows', sum(counts.values()), counts)


if __name__ == '__main__':
    main()
