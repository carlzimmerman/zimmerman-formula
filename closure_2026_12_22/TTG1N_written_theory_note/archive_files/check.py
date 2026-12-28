"""Checks this archive: every file against SHA256SUMS, then every number of the paper against the pages and outputs stored here. Needs Python 3 only.  python3 -B check.py"""
import hashlib, os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); L = [l.split('  ', 1) for l in open(os.path.join(H, 'SHA256SUMS')).read().splitlines()]
bad = [n for h, n in L if not os.path.exists(os.path.join(H, n)) or hashlib.sha256(open(os.path.join(H, n), 'rb').read()).hexdigest() != h]
print('%d files, %d not as listed' % (len(L), len(bad)), *bad)
P = os.path.join(H, 'closure_2026_12_22', 'TTG1N_written_theory_note', 'trace_numbers.py'); s = open(P, encoding='utf-8').read()
a = s[s.index('def raw(p):'):s.index('sq = lambda')]; s = s.replace(a, 'def raw(p):\n    f = os.path.join(REPO, p)\n    if p not in seen: seen[p] = open(f, encoding="utf-8").read() if os.path.exists(f) else ""\n    if not seen[p]: bad.append("not in the archive: " + p)\n    return seen[p]\n')      # in the archive the pages are read from its own files, not from git
sys.argv = [P, '--final']; code = 0
try: exec(compile(s, P, 'exec'), {'__file__': P, '__name__': '__main__'})
except SystemExit as e: code = e.code or 0
print('ALL GOOD' if not bad and code == 0 else 'SOMETHING IS WRONG'); sys.exit(1 if bad or code else 0)
