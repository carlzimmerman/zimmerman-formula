"""Checks this archive: every file against SHA256SUMS, then the paper's tables against the stored readings. Needs Python 3 and numpy.  python3 -B check.py"""
import hashlib, os, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); L = [l.split('  ', 1) for l in open(os.path.join(H, 'SHA256SUMS')).read().splitlines()]
bad = [n for h, n in L if not os.path.exists(os.path.join(H, n)) or hashlib.sha256(open(os.path.join(H, n), 'rb').read()).hexdigest() != h]
print('%d files, %d not as listed' % (len(L), len(bad)), *bad)
r = subprocess.run([sys.executable, '-B', os.path.join(H, 'closure_2026_12_27', 'GFL2N_crispy_galaxy_from_lumps_paper', 'gfl2n_check.py')], capture_output=True, text=True); print((r.stdout.strip().splitlines() or ['no output'])[-1], r.stderr[-300:])
print('ALL GOOD' if not bad and r.returncode == 0 else 'SOMETHING IS WRONG'); sys.exit(1 if bad or r.returncode else 0)
