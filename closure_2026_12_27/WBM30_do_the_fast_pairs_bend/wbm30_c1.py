"""WBM30, C1: do the planted answers come back? Reads known.out; the word at the end opens or closes the reading (queue30.sh). -> c1.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import re, sys, collections; from pathlib import Path
import numpy as np
R = collections.defaultdict(list); H = Path(__file__).resolve().parent; bad = []
for l in open(H / "known.out"):
    m = re.match(r"(\w+) planted phi ([\d.]+) fast ([\d.]+) .*?phi ([\d.]+) \+- ([\d.]+).*?fast ([\d.]+) \+- ([\d.]+).*?middle ([\d.]+) \+- ([\d.]+)", l)
    if m: R[m[1], float(m[2]), float(m[3])].append([float(m[i]) for i in range(4, 10)])
for (k, a, b), v in sorted(R.items()):
    v = np.array(v); m = v.mean(0); print("%s, planted phi %.1f, psi %.1f, %d skies: phi %.2f (scatter %.2f, stated %.2f) | fast %.2f (%.2f, %.2f) | middle %.2f (%.2f, %.2f)" % (k, a, b, len(v), *[x for i in (0, 2, 4) for x in (m[i], v[:, i].std(ddof=1), m[i + 1])]))
    bad += [(k, a, n) for n, x, t, lim in (("phi", m[0], a, .20), ("fast", m[2], b, .15), ("middle", m[4], b, .15)) if abs(x - t) > lim and k == "pairs"]; bad += [("skies missing", k, a)] if len(v) != 8 else []
print("C1", "PASSED" if not bad and len(R) == 6 else "FAILED: %s" % bad); sys.exit(bool(bad) or len(R) != 6)
