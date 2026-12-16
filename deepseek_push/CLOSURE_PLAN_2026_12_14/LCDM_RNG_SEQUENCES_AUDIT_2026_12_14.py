#!/usr/bin/env python3
"""LCDM_RNG_SEQUENCES_AUDIT (2026-12-14): find every random-number-generator entry point in the
record's LambdaCDM / w0waCDM / a0(z) data pipeline (prep_2026/a0z_crossscale, real_research
xu2026 w0waCDM, fable L273, hunt h104), list the seeds, flag re-used sequences, and measure
whether the shared default_rng(0) changes a quoted number. Information only.

Run: python3 -B LCDM_RNG_SEQUENCES_AUDIT_2026_12_14.py  (writes .out via tee)
"""
import re, os, glob

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
FILES = sorted(glob.glob(os.path.join(REPO, "prep_2026", "a0z_crossscale", "*.py"))) + [
    os.path.join(REPO, "real_research", "reviews", "xu2026_w0wacdm_confront.py"),
    os.path.join(REPO, "fable_independent_2026", "L273_desi_a0z_band.py"),
    os.path.join(REPO, "hunt_2026", "h104_w0wa_from_a0z.py"),
]
PAT = re.compile(r"(default_rng\(([^)]*)\)|np\.random\.seed\(([^)]*)\)|RandomState\(([^)]*)\)|\bseed\s*=\s*([0-9]+))")
hits = []
for f in FILES:
    if not os.path.exists(f): continue
    for i, line in enumerate(open(f, errors="ignore"), 1):
        m = PAT.search(line)
        if m:
            seed = next(g for g in m.groups()[1:] if g is not None)
            hits.append((os.path.relpath(f, REPO), i, m.group(1)[:48], seed.strip(), line.strip()[:110]))
print(f"# LCDM_RNG_SEQUENCES_AUDIT 2026-12-14 — {len(FILES)} scripts scanned; {len(hits)} RNG entry points")
from collections import Counter
c = Counter(h[3] for h in hits)
print("seed frequency:", dict(c))
print()
for h in hits:
    print(f"{h[0]}:{h[1]}  [{h[2]}]  seed={h[3]}   | {h[4]}")
print()
# sequence identity demonstration
import numpy as np
a = np.random.default_rng(0).standard_normal((3, 2))
b = np.random.default_rng(0).standard_normal((3, 2))
print("default_rng(0) twice gives identical normals:", bool(np.array_equal(a, b)), a[0].tolist())
# how much does shared seed 0 matter for the quoted DESI a0(3)/a0(0) band?
combos = [("Pantheon+", -0.838, 0.055, -0.62, 0.22, -0.86),
          ("DESY5", -0.752, 0.057, -0.86, 0.22, -0.86),
          ("Union3", -0.667, 0.088, -1.09, 0.31, -0.87)]
N = 200000
def band(w0, sw0, wa, swa, rho, seed):
    L = np.linalg.cholesky(np.array([[sw0**2, rho*sw0*swa], [rho*sw0*swa, swa**2]]))
    g = np.random.default_rng(seed)
    p = np.array([w0, wa]) + g.standard_normal((N, 2)) @ L.T
    W0, WA = p[:, 0], p[:, 1]
    r = np.sqrt((1+3.0)**(3*(1+W0+WA)) * np.exp(-3*WA*3.0/(1+3.0)))
    return float(np.median(r)), float(np.percentile(r, 16)), float(np.percentile(r, 84))
print("\nDESI DR2 combos, a0(3)/a0(0) = sqrt(rho_DE(3)/rho_DE,0) [canonical rho_DE footing]")
same = [band(*c[1:], seed=0) for c in combos]
indep = [band(*c[1:], seed=100 + i) for i, c in enumerate(combos)]
for c, s, t in zip(combos, same, indep):
    print(f"  {c[0]:10s} shared-seed-0: {s[0]:.4f} [{s[1]:.4f}, {s[2]:.4f}]   independent-seed: {t[0]:.4f} [{t[1]:.4f}, {t[2]:.4f}]")
print("max |median(shared) - median(independent)| = %.5f" % max(abs(a[0]-b[0]) for a, b in zip(same, indep)))
print("\nNote: every Cholesky draw in these scripts resets default_rng(0) per dataset, so the three")
print("SNe combinations reuse the same standard-normal stream. With N=200000 the percentile shift")
print("is ~1e-4 (negligible); the reuse matters only where a number averages across the combos")
print("as if their MC errors were independent (desi_posterior_a0z.py SUMMARY averages the sigmas).")
print("\nInformation only; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
