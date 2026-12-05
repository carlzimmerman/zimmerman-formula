#!/usr/bin/env python3
"""FMC6 shell-projection check (POST HOC, DEPARTURES D2; raised by the independent review): KRR1's cyl_from_M3 / esd_at on a
thin shell M3(r) = m H(r - r0) against the analytic projection, M2(R) = m [1 - sqrt(1 - R^2/r0^2)] (R < r0), m (R >= r0),
ESD = M2/(pi R^2) - Sigma with Sigma = m / (2 pi r0 sqrt(r0^2 - R^2)) inside. Errors are printed at B21's graded radii in
G1M / G3M, as a fraction of the shell's own outside ESD m/(pi R^2). Information; adopts nothing."""
import math, os, sys, io, contextlib
import numpy as np
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
K = os.path.join(REPO, "closure_2026_11_24", "KRR1_kids_large_radius_reread", "krr1.py"); src = open(K).read()
cut = src.index("# ---------------- record inputs"); NS = {"__file__": K, "__name__": "krr1_head"}; _a = sys.argv; sys.argv = [K]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], K, "exec"), NS)
sys.argv = _a; RR = NS["RR"]; GIDX = NS["GIDX"]; esd_at = NS["esd_at"]
sel = sorted(set(int(i) % 15 for g in ("G1M", "G3M") for i in GIDX[g])); Rg = RR[sel]
m = 1e12; worst = 0.0; lines = []
for r0 in (0.15, 0.3, 0.5, 0.84, 1.2, 2.0):
    M3 = lambda r, r0=r0: m * (np.asarray(r, float) >= r0)
    e_num = esd_at(M3, Rg)
    M2a = np.where(Rg < r0, m * (1 - np.sqrt(np.clip(1 - (Rg / r0) ** 2, 0, None))), m)
    Sig = np.where(Rg < r0, m / (2 * math.pi * r0 * np.sqrt(np.clip(r0 ** 2 - Rg ** 2, 1e-300, None))), 0.0)
    e_an = (M2a / (math.pi * Rg ** 2) - Sig) / 1e12
    ref = m / (math.pi * Rg ** 2) / 1e12
    far = np.abs(Rg - r0) / r0 > 0.15                       # away from the shell's own 1/sqrt edge
    err = np.abs(e_num - e_an) / ref
    w = float(err[far].max()) if far.any() else float("nan"); worst = max(worst, w if not math.isnan(w) else 0)
    lines.append(f"r0 {r0:4.2f} Mpc: max |ESD_harness - ESD_exact| / (m / pi R^2) over graded G1M/G3M radii with |R - r0| > 0.15 r0: {w:.2e}; "
                 f"at every radius: {float(err.max()):.2e} (R = {', '.join(f'{x:.2f}' for x in Rg)})")
out = "\n".join(lines + [f"WORST (away from the edge): {worst:.2e}"])
print(out); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fmc6_shell_check.out"), "w").write(out + "\n")
