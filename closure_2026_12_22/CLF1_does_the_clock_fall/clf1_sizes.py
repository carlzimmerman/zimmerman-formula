"""CLF1 part A, step 4: what is left of an outside pull when the clock round a galaxy falls, with sizes for the 3,968 discs. python3 -B clf1_sizes.py. No measured warp is read.
A neighbour with a flat curve pulls V^2/d at distance d = k R_3. If the clock falls, the even part of that pull is gone. Left: (a) the tide over the galaxy's own standing halo, (b) the unevenness of the pull over the disc, which is what could still bow it."""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, *[".."] * 2, "_external_data", "syn14_warps"); s = np.load(D + "/sources.npz"); own, rows, dD, Mb = (s[k] for k in ("own", "rows", "dD", "Mb")); m = np.load(D + "/measurement/measurement/new_w1.npz"); L = []
Rd = m["th50"][rows].astype(float) / 206264.806 * dD / 0.941; M = Mb[own]; R3 = 0.0527 * (M / 1e10) ** (1 / 3); x = 3 * Rd / R3; p = np.percentile(x, [16, 50, 84, 95]); GM = 6.6743e-11 * 1.98892e30 / 3.0856776e22 ** 2
L.append(f"3 R_d over R_3 for the {len(x)} discs, 16/50/84/95 per cent: {p.round(3)}; median R_d {1e3*np.median(Rd):.2f} kpc, median R_3 {1e3*np.median(R3):.1f} kpc")
for foot, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    g = lambda r: (lambda n: n / 2 + np.sqrt(n * n / 4 + n * a0))(GM * M / r ** 2); L.append(f"{foot}: own pull at R_3 over a0, median {np.median(g(R3))/a0:.3f}; at 3 R_d {np.median(g(3*Rd))/a0:.2f}")
for k in (1, 1.5, 2, 3, 4, 6, 10):
    # neighbour of the same mass with a flat curve: tide across the own halo over the own pull at R_3 = 1/k^2; pull along the axis over a face-on disc V^2 d/(d^2 + r^2), so it is uneven by (r/d)^2
    d = k * R3; un = (3 * Rd) ** 2 / (d ** 2 + (3 * Rd) ** 2); L.append(f"equal neighbour at {k:g} R_3: tide at the own halo's edge {1/k**2:.3f} of the own pull there; at 3 R_d {np.median((3*Rd/d)**2):.4f} (median) of the own pull; unevenness of the pull over the disc {np.median(un):.4f} of the pull (median), {np.percentile(un,95):.4f} (95 per cent), where a standing clock passes on all of it")
print("\n".join(L)); open(HERE + "/clf1_sizes.out", "w").write("\n".join(L) + "\n")
