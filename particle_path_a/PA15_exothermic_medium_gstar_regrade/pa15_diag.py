# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA15 grid diagnosis on SYNTHETIC galaxies only (no SPARC half-A number is computed here).
Loads PA13's physics read-only (pa13.py executed up to its grid line; nothing copied) and measures, for three synthetic
exponential discs (L36 = 0.1, 1, 10 x 1e9 Lsun) with PA7's M-DM medians, the K5 statistic max |log g(n) - log g(2n)| over
40 data radii 0.2-15 kpc x h-scaled and all 91 Upsilon, for n = 400 ... 25600, and the time per halo evaluation.
    nice -n 15 python3 -I -B pa15_diag.py -> pa15_diag.out / pa15_diag.json
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); P13F = os.path.join(HERE, "..", "PA13_exothermic_two_state_medium", "pa13.py")
src = open(P13F).read(); cut = src.index("RG = np.geomspace(1e-3, RMAX, 3200)")
P13 = {"__file__": P13F, "__name__": "pa13_prefix"}; sv = sys.argv; sys.argv = [P13F]
try: exec(compile(src[:cut], P13F, "exec"), P13)
finally: sys.argv = sv; os.chdir(HERE)
P7, UPS, GK, B0 = P13["P7"], P13["UPS"], P13["GK"], P13["B0"]
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
P(P13["P5"].BANNER); P("PA15 grid diagnosis, synthetic exponential discs only (no SPARC number).")
res = {}
for L36, h in ((0.1, 0.8), (1.0, 1.5), (10.0, 3.0)):
    q = {"R": np.geomspace(0.2 * h / 1.5, 15 * h / 1.5, 40), "meta": {"L36": L36}}
    lM = P7.lm200_of_ms(P7.lms_of(q, UPS), "M", "DM"); lc = np.log10(P7.c_rel(lM, "DM"))
    def mb(rg): return (UPS[:, None] * L36 * 1e9) * (1 - (1 + rg[None, :] / h) * np.exp(-rg[None, :] / h))
    gs = {}; ts = {}
    for n in (400, 800, 1600, 3200, 6400, 12800, 25600, 51200):
        rg = np.geomspace(1e-3, 300.0, n); t = time.time(); gs[n] = P13["halo_g"](q, lM, lc, B0, rg, mb(rg)); ts[n] = time.time() - t
    lad = {}
    for n in (400, 800, 1600, 3200, 6400, 12800, 25600):
        d = np.abs(np.log10(gs[n]) - np.log10(gs[2 * n])); i = np.unravel_index(np.argmax(d), d.shape)
        lad[n] = dict(k5=float(d.max()), R_at_max=float(q["R"][i[0]]), U_at_max=float(UPS[i[1]]), t_n=ts[n])
    res[f"L36={L36}"] = lad
    P(f"L36 {L36} (h {h} kpc, lM200 at U 0.5 {lM[P13['I50']]:.2f}):")
    for n, v in lad.items(): P(f"   n {n:6d} vs {2 * n:6d}: K5 {v['k5']:.5f} dex (R {v['R_at_max']:.2f} kpc, U {v['U_at_max']:.2f}); halo eval {v['t_n']:.3f} s")
json.dump(res, open(os.path.join(HERE, "pa15_diag.json"), "w"), indent=1)
open(os.path.join(HERE, "pa15_diag.out"), "w").write("\n".join(OUT) + "\nkappa = 1/2 and 5.41 FITTED. Adopts nothing.\n")
