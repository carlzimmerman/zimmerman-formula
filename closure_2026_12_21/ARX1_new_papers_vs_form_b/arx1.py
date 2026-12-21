#!/usr/bin/env python3
"""ARX1: rows 2-5 of FROZEN_CRITERIA.md.   python3 -B arx1.py            (ARX1_MUTATE=1 or 2: must exit 1; writes nothing over the main output)
kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing.
"""
import glob, json, math, os, sys
import numpy as np
from scipy import stats, optimize

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); MUT = os.environ.get("ARX1_MUTATE", "")
G, MSUN, KPC = 6.6743e-11, 1.98847e30, 3.0856775814913673e19; A0 = {"canonical": 9.36e-11, "alt": 1.13e-10}; LOG = []; BAD = []
def say(s=""): print(s); LOG.append(s)
def law(gN, a0): return gN if MUT == "1" else 0.5 * (gN + np.sqrt(gN * gN + 4 * a0 * gN))
def nu(gN, a0): return gN / (1 - np.exp(-np.sqrt(gN / a0)))
def check(n, ok): say(f"  check {n}: {'PASS' if ok else 'FAIL'}"); BAD.extend([] if ok else [n])
def word(d): return "AGREES" if d <= 2 else ("DISAGREES" if d >= 3 else "CAN'T TELL")
def dist(v, s, lo, hi): return max(lo - v, v - hi, 0.0) / s

say("ARX1. Information; kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing." + (f"  MUTATE={MUT}" if MUT else ""))
P = json.load(open(os.path.join(ROOT, "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json")))

say("\n== 2. Bai et al. 2611.02653: NGC 5466 stream (Gaia DR3), R0 8.122 ==")
V50 = lambda M: math.sqrt(G * M * 1e11 * MSUN / (50 * KPC)) / 1e3
v, s = V50(4.59), 0.5 * (V50(4.59 + 0.48) - V50(4.59 - 0.37)); say(f"  M(<50 kpc) 4.59 +0.48 -0.37 e11 -> V(50) {v:.1f} +- {s:.1f} km/s")
SEAL = {"canonical": ((176.1, 184.5), (217.58, 234.73)), "alt": ((183.8, 192.4), (222.86, 240.03))}   # OCR1/MWB1 printouts of the sealed bands
for f, (b5, b0) in SEAL.items():
    d5, d0 = dist(v, s, *b5), dist(239.56, 1.45, *b0); say(f"  [{f}] V50 form B {b5[0]}..{b5[1]}: d {d5:.2f} {word(d5)}; V_c(R0) 239.56 +- 1.45 against {b0[0]}..{b0[1]}: d {d0:.2f}")
say(f"  predicted halo V50 169.7..192.6: d {dist(v, s, 169.7, 192.6):.2f}. V_c(R0) is a statistical error on a fixed baryon model with a free halo: no word.")

say("\n== 3. Lee et al. 2612.00076: 345 MaNGA spirals, Table 1, shape only ==")
Z = np.array([.0038, .0065, .0110, .0189, .0322, .0549, .0937, .1599, .2729, .4658, .7949, 1.3566])
Y = np.array([.1491, .1439, .2358, .2379, .2866, .3828, .4719, .5807, .7032, .8486, 1.0654, 1.0725])
E = np.array([.0775, .0402, .0404, .0208, .0139, .0132, .0126, .0139, .0181, .0362, .0733, .1152])
P2 = np.array([.1507, .1647, .1947, .2407, .3027, .3807, .4747, .5847, .7107, .8527, 1.0107])
lz = np.log(Z[:11]); check(f"A paper's polynomial against its table (max difference {np.max(abs(.0280 * lz**2 + .3234 * lz + 1.0835 - P2)):.4f})", np.max(abs(.0280 * lz**2 + .3234 * lz + 1.0835 - P2)) < 0.003)
adS = 299792458.0 * 73e3 / 3.0856775814913673e22; gN = Z * adS; say(f"  a_dS = c H0 (73) = {adS:.3e} m/s2; bins g_N {gN[0]:.2e} to {gN[-1]:.2e}")
def sharp(g, a0): return np.where(g >= adS, g, np.maximum(g, np.sqrt(1.63e-10 * g)))
def fit(m, y=Y, e=E):     # one free factor on alpha: y = C * model
    C = np.sum(y * m / e**2) / np.sum(m * m / e**2); return C, float(np.sum(((y - C * m) / e) ** 2))
def fitN(fn, a0, y=Y):    # one free factor on the masses: g_N -> k g_N, then y/x moves on both axes
    h = lambda lk: float(np.sum(((y - np.exp(-lk) * (np.exp(lk) * gN) / fn(np.exp(lk) * gN, a0)) / E) ** 2))
    r = optimize.minimize_scalar(h, bounds=(-2.5, 2.5), method="bounded"); return math.exp(r.x), r.fun
ROW3 = {}
if not MUT:
    C, c2 = fit(gN / law(gN, A0["alt"]), gN / law(gN, A0["alt"])); check(f"B planted form B table: C {C:.6f}, chi2 {c2:.1e}", abs(C - 1) < 1e-9 and c2 < 1e-12)
for nm, fn, a in (("form B canonical", law, A0["canonical"]), ("form B alt", law, A0["alt"]), ("sealed kernel canonical", nu, A0["canonical"]), ("sealed kernel alt", nu, A0["alt"]), ("the paper's sharp rule", sharp, 0.0)):
    C, c = fit(gN / fn(gN, a)); k, ck = fitN(fn, a); pC, pk = stats.chi2.sf(c, 11), stats.chi2.sf(ck, 11); ROW3[nm] = (C, c, pC, k, ck, pk)
    say(f"  {nm:<24} factor on velocity^2: C {C:.3f}, chi2 {c:6.1f}/11, p {pC:.2g};   factor on mass: k {k:.3f}, chi2 {ck:6.1f}/11, p {pk:.2g}")
for f in A0:
    r = ROW3[f"form B {f}"]; w = "AGREES" if min(r[2], r[5]) >= 0.05 else ("DISAGREES" if max(r[2], r[5]) < 0.0027 else "CAN'T TELL"); say(f"  [{f}] shape word: {w}")
m = gN / law(gN, A0["canonical"]); C = ROW3["form B canonical"][0]
if MUT != "1":
    say("  canonical, bin by bin (data / C x form B / pull): " + "; ".join(f"{z:.3g}: {y:.2f}/{C * q:.2f}/{(y - C * q) / e:+.1f}" for z, y, q, e in zip(Z, Y, m, E)))
    F = lambda p: float(np.sum(((Y - p[0] * gN / law(gN, 10 ** p[1])) / E) ** 2)); r = optimize.minimize(F, [1.0, -10], method="Nelder-Mead"); say(f"  with a0 free too: a0 {10 ** r.x[1]:.2e}, C {r.x[0]:.3f}, chi2 {r.fun:.1f}/10 (degenerate with C; no a0 claimed)")

if not MUT:
    say("  POST HOC (added after the first run, information): is this specific to form B, and what would it take?")
    C, c = fit(gN / nu(gN, 1.2e-10)); k, ck = fitN(nu, 1.2e-10); say(f"    the empirical relation SPARC follows (a0 1.2e-10): C {C:.3f}, chi2 {c:.1f}/11, p {stats.chi2.sf(c, 11):.1g}; on mass k {k:.3f}, chi2 {ck:.1f}/11, p {stats.chi2.sf(ck, 11):.1g}")
    say(f"    bins above 1 (g below Newton, impossible for any law with g >= g_N at C = 1): {int((Y > 1).sum())} of 12")
    for f, a in A0.items():
        for t in np.arange(0, 0.5, 0.005):
            m = gN / law(gN, a); C, c = fit(m, Y, np.hypot(E, t * Y))
            if stats.chi2.sf(c, 11) >= 0.05: say(f"    [{f}] an extra independent error of {100 * t:.1f} % per bin brings form B to p = 0.05"); break
say("\n== 4. Sosna 2608.08945: SPARC residual against compactness ==")
T = {}
for ln in open(os.path.join(ROOT, "real_research/data/SPARC_Lelli2016c.mrt")):
    w = ln.split()
    if len(w) >= 18 and w[1].isdigit() and w[17].isdigit():
        try: T[w[0]] = dict(inc=float(w[5]), L=float(w[7]), Reff=float(w[9]), MHI=float(w[13]), Q=int(w[17]))
        except ValueError: pass
rows = []
for n, t in T.items():
    fn = os.path.join(ROOT, f"real_research/data/sparc_data/{n}_rotmod.dat")
    if not os.path.exists(fn) or not (t["Q"] <= 3 and 30 < t["inc"] < 80): continue
    D = np.atleast_2d(np.loadtxt(fn)); R, V, Vg, Vd, Vb = D[:, 0], D[:, 1], D[:, 3], D[:, 4], D[:, 5]
    b = (Vg * abs(Vg) + 0.5 * Vd * abs(Vd) + 0.7 * Vb * abs(Vb)) * 1e6 / (R * KPC); o = V**2 * 1e6 / (R * KPC); ok = (b > 0) & (o > 0) & (R > 0)
    if ok.sum() < 5: continue
    M = 0.5 * t["L"] + 1.33 * t["MHI"]; rows.append((n, np.log10(M), np.log10(M / t["Reff"]), t["Q"], t["inc"], b[ok], o[ok]))
N = len(rows); lM, lam, Q, inc = (np.array([r[i] for r in rows], float) for i in (1, 2, 3, 4)); med = np.array([np.median(np.log10(r[5])) for r in rows]); low = med < np.median(med)
def partial(x, y, Zc):
    A = np.column_stack([np.ones(len(x))] + Zc); f = lambda q: q - A @ np.linalg.lstsq(A, q, rcond=None)[0]; r = float(np.corrcoef(f(x), f(y))[0, 1]); nu_ = len(x) - 2 - len(Zc)
    return r, float(2 * stats.t.sf(abs(r) * math.sqrt(nu_ / (1 - r * r)), nu_))
ROW4 = {}; rng = np.random.default_rng(61206)
for nm, fn, a in (("empirical relation 1.2e-10", nu, 1.2e-10), ("form B canonical", law, A0["canonical"]), ("form B alt", law, A0["alt"])):
    d = np.array([np.median(np.log10(r[6]) - np.log10(fn(r[5], a))) for r in rows])
    if MUT == "2": d = rng.permutation(d)
    pe, sr = stats.pearsonr(lam[low], d[low]), stats.spearmanr(lam[low], d[low]); pr, pp = partial(lam[low], d[low], [lM[low], Q[low], inc[low]]); al = stats.pearsonr(lam[~low], d[~low]); rm = stats.pearsonr(lM[low], d[low])
    ROW4[nm] = (float(pe[0]), float(pe[1]), float(sr[1]), pr, pp)
    say(f"  {nm:<27} low half N {int(low.sum())}: Pearson r {pe[0]:+.3f} (p {pe[1]:.1e}), Spearman {sr[0]:+.3f} (p {sr[1]:.1e}); at fixed mass, Q, inclination r {pr:+.3f} (p {pp:.2g}); with baryonic mass {rm[0]:+.3f}; high half r {al[0]:+.3f} (p {al[1]:.2g}); median residual low {np.median(d[low]):+.3f}, high {np.median(d[~low]):+.3f} dex, scatter {np.std(d[low]):.3f}")
say(f"  sample N {N} (paper 126); split at log g_bar {np.median(med):.3f} (paper -10.926)")
if MUT != "2": check("C sample within 5 % and r within 0.1 of 0.464", abs(N - 126) <= 6.3 and abs(ROW4["empirical relation 1.2e-10"][0] - 0.464) < 0.1)
for f in A0:
    r = ROW4[f"form B {f}"]; pv = (r[1], r[2], r[4]); say(f"  [{f}] word: " + ("DISAGREES" if max(pv) < 0.0027 else ("AGREES" if min(pv) > 0.05 else "CAN'T TELL")))

say("\n== 5. Le et al. 2608.19326: TTT J1237327+143535, M* = (2.2 +- 0.4)e6, no velocity measured ==")
for f, a in A0.items():
    q = [1e-3 * (4 / 81 * G * M * 1e6 * MSUN * a) ** 0.25 for M in (1.8, 2.2, 2.6)]; g = 1e-3 * (4 / 81 * G * 12.2e6 * MSUN * a) ** 0.25
    say(f"  [{f}] isolated sigma_los {q[1]:.1f} km/s ({q[0]:.1f} to {q[2]:.1f}); with the HI upper limit of 1e7 added {g:.1f}. Virgo's own field lowers it: an upper limit.")
if MUT == "1": check("M1 Newton is rejected by row 3 (must read FAIL here = detected)", max(ROW3["form B canonical"][2], ROW3["form B canonical"][5]) > 1e-6)
if MUT == "2": check("M2 shuffled residuals keep a correlation (must read FAIL here = detected)", ROW4["empirical relation 1.2e-10"][1] < 0.05)
say(f"\nchecks failed: {len(BAD)}" + (" (a MUTATE run: failed means DETECTED)" if MUT else ""))
open(os.path.join(HERE, f"arx1{'_MUTATE' + MUT if MUT else ''}.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)
