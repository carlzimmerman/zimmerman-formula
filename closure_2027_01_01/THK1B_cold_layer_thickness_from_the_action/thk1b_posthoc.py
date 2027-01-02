#!/usr/bin/env python3
"""THK1B, POST_HOC information (DEPARTURES D2; cannot turn a word): read after the frozen scan's numbers were seen.

(1) per count, the stiffness length l at which Phi400 meets W-A (central and 2 sigma) and the K-line, interpolated in the
    frozen scan (thk1b_results.json; no new solve); the largest number of counts that meet both lines at one l;
(2) a stiffness length tied to each body's own size, l = l_MW sqrt(M_b / M_MW) (the ratio of the bodies' radii where the
    pull is a0), on SPARC and the small galaxies, spherical ESTIMATE as in thk1b.py.

    python3 -I -B thk1b_posthoc.py   -> thk1b_posthoc.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os, sys, json, math, importlib.util
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0], "none"]
s = importlib.util.spec_from_file_location("thk1b_ro", os.path.join(HERE, "thk1b.py")); T = importlib.util.module_from_spec(s)
sys.modules["thk1b_ro"] = T; s.loader.exec_module(T)
LOG = []


def say(*a):
    x = " ".join(str(v) for v in a); print(x, flush=True); LOG.append(x)


R = json.load(open(os.path.join(HERE, "thk1b_results.json")))
LS = np.array(T.LSCAN); LF = np.linspace(0.0, 8.0, 1601)
say("THK1B POST_HOC (D2): read after the frozen scan; cannot turn a word")
for foot in T.FOOT:
    sc = R["scan"][foot]; cases = [e["case"] for e in sc["0.0"]]
    P = np.array([[sc[str(l)][i]["Phi400"] for l in T.LSCAN] for i in range(len(cases))])
    K = np.array([[sc[str(l)][i]["KZ035"] for l in T.LSCAN] for i in range(len(cases))])
    Pf = np.array([np.interp(LF, LS, p) for p in P]); Kf = np.array([np.interp(LF, LS, k) for k in K])
    okP = (Pf >= T.PLINE[0]) & (Pf <= T.PLINE[1]); okK = (Kf >= T.KLINE[0]) & (Kf <= T.KLINE[1])
    both = (okP & okK).sum(0); nP = okP.sum(0); nK = okK.sum(0)
    say(f"\n==== {foot}")
    say(f"   most counts on the P-line at one l: {nP.max()} (l {LF[nP.argmax()]:.3f}); on both lines: {both.max()} (l {LF[both.argmax()]:.3f} to {LF[both == both.max()].max():.3f})")
    say("   per count: l where Phi400 = 301.8 | l range on the P-line | l range on the K-line | Newton")
    for i, c in enumerate(cases):
        lc = LF[np.argmin(np.abs(Pf[i] - 301.8))] if Pf[i].min() <= 301.8 <= Pf[i].max() else float("nan")
        rp = LF[okP[i]]; rk = LF[okK[i]]
        say(f"   {c:26s} {lc:5.2f} | {(f'{rp.min():.2f}..{rp.max():.2f}' if len(rp) else 'none'):11s} | "
            f"{(f'{rk.min():.2f}..{rk.max():.2f}' if len(rk) else 'none'):11s} | {sc['0.0'][i]['newton']:6.1f}")
    # a count-free bound: a cold part adding the same amount on every count
    N = np.array([e["newton"] for e in sc["0.0"]])
    best = max(((np.sum((N + d >= T.PLINE[0]) & (N + d <= T.PLINE[1])), d) for d in np.linspace(0, 120, 1201)))
    say(f"   bound: a cold part that adds the same Phi400 on every count puts at most {best[0]} of 25 on the P-line (adding {best[1]:.1f})")

# (2) size-tied stiffness length
Mmw = 4 * math.pi * T.GR.cell_mass(T.M2.RHO["mcm"]).sum()
say(f"\nSize-tied length l = l_MW sqrt(M_b / M_MW), M_MW (McMillan stars + gas) = {Mmw:.3e} Msun")
gals = T.sparc_galaxies()
for foot in T.FOOT:
    a0 = T.A0F[foot]
    for lmw in (0.75, 1.0, 1.25):
        dev = []; rl = []; rs = []
        for g in gals:
            r, gN, go = g["r"], g["gN"], g["gobs"]; Mb = gN[-1] * r[-1] ** 2 / T.G
            l = max(lmw * math.sqrt(max(Mb, 1e5) / Mmw), 1e-3)
            f = T.cold_profile(r, gN, a0); gl = T.law_g(gN, a0)
            gs = np.maximum(T.smoothed_pull(r, f, gN, l, max(30 * r[-1], r[-1] + 30 * max(l, 0.1))), 1e-30)
            dev.append(np.abs(np.log10(gs / gl))); rl.append(np.log10(go / gl)); rs.append(np.log10(go / gs))
        dev = np.concatenate(dev); rl = np.concatenate(rl); rs = np.concatenate(rs)
        dw = []
        for name, M, Re in T.DWARFS:
            l = lmw * math.sqrt(M / Mmw)
            rr = np.geomspace(1e-3 * Re, 200 * Re, 400); gN = T.G * M * rr / (rr ** 2 + Re ** 2) ** 1.5
            f = T.cold_profile(rr, gN, a0); rw = np.array([4 / 3 * Re]); gNw = T.G * M * rw / (rw ** 2 + Re ** 2) ** 1.5
            dw.append(f"{name} {T.smoothed_pull(rw, f, gNw, l, 200 * Re + 30 * max(l, 0.1))[0] / T.law_g(gNw, a0)[0]:.2f}")
        say(f"   {foot} l_MW {lmw:.2f}: SPARC frac > 0.1 dex {np.mean(dev > 0.1):.3f}, rms {np.sqrt(np.mean(rl ** 2)):.4f} -> "
            f"{np.sqrt(np.mean(rs ** 2)):.4f}, mean {np.mean(rl):+.3f} -> {np.mean(rs):+.3f} | isolated small galaxies: " + "; ".join(dw))
open(os.path.join(HERE, "thk1b_posthoc.out"), "w").write("\n".join(LOG) + "\n")
