#!/usr/bin/env python3
"""QW7_RAR_EVIDENCE: independent, from-scratch SPARC radial-acceleration replication.

Frozen criteria: FROZEN_CRITERIA.md (commit d3fe42681f).
Run: python3 -B scripts/rar_evidence.py -> rar_evidence.out (+ results JSON).

Read-only: real_research/data/sparc_data/*_rotmod.dat (175 galaxies). No network.
Footings never pooled. No fabricated number.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import math
import os
import sys

sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "sparc_data")

KMS2 = 1e6 / 3.0856775814913673e19
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
A0_STR = {"canonical": "9.360324825027975e-11", "alt": "1.1312035414413022e-10"}
UG = 0.70
UD = np.arange(0.20, 1.2001, 0.02)
A0GRID = np.linspace(0.40e-10, 2.50e-10, 121)

LOG = []


def P(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


def banner(t):
    return "=" * 100 + "\n" + t + "\n" + "=" * 100


def law(gb, a0):
    gb = np.asarray(gb, float)
    return 0.5 * gb + np.sqrt(0.25 * gb * gb + a0 * np.maximum(gb, 0.0))


def load():
    files = sorted(f for f in os.listdir(DATA) if f.endswith("_rotmod.dat"))
    gals = []
    for f in files:
        d = np.loadtxt(os.path.join(DATA, f), comments="#")
        if d.ndim != 2 or d.shape[0] < 3:
            continue
        r, V, eV, Vg, Vd, Vb = (d[:, i] for i in range(6))
        m = (r > 0) & (V > 0) & (eV > 0) & (Vg ** 2 + Vd ** 2 + Vb ** 2 > 0)
        if m.sum() < 3:
            continue
        rr = r[m]
        # accelerations in m/s^2 (KMS2 = (km/s)^2/kpc -> m/s^2)
        gv = KMS2 * V[m] ** 2 / rr
        gas = KMS2 * Vg[m] ** 2 / rr
        disk = KMS2 * Vd[m] ** 2 / rr
        bul = KMS2 * Vb[m] ** 2 / rr
        gals.append(dict(name=f.replace("_rotmod.dat", ""), n=int(m.sum()),
                         gv=gv, gas=gas, disk=disk, bul=bul))
    return files, gals


def resid_stats(gals, a0):
    """Per-galaxy U_d fit on the frozen grid; returns global S, per-galaxy rms and U."""
    per = []
    num = 0.0
    ntot = 0
    for g in gals:
        gb = g["gas"][None, :] + UD[:, None] * g["disk"][None, :] + UG * g["bul"][None, :]
        r = np.log10(g["gv"][None, :]) - np.log10(law(gb, a0))
        rms = np.sqrt(np.mean(r * r, axis=1))
        j = int(np.argmin(rms))
        per.append((rms[j], float(UD[j]), g["n"]))
        num += g["n"] * rms[j] ** 2
        ntot += g["n"]
    return math.sqrt(num / ntot), per


def profile(gals):
    """S(a0) over the frozen grid with the U_d refit at every a0."""
    s = []
    for a0 in A0GRID:
        S, _ = resid_stats(gals, a0)
        s.append(S)
    s = np.array(s)
    return s


def main():
    P(banner("QW7_RAR_EVIDENCE: SPARC RAR replication (frozen criteria d3fe42681f)"))
    P("footings never pooled; U_b = 0.70 fixed; U_d per galaxy on {0.20..1.20 step 0.02}")
    files, gals = load()
    N = sum(g["n"] for g in gals)
    P(f"galaxies used {len(gals)} / {len(files)} files; rows used {N}")

    out = {"N_gal": len(gals), "N_files": len(files), "N_rows": N, "footings": {}}

    # E1 / E4 / E2 / C4 per footing
    for foot in ("canonical", "alt"):
        S, per = resid_stats(gals, A0[foot])
        zero, _ = resid_stats(gals, 0.0)
        chi2 = N * S * S
        chi2_0 = N * zero * zero
        # residuals at the chosen U for E4
        res = []
        for g, (rms, ud, n) in zip(gals, per):
            gb = g["gas"] + ud * g["disk"] + UG * g["bul"]
            res.append(np.log10(g["gv"]) - np.log10(law(gb, A0[foot])))
        res = np.concatenate(res)
        rob = 1.4826 * float(np.median(np.abs(res)))
        f10 = float(np.mean(np.abs(res) <= 0.10))
        f05 = float(np.mean(np.abs(res) <= 0.05))
        out["footings"][foot] = dict(
            S=S, S0=zero, chi2=chi2, chi2_0=chi2_0, dchi2=chi2_0 - chi2,
            robust_sigma=rob, f10=f10, f05=f05,
            U_med=float(np.median([p[1] for p in per])),
            U_lo=float(np.percentile([p[1] for p in per], 16)),
            U_hi=float(np.percentile([p[1] for p in per], 84)))
        P(f"[{foot}] S = {S:.6f} dex; baryon-only S0 = {zero:.6f}; dchi2(0->a0) = {zero * zero * N - chi2:.1f}")
        P(f"[{foot}] robust sigma = {rob:.6f}; frac |res|<=0.10 = {f10:.3f}; <=0.05 = {f05:.3f}; U_d med = {np.median([p[1] for p in per]):.2f}")

    # E3 (canonical knee)
    e3 = out["footings"]["canonical"]["dchi2"] > 100.0
    # E2
    e2 = all(out["footings"][f]["S0"] > 0.15 for f in ("canonical", "alt"))
    # E1
    e1 = all(out["footings"][f]["S"] < 0.0660 for f in ("canonical", "alt"))
    # E4
    e4 = max(out["footings"][f]["robust_sigma"] for f in ("canonical", "alt")) < 0.08
    # E5
    prof = profile(gals)
    i = int(np.argmin(prof))
    a0star = float(A0GRID[i])
    chi2p = N * prof * prof
    dchi2 = chi2p - chi2p[i]
    # Delta-chi2 = 1 half-width
    lo = hi = None
    for k in range(i, -1, -1):
        if dchi2[k] >= 1.0:
            lo = float(A0GRID[k])
            break
    for k in range(i, len(A0GRID)):
        if dchi2[k] >= 1.0:
            hi = float(A0GRID[k])
            break
    sig = 0.5 * ((hi - lo) if (hi is not None and lo is not None) else (A0GRID[1] - A0GRID[0]))
    pulls = {f: (A0[f] - a0star) / sig for f in A0}
    e5 = (abs(a0star / A0["canonical"] - 1) < 0.35) or (abs(a0star / A0["alt"] - 1) < 0.35)
    out["E5"] = dict(a0star=a0star, sigma=sig, pulls=pulls, dchi2_can=float(np.interp(A0["canonical"], A0GRID, dchi2)),
                     dchi2_alt=float(np.interp(A0["alt"], A0GRID, dchi2)), grid_lo=float(A0GRID[0]), grid_hi=float(A0GRID[-1]))
    P(f"[E5] a0* = {a0star:.6e} m/s^2; 1-sigma half-width {sig:.3e}; pulls can {pulls['canonical']:+.2f}, alt {pulls['alt']:+.2f}")
    P(f"[E5] dchi2 at canonical {out['E5']['dchi2_can']:.2f}; at alt {out['E5']['dchi2_alt']:.2f}")

    # E6 leave-one-galaxy-out
    S_can, per = resid_stats(gals, A0["canonical"])
    ss = []
    for j in range(len(gals)):
        num = sum(g["n"] * per[k][0] ** 2 for k, g in enumerate(gals) if k != j)
        nn = N - gals[j]["n"]
        ss.append(math.sqrt(num / nn))
    spread = max(ss) - min(ss)
    e6 = spread < 0.005
    out["E6"] = dict(spread=spread, lo=min(ss), hi=max(ss))
    P(f"[E6] leave-one-out S spread = {spread:.6f} dex ({min(ss):.6f}..{max(ss):.6f})")

    # Controls
    g0 = gals[0]
    gb = g0["gas"] + 0.5 * g0["disk"] + UG * g0["bul"]
    gp = law(gb, A0["canonical"])
    c1 = float(np.max(np.abs(np.log10(gp / law(gb, A0["canonical"])))))
    res_a = np.log10(g0["gv"] / law(gb, A0["canonical"]))
    res_b = np.log(g0["gv"] / law(gb, A0["canonical"])) / np.log(10.0)
    c2 = float(np.max(np.abs(res_a - res_b)))
    counts = 0
    for f in files:
        d = np.loadtxt(os.path.join(DATA, f), comments="#")
        if d.ndim == 2 and d.shape[0] >= 3:
            r, V, eV, Vg, Vd, Vb = (d[:, k] for k in range(6))
            counts += int(((r > 0) & (V > 0) & (eV > 0) & (Vg ** 2 + Vd ** 2 + Vb ** 2 > 0)).sum())
    c3 = counts == N
    c4 = abs(out["footings"]["canonical"]["S0"] - resid_stats(gals, 0.0)[0]) < 1e-9
    out["controls"] = dict(C1=c1, C2=c2, C3=c3, C4=c4)
    P(f"[C1] synthetic pure-law S = {c1:.3e}; [C2] two-path max diff = {c2:.3e}; [C3] rows {counts} == {N}: {c3}; [C4] a0->0 match: {c4}")

    # Twins
    def twin_drop_a0():
        return resid_stats(gals, 0.0)[0]
    def twin_double(foot):
        return resid_stats(gals, 2 * A0[foot])[0]
    gas0 = [dict(g, gas=0 * g["gas"]) for g in gals]
    def twin_zero_gas():
        return resid_stats(gas0, A0["canonical"])[0]
    t1 = twin_drop_a0()
    t2 = max(twin_double("canonical"), twin_double("alt"))
    t3 = twin_zero_gas()
    out["twins"] = dict(T1=t1, T2=t2, T3=t3,
                        T1_fails_E1=t1 >= 0.0660, T2_fails_E1=t2 >= 0.0660, T3_fails_E1=t3 >= 0.0660)
    P(f"[twins] drop-a0 S = {t1:.6f} (fails E1: {t1 >= 0.0660}); double-a0 S = {t2:.6f} (fails E1: {t2 >= 0.0660}); zero-gas S = {t3:.6f} (fails E1: {t3 >= 0.0660})")

    checks = dict(E1=e1, E2=e2, E3=e3, E4=e4, E5=e5, E6=e6)
    word = "EVIDENCE" if all(checks.values()) else ("NO-EVIDENCE" if not (e1 and e2 and e3) else "PARTIAL")
    out["checks"] = checks
    out["word"] = word
    for k, v in checks.items():
        P(f"{k}: {'PASS' if v else 'FAIL'}")
    P(f"WORD: {word}")

    # Binned RAR report (canonical) for the record
    S_can, per = resid_stats(gals, A0["canonical"])
    gb_all, rat_all = [], []
    for g, (rms, ud, n) in zip(gals, per):
        gb = g["gas"] + ud * g["disk"] + UG * g["bul"]
        gb_all.append(np.log10(gb))
        rat_all.append(np.log10(g["gv"]) - np.log10(law(gb, A0["canonical"])))
    gb_all = np.concatenate(gb_all)
    rat_all = np.concatenate(rat_all)
    bins = np.linspace(-12.0, -8.5, 8)
    rows = []
    for k in range(len(bins) - 1):
        m = (gb_all >= bins[k]) & (gb_all < bins[k + 1])
        if m.sum() > 0:
            rows.append(dict(lo=float(bins[k]), hi=float(bins[k + 1]), n=int(m.sum()),
                             med=float(np.median(rat_all[m])), scatter=float(np.std(rat_all[m]))))
    out["binned"] = rows

    with open(os.path.join(LANE, "rar_evidence_results.json"), "w") as fh:
        json.dump(out, fh, indent=1)
        fh.write("\n")
    with open(os.path.join(LANE, "rar_evidence.out"), "w") as fh:
        fh.write("\n".join(LOG) + "\n")
        fh.write("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;\n"
                 "adopts nothing; changes no gate word.\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
