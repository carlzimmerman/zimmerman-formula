"""UNL1: the unlit body (FROZEN_CRITERIA.md). A sum at rest for the 143 gas-rich ultra-diffuse galaxies of HBM4's loader.

    python3 -B unl1.py            the known answers, the vote, what is shown      -> unl1.out, unl1.json
    python3 -B unl1.py sab        sabotage: ten times the charge                  -> unl1_SAB_amount.out

Masses, radii and the point-mass pull are HBM4's loader's own (it is imported, not copied). Nothing is fetched.
"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24", "HBM4_second_program")); import load as hbm4
G, MSUN, KPC = hbm4.G, hbm4.MSUN, hbm4.KPC; A0 = hbm4.A0
H0 = 67.4e3 / (1e3 * KPC); RHOC = 3 * H0 ** 2 / (8 * np.pi * G); OM = 0.315; D0 = 0.08 / 1.08; RATIO = 5.41
MEAS = {"alt": {"AC": (-0.352, -0.510, -0.187), "A": -0.297, "C": -0.412}, "canonical": {"AC": (-0.314, -0.472, -0.149), "A": -0.256, "C": -0.372}}
L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)

def m(x): return np.log1p(x) - x / (1 + x)
def law(gN, a0): return gN * (0.5 + np.sqrt(0.25 + a0 / gN))                      # gN = g^2/(a0 + g)
def edge(Mtot, dens): return (3 * Mtot * MSUN / (4 * np.pi * 200 * dens)) ** (1 / 3.)   # metres
def mid_pull(Mc, r200, c): return G * Mc * MSUN * c ** 2 / (2 * m(c) * r200 ** 2)  # the form's pull at its middle
def c_top(Mc, r200, a0):
    """largest concentration for which the largest own pull stays below D0 a0"""
    lo, hi = np.full(len(Mc), 0.02), np.full(len(Mc), 500.)
    for _ in range(80):
        c = np.sqrt(lo * hi); up = mid_pull(Mc, r200, c) > D0 * a0; hi = np.where(up, c, hi); lo = np.where(up, lo, c)
    return np.sqrt(lo * hi)
def cold_in(Mc, r200, c, R): x = np.minimum(R * KPC / r200, 1.); return Mc * m(c * x) / m(c)      # Msun inside R

def body(g, a0, k=1., star=1., dens=None, amount=1.):
    """per galaxy: the law's pull, and the unlit pull at R for c = 3, the middle, c_top"""
    Mb = star * g["Ms"] + 1.33 * g["MHI"]; R = g["R"]; gN = G * Mb * MSUN / (R * KPC) ** 2; Mc = amount * RATIO * Mb / k
    r200 = edge(Mc + Mb, RHOC if dens is None else dens); ct = c_top(Mc, r200, a0); c3 = np.minimum(3., ct); cm = np.sqrt(c3 * ct)
    out = dict(Mb=Mb, R=R, gN=gN, glaw=law(gN, a0), ct=ct, r200=r200 / KPC, Mc=Mc)
    for key, c in (("lo", c3), ("mid", cm), ("top", ct)):
        Min = cold_in(Mc, r200, c, R); gu = gN + G * Min * MSUN / (R * KPC) ** 2
        out["P_" + key] = np.log10(gu / out["glaw"]); out["X_" + key] = Min / Mb; out["V_" + key] = np.sqrt(gu * R * KPC) / 1e3
    return out

def word(Plo, Ptop, mid, lo, hi):
    a, b = min(Plo, Ptop), max(Plo, Ptop)
    if b < lo: return "TOO LIGHT"
    if a > hi: return "TOO HEAVY"
    return "THE UNLIT STATE CARRIES THEM" + (", HITS" if a <= mid <= b else "")

def rows(S, ft, **kw):
    """S: dict of samples; returns mean P for lo, mid, top over A + C, and for A, C alone, and the per-sample bodies"""
    B = {s: body(S[s], A0[ft], **kw) for s in "AC"}; cat = lambda key: np.concatenate([B[s][key] for s in "AC"])
    return B, {key: float(cat("P_" + key).mean()) for key in ("lo", "mid", "top")}, {key: float(np.median(cat("P_" + key))) for key in ("lo", "mid", "top")}, cat

def known(S):
    ok = True
    for ft in ("alt", "canonical"):
        for s in "AC":
            g = S[s]; b = body(g, A0[ft]); mine = np.sqrt(b["glaw"] * g["R"] * KPC) / 1e3; theirs = hbm4.vlaw(g, A0[ft])
            d = float(np.abs(mine / theirs - 1).max()); good = d < 1e-6 and float(np.abs(b["gN"] / g["gN"] - 1).max()) < 1e-9; ok &= good
            P("  K1 %-9s sample %s: the law's speed at R against HBM4's own, largest difference %.1e: %s" % (ft, s, d, "holds" if good else "DOES NOT HOLD"))
    Mc = np.array([8e9]); r = edge(Mc + 1.5e9, RHOC); c = 7.
    rr = np.geomspace(1e-5, 1., 200001) * r; rho = Mc * MSUN / (4 * np.pi * m(c) * (r / c) ** 3) / ((rr * c / r) * (1 + rr * c / r) ** 2)
    Mnum = np.concatenate([[0.], np.cumsum(0.5 * (rho[1:] * rr[1:] ** 2 + rho[:-1] * rr[:-1] ** 2) * np.diff(rr) * 4 * np.pi)]) + 2 * np.pi * rho[0] * rr[0] ** 3
    a = float(Mnum[-1] / (Mc[0] * MSUN)); i = 2000; b = float(G * Mnum[i] / rr[i] ** 2 / mid_pull(Mc, r, c)[0] if hasattr(mid_pull(Mc, r, c), "__len__") else G * Mnum[i] / rr[i] ** 2 / mid_pull(Mc, r, c))
    good = abs(a - 1) < 0.01 and abs(b - 1) < 0.01; ok &= good
    P("  K2 the form summed shell by shell: mass inside the edge over the charge %.4f, pull near the middle over the formula %.4f: %s" % (a, b, "holds" if good else "DOES NOT HOLD"))
    for ft in ("alt", "canonical"):
        b = body(S["A"], A0[ft]); r2 = b["r200"] * KPC; x = np.geomspace(1e-4, 1, 4000)
        top = np.array([(G * cold_in(b["Mc"][j], r2[j], b["ct"][j], x * b["r200"][j]) * MSUN / (x * r2[j]) ** 2).max() for j in range(0, len(r2), 9)]) / (D0 * A0[ft])
        good = float(np.abs(top - 1).max()) < 0.01; ok &= good
        P("  K3 %-9s at c_top the largest own pull over the threshold: %.4f to %.4f: %s" % (ft, top.min(), top.max(), "holds" if good else "DOES NOT HOLD"))
    B = {s: body(S[s], A0["alt"], amount=100.) for s in "AC"}; big = []
    for s in "AC":
        b = B[s]; Min = cold_in(b["Mc"], b["r200"] * KPC, 30., b["R"]); big.append(np.log10((b["gN"] + G * Min * MSUN / (b["R"] * KPC) ** 2) / b["glaw"]))
    v = float(np.concatenate(big).mean()); good = v > 0; ok &= good
    P("  K4 a hundred times the charge at c = 30: mean P %+.3f, above 0: %s" % (v, "holds" if good else "DOES NOT HOLD"))
    return ok

def main(amount=1.):
    S = hbm4.load(); n = {s: len(S[s]["Mb"]) for s in "AC"}
    P("UNL1: the unlit body, a sum at rest. %d galaxies (A %d, C %d). Charge %.2f times the ordinary mass kept%s." % (n["A"] + n["C"], n["A"], n["C"], RATIO * amount, "" if amount == 1 else "  SABOTAGE: ten times the charge"))
    P(); P("Known answers:"); ok = known(S)
    if not ok: P(); P("WORD: NOT EVALUABLE, a known answer does not hold"); return None
    out = {}; P()
    for ft in ("alt", "canonical"):
        mid, lo, hi = MEAS[ft]["AC"]; B, mean, med, cat = rows(S, ft, amount=amount); w = word(mean["lo"], mean["top"], mid, lo, hi); frag = []
        P("%s (a0 = %.4e)" % (ft, A0[ft]))
        P("  mean P over the 143: c = 3  %+.3f | the middle  %+.3f | c_top  %+.3f     measured %+.3f, range %+.3f to %+.3f" % (mean["lo"], mean["mid"], mean["top"], mid, lo, hi))
        P("  that is %.2f to %.2f of the law's pull; measured %.2f (%.2f to %.2f)" % (10 ** mean["lo"], 10 ** mean["top"], 10 ** mid, 10 ** lo, 10 ** hi))
        P("  WORD: %s" % w)
        def other(tag, ml, mt, a=mid, b=lo, c=hi):
            w2 = word(ml, mt, a, b, c); P("    %-44s %+.3f to %+.3f   %s" % (tag, ml, mt, w2))
            if w2.split(",")[0] != w.split(",")[0]: frag.append(tag)
        P("  rows for FRAGILE:")
        other("the median in place of the mean", med["lo"], med["top"])
        for tag, kw in (("k = 0.84", dict(k=0.84)), ("star masses halved", dict(star=0.5)), ("star masses doubled", dict(star=2.)), ("edge at 200 times the mean matter density", dict(dens=OM * RHOC))):
            _, mm, _, _ = rows(S, ft, amount=amount, **kw); other(tag, mm["lo"], mm["top"])
        for s in "AC":
            c0 = MEAS[ft][s]; other("sample %s alone, against its own %+.3f" % (s, c0), float(B[s]["P_lo"].mean()), float(B[s]["P_top"].mean()), c0, c0 - (mid - lo), c0 + (hi - mid))
        W50 = np.concatenate([S[s]["W50"] for s in "AC"]); fast = W50 / 2 > 1.15 * cat("V_top"); nf = int(fast.sum()); ct = cat("ct")
        if nf > len(fast) / 4: w += ", BUT NOT ALL OF THEM"
        if frag: w += ", FRAGILE (" + "; ".join(frag) + ")"
        P("  THE WORD IN FULL: %s" % w)
        P("  shown, no vote:")
        P("    1. half the line width above 1.15 times the unlit speed at R (c_top): %d of %d (a quarter is %d). Unlit speed at R: middle %.1f km/s (%.1f to %.1f); half width: middle %.1f (%.1f to %.1f); the law's speed: middle %.1f" % (nf, len(fast), len(fast) // 4, np.median(cat("V_top")), cat("V_top").min(), cat("V_top").max(), np.median(W50 / 2), (W50 / 2).min(), (W50 / 2).max(), np.median(np.sqrt(cat("glaw") * cat("R") * KPC) / 1e3)))
        q = lambda a: tuple(np.percentile(a, [50, 16, 84]))
        P("    2. cold mass inside R over ordinary mass: c = 3  %.2f (%.2f to %.2f) | c_top  %.2f (%.2f to %.2f); on record 2.1 (1.1 to 3.6)" % (q(cat("X_lo")) + q(cat("X_top"))))
        P("       c_top: middle %.1f (%.1f to %.1f), below 3 for %d galaxies; R over the edge: middle %.2f; ordinary mass: middle %.2e Msun; R: middle %.1f kpc" % (np.median(ct), ct.min(), ct.max(), int((ct < 3).sum()), np.median(cat("R") / cat("r200")), np.median(cat("Mb")), np.median(cat("R"))))
        P("    3. speed below which a newborn halo is unlit, D0 a0 m(4)/(80 H0): %.1f km/s" % (D0 * A0[ft] * m(4.) / (80 * H0) / 1e3))
        for nm, sig, rh, ms in (("Crater 2", 2.3, 1.054, 3.2e5), ("Antlia 2", 6.0, 2.379, 1.3e6)):
            r = 4 / 3. * rh; gc = 3 * (sig * 1e3) ** 2 / (r * KPC) - G * 0.5 * ms * MSUN / (r * KPC) ** 2
            P("    4. %s (FLS1's spread, radius, stars): cold pull at 4/3 of the half-light radius %.4f a0 = %.2f of the threshold" % (nm, gc / A0[ft], gc / (D0 * A0[ft])))
        P("    5. GWP1, 23 December, loss only where the push is on: 9 of 12 on the law at 1e9 Msun, the other three up to %s dex below; 1e10 and 1e11 hold (10 of 12 asked; its blind program counts 11 and 12 at the setting its table shows)" % ("-0.30" if ft == "alt" else "-0.24"))
        out[ft] = dict(word=w, mean=mean, median=med, measured=[mid, lo, hi], fast=nf, n=len(fast), fragile=frag); P()
    return out

if __name__ == "__main__":
    sab = len(sys.argv) > 1 and sys.argv[1] == "sab"; o = main(10. if sab else 1.)
    if sab:
        base = json.load(open(os.path.join(HERE, "unl1.json"))) if os.path.exists(os.path.join(HERE, "unl1.json")) else None
        if o and base:
            for ft in ("alt", "canonical"):
                d = o[ft]["mean"]["top"] - base[ft]["mean"]["top"]; turned = o[ft]["word"].split(",")[0] != base[ft]["word"].split(",")[0]
                P("sabotage, %s: the word %s; the mean at c_top moves by %+.3f: %s" % (ft, "turns to " + o[ft]["word"].split(",")[0] if turned else "stays", d, "BITES" if turned or d > 0.25 else "DOES NOT BITE"))
        else: P("sabotage: the main run's numbers are missing, run it first")
        f = "unl1_SAB_amount.out"
    else:
        f = "unl1.out"
        if o: json.dump(o, open(os.path.join(HERE, "unl1.json"), "w"), indent=1)
    open(os.path.join(HERE, f), "w").write("\n".join(L) + "\n")
