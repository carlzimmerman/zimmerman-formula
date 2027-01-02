#!/usr/bin/env python3
"""GTR2 (FROZEN_CRITERIA.md, DEPARTURES.md): two channels, in and out, with gtr2_core.py over GTR1's core.
python3 -I -B gtr2.py
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math, os, sys, json, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
G1 = os.path.join(HERE, "..", "GTR1_following_the_gas_out"); sys.path.insert(0, G1)
import gtr1 as g1                                      # GTR1's inputs (history, cooling, star-formation shape) and its checks K1, K2
from gtr2_core import TwoRun
from gtr1_core import Run, G, MP_G, KB, MU, KPC_CM, GYR_S

LOG, OK = [], []
def P(s=""): print(s, flush=True); LOG.append(s)
def check(s, good): OK.append(bool(good)); P("  %s  %s" % ("PASS" if good else "FAIL", s))

# ---- the two channels' inputs (how each was read: RESULT.md) ----
def fs_correa18(M, z):
    """cold share of accretion onto halos, 1 - f_acc,hot: Correa et al. 2018, arXiv:1709.01938, sec. 4.2, eqs 12-15;
    eq. 15's bracket read as log10(M_1/2 / 1e12 Msun) (as printed it is negative at z = 0; this reading gives their sec. 4.1 numbers)"""
    zt = math.log10(1 + z)
    if z < 2: a = -1.86 * 10 ** (-1.26 * zt + 1.29 * zt ** 2); lb = -0.15 + 0.22 * z + 0.07 * z ** 2
    elif z < 4: a = -0.46 * 10 ** (0.81 * zt - 0.42 * zt ** 2); lb = -0.25 + 0.53 * z - 0.07 * z ** 2
    else: a = -1.07; lb = 0.72 + 0.01 * z
    Mh = 1e12 * 10 ** lb
    fhot = 1.0 / (1.0 + (max(M, 1.0) / Mh) ** a)
    return 1.0 - fhot
F_CONE = 1 - math.cos(math.radians(55.0))   # the Milky Way's nuclear bicone, half-angle ~55 deg: Bordoloi et al. 2017, arXiv:1612.01578, sec. 5 (0.426)
FS = {"main": fs_correa18, "half": lambda M, z: 0.5 * fs_correa18(M, z), "strong": lambda M, z: 1 - 0.5 * (1 - fs_correa18(M, z)), "none": None}
EPS = [0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0]
C_CENSUS = 119.3e9

def one(args):
    key, kw = args
    kw = dict(kw); X = kw.pop("X", 11.9); mah = g1.MAH[kw.pop("mah", "Correa15")]; sfh = g1.SFH[kw.pop("sfh", "MD14")]
    lam = g1.LAM0 if kw.pop("nocool", False) else g1.lam_TN01
    fs = FS[kw.pop("fs", "main")]; fc = kw.pop("f_cone", F_CONE)
    t0 = time.time()
    try:
        s = TwoRun(g1.Mp_of(X), mah, sfh, lam, f_cone=fc, fs_fn=fs, **kw).run()
    except Exception as ex:
        s = dict(finite=False, error=repr(ex))
    s["secs"] = time.time() - t0
    return key, s

def fourcheck(s):
    if not s.get("finite", False): return ["not finite"]
    miss = []
    if not s["b_in"] <= C_CENSUS: miss.append("more inside than seen (%.0fe9)" % (s["b_in"] / 1e9))
    if not s["hot_in"] >= 20e9: miss.append("corona %.1fe9 < 20e9" % (s["hot_in"] / 1e9))
    if not 40e9 <= s["stars"] <= 70e9: miss.append("stars %.1fe9 outside 40-70e9" % (s["stars"] / 1e9))
    if not s["reservoir"] <= 30e9: miss.append("cold gas %.1fe9 > 30e9" % (s["reservoir"] / 1e9))
    return miss

def word(res):
    passing = [e for e in EPS if not fourcheck(res[e])]
    lo = [e for e in passing if e <= 0.3]
    if lo: return "THE MILKY WAY COMES OUT, AND THE REST IS OUTSIDE", lo[0], None
    if passing: return "ONLY WITH STRONG WINDS", passing[0], None
    near = min(EPS, key=lambda e: len(fourcheck(res[e])))
    return "NOT THE MILKY WAY", None, (near, fourcheck(res[near]))

def fmt(s):
    if not s.get("finite", False): return "NOT FINITE " + s.get("error", "")
    return ("inside %6.1fe9 (hot %5.1f, %.1e K; stars %5.1f; cold gas %5.1f)  outside %6.1fe9 at %6.0f kpc %+5.0f km/s, crossed %5.1fe9  streamed %5.1fe9  R_vir %3.0f"
            % (s["b_in"] / 1e9, s["hot_in"] / 1e9, s["T_in_mw"], s["stars"] / 1e9, s["reservoir"] / 1e9, s["gas_out"] / 1e9, s["r_out"], s["u_out"], s["out_crossed"] / 1e9, s["streamed"] / 1e9, s["Rvir"]))

ROWS = [("1 f_cone halved", dict(f_cone=F_CONE / 2)), ("2 f_cone doubled", dict(f_cone=min(1.0, 2 * F_CONE))),
        ("3 streams halved", dict(fs="half")), ("4 streams stronger", dict(fs="strong")),
        ("5 eta 0.3", dict(eta=0.3)), ("6 eta 3", dict(eta=3.0)), ("7 Wechsler 2002 history", dict(mah="Wechsler02")),
        ("8 twice the shells", dict(n=480)), ("9 cooling twice as strong", dict(cool_boost=2.0))]

if __name__ == "__main__":
    P("GTR2: two channels, in and out (alt, X = 11.9 unless said)")
    P("  f_cone %.3f; cold streams from Correa et al. 2018; cold share at 1e12 Msun: z 0 %.2f, z 1 %.2f, z 2 %.2f, z 3 %.2f"
      % (F_CONE, fs_correa18(1e12, 0), fs_correa18(1e12, 1), fs_correa18(1e12, 2), fs_correa18(1e12, 3)))
    P("  the Milky Way as it is: inside at most 119.3e9; hot gas at least 20e9; stars 40e9 to 70e9; cold gas at most 30e9")
    P("\nchecks on the program")
    t, tc = g1.k1_tophat(); check("K1: a lone shell collapses at %.4f Gyr, the top hat at %.4f (%.2f per cent)" % (t, tc, 100 * abs(t / tc - 1)), abs(t / tc - 1) < 0.02)
    d = g1.k2_balance(); check("K2: a balanced isothermal sphere keeps its edges within %.2f per cent over 5 Gyr" % (100 * d), d < 0.02)
    jobs = [(("K5", "P1", 0.1), dict(eps=0.1, pull="P1", f_cone=1.0, fs="none"))]
    for pull in ("P1", "P2"):
        for e in EPS: jobs.append((("main", pull, e), dict(eps=e, pull=pull)))
        for row, kw in ROWS:
            for e in EPS: jobs.append(((row, pull, e), dict(kw, eps=e, pull=pull)))
        for e in EPS: jobs.append((("one channel", pull, e), dict(eps=e, pull=pull, f_cone=1.0, fs="none")))
        jobs.append((("K4", pull, 0.0), dict(eps=0.0, pull=pull, nocool=True)))
        for X in (16.0, 17.6, 23.2): jobs += [((("X %.1f" % X), pull, e), dict(eps=e, pull=pull, X=X)) for e in EPS]
    for e in EPS: jobs.append((("canonical X 16", "P2", e), dict(eps=e, pull="P2", foot="canonical", X=16.0)))
    with Pool(int(os.environ.get("GTR2_PROCS", "6"))) as pool:
        out = dict(pool.map(one, jobs, chunksize=1))
    json.dump({"|".join(map(str, k)): v for k, v in out.items()}, open(os.path.join(HERE, "gtr2_runs.json"), "w"), indent=0)

    fin = [s for s in out.values() if s.get("finite", False)]
    worst = max(abs(s["mass_total"] - s["Mb0"]) / s["Mb0"] for s in fin)
    check("K3: ordinary matter conserved in every finite run, both columns (worst %.1e)" % worst, worst < 1e-9)
    for pull in ("P1", "P2"):
        s = out[("K4", pull, 0.0)]
        Tv = MU * MP_G * (G * s["Mvir_tot"] / s["Rvir"]) / (2 * KB) * (KPC_CM / GYR_S) ** 2 if s.get("finite") else float("nan")
        check("K4 (%s): no winds, no cooling: hot gas inside at %.2e K, virial %.2e K (ratio %.2f)" % (pull, s.get("T_in_mw", float("nan")), Tv, s.get("T_in_mw", 0) / Tv), s.get("finite") and 0.5 <= s["T_in_mw"] / Tv <= 2.0)
    g1k5 = g1.one((("x", "P1", 0.1), dict(eps=0.1, pull="P1")))[1]
    s5 = out[("K5", "P1", 0.1)]
    check("K5: one channel, no streams, gives back GTR1's core: galaxy %.6e against %.6e" % (s5["galaxy"], g1k5["galaxy"]), abs(s5["galaxy"] / g1k5["galaxy"] - 1) < 1e-6)
    for pull in ("P1", "P2"):
        s0 = out[("main", pull, 0.0)]
        check("S1 (%s): eps = 0 does not give the Milky Way (%s)" % (pull, "; ".join(fourcheck(s0)) or "it does"), bool(fourcheck(s0)))
    nonfin = [k for k, s in out.items() if not s.get("finite", False)]
    P("  S2: runs not finite, each counted as failing all four: %d%s" % (len(nonfin), (" (" + ", ".join("|".join(map(str, k)) for k in nonfin[:12]) + ")") if nonfin else ""))

    WORDS = {}
    for pull in ("P1", "P2"):
        P("\n=== pull %s (%s) ===" % (pull, "Newton, cold charge as mass" if pull == "P1" else "the law on the ordinary matter inside R_vir"))
        res = {e: out[("main", pull, e)] for e in EPS}
        for e in EPS: P("  eps %4.2f  %s   %s" % (e, fmt(res[e]), "; ".join(fourcheck(res[e])) or "ALL FOUR"))
        W, ep, near = word(res); WORDS[pull] = [W, ep, []]
        P("  WORD (%s): %s%s" % (pull, W, (" at eps %.2f" % ep) if ep is not None else (" (nearest: eps %.2f, misses %s)" % (near[0], "; ".join(near[1])))))
        if ep is not None:
            s = res[ep]; P("    outside today %.1fe9 at %.0f kpc, %+.0f km/s (out = positive); %.1fe9 of it crossed R_vir outward, last at %.1f Gyr on average; hot gas inside %.1fe9 against MB15's 43e9; streamed %.1fe9"
                          % (s["gas_out"] / 1e9, s["r_out"], s["u_out"], s["out_crossed"] / 1e9, s["t_cross"], s["hot_in"] / 1e9, s["streamed"] / 1e9))
        P("  rows that can add FRAGILE")
        for row, _ in ROWS:
            rr = {e: out[(row, pull, e)] for e in EPS}; w, epr, nr = word(rr)
            P("    %-26s %s%s" % (row, w, (" at eps %.2f" % epr) if epr is not None else (" (nearest eps %.2f: %s)" % (nr[0], "; ".join(nr[1])))))
            for e in EPS: P("        eps %4.2f  %s   %s" % (e, fmt(rr[e]), "; ".join(fourcheck(rr[e])) or "ALL FOUR"))
            if w != W: WORDS[pull][2].append(row)
        P("  shown: GTR1's one channel (f_cone 1, no streams)")
        rr = {e: out[("one channel", pull, e)] for e in EPS}; w, epr, nr = word(rr); P("    %s" % w)
        for e in EPS: P("        eps %4.2f  %s   %s" % (e, fmt(rr[e]), "; ".join(fourcheck(rr[e])) or "ALL FOUR"))
        P("  shown: other X (the same four, the census unchanged)")
        for X in (16.0, 17.6, 23.2):
            rr = {e: out[("X %.1f" % X, pull, e)] for e in EPS}; w, epr, nr = word(rr); P("    X %4.1f: %s%s" % (X, w, (" at eps %.2f" % epr) if epr is not None else ""))
            for e in EPS: P("        eps %4.2f  %s   %s" % (e, fmt(rr[e]), "; ".join(fourcheck(rr[e])) or "ALL FOUR"))
    P("\n=== shown: canonical, X = 16, the law with canonical a0 ===")
    rr = {e: out[("canonical X 16", "P2", e)] for e in EPS}; w, epc, nr = word(rr)
    for e in EPS: P("  eps %4.2f  %s   %s" % (e, fmt(rr[e]), "; ".join(fourcheck(rr[e])) or "ALL FOUR"))
    P("  canonical: %s%s" % (w, (" at eps %.2f" % epc) if epc is not None else ""))
    ok = all(OK)
    for pull in ("P1", "P2"):
        W, ep, fr = WORDS[pull]
        P("WORD %s: %s" % (pull, (W + ("" if ep is None else " (eps %.2f)" % ep) + ((", FRAGILE (" + "; ".join(fr) + ")") if fr else "")) if ok else "NOT EVALUABLE"))
    P("checks: %d of %d pass" % (sum(OK), len(OK)))
    P("GTR2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    open(os.path.join(HERE, "gtr2.out"), "w").write("\n".join(LOG) + "\n")
