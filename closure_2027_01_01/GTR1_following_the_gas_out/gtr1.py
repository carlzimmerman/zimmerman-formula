#!/usr/bin/env python3
"""GTR1 (FROZEN_CRITERIA.md, DEPARTURES.md): following the Milky Way's gas out, with the program in gtr1_core.py.
python3 -I -B gtr1.py            (about half an hour on six processes)
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math, os, sys, json, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import gtr1_core as core
from gtr1_core import Run, Cosmo, G, KMS, MP_G, KB, MU, GAM, KPC_CM, GYR_S

LOG, OK = [], []
def P(s=""): print(s, flush=True); LOG.append(s)
def check(s, good): OK.append(bool(good)); P("  %s  %s" % ("PASS" if good else "FAIL", s))

# ---- inputs and their sources (how each was read: RESULT.md) ----
MAH = {"Correa15": lambda z: (1 + z) ** 0.2501 * math.exp(-0.8147 * z),     # Correa et al. 2015 II, arXiv:1501.04382, p. 12 after eq. 30: alpha 0.2501, beta -0.8147 at 1e12 Msun
       "Wechsler02": lambda z: math.exp(-2 * 0.31 * z)}                     # Wechsler et al. 2002, arXiv:astro-ph/0108151, eq. 5 (S = 2), Fig. 9: a_c 0.31
SFH = {"MD14": lambda z: (1 + z) ** 2.7 / (1 + ((1 + z) / 2.9) ** 5.6),      # Madau & Dickinson 2014, arXiv:1403.0007, eq. 15 (shape only)
       "constant": lambda z: 1.0}
def lam_TN01(T):                                                             # Tozzi & Norman 2001, arXiv:astro-ph/0003289, eq. B4, Table 3 at 0.3 Zsun; valid kT > 0.03 keV
    kT = np.maximum(T, 0.03 / 8.617333e-8) * 8.617333e-8                    # below 0.03 keV the value at 0.03 keV is kept (departure 3)
    return (8.6e-3 * kT ** -1.7 + 5.8e-2 * kT ** 0.5 + 6.3e-2) * 1e-22
LAM0 = lambda T: np.zeros_like(T)
NAT, D = 5.41, 66e9
Mp_of = lambda X: (1 + NAT) * X * D / NAT
C_CENSUS = 119.3e9                                                           # SMZ1
EPS = [0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0]

def one(args):
    key, kw = args
    kw = dict(kw); X = kw.pop("X", 11.9); mah = MAH[kw.pop("mah", "Correa15")]; sfh = SFH[kw.pop("sfh", "MD14")]
    lam = LAM0 if kw.pop("nocool", False) else lam_TN01
    t0 = time.time(); r = Run(Mp_of(X), mah, sfh, lam, **kw); s = r.run(); s["secs"] = time.time() - t0
    s["zc_err"] = float(np.nanmedian(np.abs(np.array([r.c.z_of_t(t) for t in r.tcol[r.frozen]]) - r.zc_target[r.frozen])))
    return key, s

def word(res, tag):
    """res: eps -> summary. The least eps at most 0.3 passing; else at most 1.0"""
    ok = lambda s: s["b_in"] <= C_CENSUS and 33e9 <= s["galaxy"] <= 99e9
    passing = [e for e in EPS if ok(res[e])]
    lo = [e for e in passing if e <= 0.3]
    if lo: return "THE GAS GOES OUT AND STAYS OUT", lo[0]
    if passing: return "ONLY WITH STRONG WINDS", passing[0]
    return "IT DOES NOT GO OUT", None

def k1_tophat():
    """a lone shell in a matter-only universe, the core's kick-drift step and step rule; collapse time against the top hat's"""
    c = Cosmo(om=1.0, ol=0.0); zi = 60.0; ai = 1 / (1 + zi); di = 0.02
    M = 1e12; rho = c.rhoc * (1 + zi) ** 3; r = (3 * M / (4 * math.pi * rho * (1 + di))) ** (1 / 3)
    v = c.H0 * c.E(zi) * r * (1 - di / 3); t = c.t(zi); rta = 0.0
    while True:
        dt = min(0.01 * r / (abs(v) + 1e-9), 0.005)
        v += -0.5 * G * M / r ** 2 * dt; r += v * dt; v += -0.5 * G * M / r ** 2 * dt; t += dt     # the core's kick-drift-kick
        if v < 0 and rta == 0: rta = r
        if rta and r < 0.01 * rta: break
    ac = 1.686 * ai / di                                                   # the start is on the growing mode, so all of di grows
    tc = c.t(1 / ac - 1)
    return t, tc

def k2_balance():
    """an isothermal sphere in balance in a fixed flat pull of 200 km/s, walls in and out, no cooling, no winds, 5 Gyr"""
    vc = 200 * KMS; n = 120; r = np.geomspace(10.0, 200.0, n + 1)
    Mg = 1e10; rho0 = Mg / (4 * math.pi * (r[-1] - r[0]))                # rho = rho0 / r^2
    o = object.__new__(Run); o.fixed_vc = vc; o.wall_fixed = 10.0; o.dropout = False
    o.c = Cosmo(); o.rg = r.copy(); o.ug = np.zeros(n + 1); o.dm = 4 * math.pi * rho0 * np.diff(r)
    o.e = np.full(n, vc ** 2 / (2 * (GAM - 1))); o.P_out = (GAM - 1) * rho0 / r[-1] ** 2 * vc ** 2 / (2 * (GAM - 1))
    o.lam = LAM0; o.cool_boost = 1.0; o.rc = np.zeros(1); o.vc_ = np.zeros(1); o.frozen = np.ones(1, bool); o.rta = np.zeros(1)
    o.tcol = np.zeros(1); o.Mc_edge = np.zeros(1); o.seed_joined = True; o.seed_gas = 0.0; o.seed_cold = 0.0
    o.res = 0.0; o.stars = 0.0; o.formed = 0.0; o.R = 0.4; o.eta = 0.0; o.eps = 0.0; o.sfr_norm = 0.0; o.sfh = lambda z: 0.0
    o.absorbed = 0.0; o.m_w_total = 0.0; o.tlast_out = np.full(n, np.nan); o.t = 1.0; o.rgal_frac = 0.1
    o.Tmax = np.zeros(n)
    o.rvir = lambda: 0.0
    m0 = np.cumsum(o.dm); r0 = o.rg.copy()
    while o.t < 6.0: o.step(min(o.dt_max(), 6.0 - o.t))
    return float(np.max(np.abs(o.rg - r0) / r0))

if __name__ == "__main__":
    P("GTR1: following the Milky Way's gas out (alt, X = 11.9 unless said)")
    P("  patch: %.3fe12 Msun, of it ordinary matter %.1fe9; census to beat %.1fe9; galaxy window 33e9 to 99e9" % (Mp_of(11.9) / 1e12, Mp_of(11.9) / (1 + NAT) / 1e9, C_CENSUS / 1e9))
    P("\nchecks on the program")
    t, tc = k1_tophat(); check("K1: a lone shell collapses at %.4f Gyr, the top hat at %.4f (%.2f per cent)" % (t, tc, 100 * abs(t / tc - 1)), abs(t / tc - 1) < 0.02)
    d = k2_balance(); check("K2: a balanced isothermal sphere keeps its edges within %.2f per cent over 5 Gyr" % (100 * d), d < 0.02)

    jobs = []
    for pull in ("P1", "P2"):
        for e in EPS: jobs.append((("main", pull, e), dict(eps=e, pull=pull)))
        for row, kw in (("1 eta 0.3", dict(eta=0.3)), ("2 eta 3", dict(eta=3.0)), ("3 constant SFR", dict(sfh="constant")),
                        ("4 Wechsler 2002 history", dict(mah="Wechsler02")), ("5 twice the shells", dict(n=480)),
                        ("6 cooling twice as strong", dict(cool_boost=2.0)), ("7 r_gal 0.05 R_vir", dict(rgal_frac=0.05))):
            for e in EPS: jobs.append(((row, pull, e), dict(kw, eps=e, pull=pull)))
        jobs.append((("S2", pull, 3.0), dict(eps=3.0, pull=pull)))
        jobs.append((("K4", pull, 0.0), dict(eps=0.0, pull=pull, nocool=True)))
        for X in (16.0, 17.6, 23.2): jobs += [((("X %.1f" % X), pull, e), dict(eps=e, pull=pull, X=X)) for e in EPS]
    for e in EPS: jobs.append((("canonical X 16", "P2", e), dict(eps=e, pull="P2", foot="canonical", X=16.0)))
    with Pool(int(os.environ.get("GTR1_PROCS", "6"))) as pool:
        out = dict(pool.map(one, jobs, chunksize=1))
    json.dump({"|".join(map(str, k)): v for k, v in out.items()}, open(os.path.join(HERE, "gtr1_runs.json"), "w"), indent=0)

    massok = all(abs(s["mass_total"] - s["Mb0"]) < 1e-9 * s["Mb0"] * 1e3 for s in out.values())
    worst = max(abs(s["mass_total"] - s["Mb0"]) / s["Mb0"] for s in out.values())
    check("K3: ordinary matter conserved in every run (worst %.1e of the patch's)" % worst, worst < 1e-9)
    for pull in ("P1", "P2"):
        s = out[("K4", pull, 0.0)]; Tv = MU * MP_G * (G * s["Mvir_tot"] / s["Rvir"]) / (2 * KB) * (KPC_CM / GYR_S) ** 2
        check("K4 (%s): no winds, no cooling: hot gas inside at %.2e K, virial %.2e K (ratio %.2f)" % (pull, s["T_in_mw"], Tv, s["T_in_mw"] / Tv), 0.5 <= s["T_in_mw"] / Tv <= 2.0)
        s0 = out[("main", pull, 0.0)]; f0 = s0["b_in"] / s0["Mb0"]
        check("S1 (%s): eps = 0 keeps %.3f of the patch's ordinary matter inside (at least 0.9)" % (pull, f0), f0 >= 0.9)
        s3, s03 = out[("S2", pull, 3.0)], out[("main", pull, 0.3)]
        check("S2 (%s): eps = 3 puts %.1fe9 outside against %.1fe9 at eps = 0.3" % (pull, s3["gas_out"] / 1e9, s03["gas_out"] / 1e9), s3["gas_out"] > s03["gas_out"])

    fmt = lambda s: "inside %6.1fe9 (gas %5.1f, hot %5.1f, galaxy %5.1f: stars %5.1f, cold gas %5.1f)  outside %6.1fe9 at %5.0f kpc, %+5.0f km/s  R_vir %3.0f" % (
        s["b_in"] / 1e9, s["gas_in"] / 1e9, s["hot_in"] / 1e9, s["galaxy"] / 1e9, s["stars"] / 1e9, s["reservoir"] / 1e9, s["gas_out"] / 1e9, s["r_out"], s["u_out"], s["Rvir"])
    WORDS = {}
    for pull in ("P1", "P2"):
        P("\n=== pull %s (%s) ===" % (pull, "Newton, cold charge as mass" if pull == "P1" else "stronger of Newton and the law on the ordinary matter"))
        res = {e: out[("main", pull, e)] for e in EPS}
        for e in EPS: P("  eps %4.2f  %s" % (e, fmt(res[e])))
        W, ep = word(res, pull); WORDS[pull] = [W, ep, []]
        P("  WORD (%s): %s%s" % (pull, W, "" if ep is None else " at eps %.2f" % ep))
        if ep is not None:
            s = res[ep]; P("    gas outside today: %.1fe9 at %.0f kpc moving %+.0f km/s; of it %.1fe9 crossed R_vir outward, last at %.1f Gyr; hot gas inside %.1fe9 (MB15 43e9)"
                          % (s["gas_out"] / 1e9, s["r_out"], s["u_out"], s["out_crossed"] / 1e9, s["t_cross"], s["hot_in"] / 1e9))
        P("  rows that can add FRAGILE")
        for row in ("1 eta 0.3", "2 eta 3", "3 constant SFR", "4 Wechsler 2002 history", "5 twice the shells", "6 cooling twice as strong", "7 r_gal 0.05 R_vir"):
            rr = {e: out[(row, pull, e)] for e in EPS}; w, epr = word(rr, pull)
            P("    %-28s %s%s" % (row, w, "" if epr is None else " at eps %.2f" % epr))
            for e in EPS: P("        eps %4.2f  %s" % (e, fmt(rr[e])))
            if w != W: WORDS[pull][2].append(row)
        P("  shown: other X")
        for X in (16.0, 17.6, 23.2):
            rr = {e: out[("X %.1f" % X, pull, e)] for e in EPS}
            need = X * D / NAT; okx = [e for e in EPS if rr[e]["b_in"] <= C_CENSUS and 33e9 <= rr[e]["galaxy"] <= 99e9]
            P("    X %4.1f (patch's ordinary matter %.0fe9): eps that leave at most the census inside with a galaxy in the window: %s" % (X, need / 1e9, okx or "none"))
            for e in EPS: P("        eps %4.2f  %s" % (e, fmt(rr[e])))
    P("\n=== shown: canonical, X = 16, the law with canonical a0 ===")
    rr = {e: out[("canonical X 16", "P2", e)] for e in EPS}; w, epc = word(rr, "can")
    for e in EPS: P("  eps %4.2f  %s" % (e, fmt(rr[e])))
    P("  canonical: %s%s" % (w, "" if epc is None else " at eps %.2f" % epc))
    P("\n  accretion history matched: median |z_collapse - target| %.3f (main P1 eps 0)" % out[("main", "P1", 0.0)]["zc_err"])
    ok = all(OK)
    for pull in ("P1", "P2"):
        W, ep, fr = WORDS[pull]
        P("WORD %s: %s" % (pull, ((W + ("" if ep is None else " (eps %.2f)" % ep) + ((", FRAGILE (" + "; ".join(fr) + ")") if fr else "")) if ok else "NOT EVALUABLE")))
    P("checks: %d of %d pass" % (sum(OK), len(OK)))
    P("GTR1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    open(os.path.join(HERE, "gtr1.out"), "w").write("\n".join(LOG) + "\n")
