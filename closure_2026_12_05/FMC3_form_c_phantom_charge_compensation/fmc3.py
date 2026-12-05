#!/usr/bin/env python3
"""FMC3: where form C's law-clock compensates its phantom charge (wall W1). POST HOC, information only.

Usage:  python3 fmc3.py ka      -> fmc3_ka.out / fmc3_ka.json   (known answers KA1-KA5 need the main selection for KA5;
                                                                  KA5 runs in 'main')
        python3 fmc3.py main    -> fmc3.out / fmc3.json         (graded table, cells, twins, lensing, words)
Criteria FROZEN_CRITERIA.md (d89d483b76); departures D1, D2 (DEPARTURES.md).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json, math, sys, time
import numpy as np
from multiprocessing import Pool
import fmc3_lib as L

FOOT = ["canonical", "alt"]
MUS = [0.01, 0.1, 0.765, 1.00]
MASSES = [1e8, 1e9, 1e10, 1e11, 1e12]
KIDS = [10.111, 10.567, 10.771, 10.951]          # KRR1 krr1.out:3, median log M_b per bin
ESD_R = [500.0, 750.0, 1000.0, 1500.0, 2000.0, 3000.0]
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def fmt(x, f="%.3f"):
    return "-" if x is None else (f % x)


def rcell_of(M):
    n = L.gsmf_n_above(math.log10(M) - 0.5)           # per Mpc^3, h70 = 1
    return 0.5 * n ** (-1.0 / 3.0) * 1000.0, n       # kpc


def rbar_of(M):
    rho_b = L.omega_b() * 2.775e11                     # Msun / Mpc^3
    return (3 * M / (4 * math.pi * rho_b)) ** (1 / 3) * 1000.0


# ---------------------------------------------------------------- tasks (run in a pool of 2)
def task_isolated(args):
    M, foot, mu, sK = args
    t = time.time()
    c = L.Case(M, foot, mu, sK=sK)
    S = c.select_isolated()
    res = dict(M=M, footing=foot, muK=mu, sK=sK, sel={k: S[k] for k in ("cstar", "Estar", "interior", "band")})
    an = {}
    for tag, cc in (("cstar", S["cstar"]), ("band_lo", S["band"][0]), ("band_hi", S["band"][1])):
        sol = c.solve(cc)
        a, _ = L.analyse(c, sol)
        a["C_Phi_rM"] = float(sol.sol(math.log(c.rM))[0, 0])
        an[tag] = a
    res["an"] = an
    res["rM_kpc"] = c.rM; res["vL2"] = c.vL2
    res["sec"] = time.time() - t
    return res


def task_cell(args):
    M, foot, mu = args
    Rc, n = rcell_of(M)
    c = L.Case(M, foot, mu, Rcell=Rc)
    S = c.select_cell()
    res = dict(M=M, footing=foot, muK=mu, Rcell_kpc=Rc, n_Mpc3=n, Rbar_kpc=rbar_of(M), sel=S)
    if S["placed"]:
        sol = c.solve(S["cstar"], rend=Rc)
        a, pr = L.analyse(c, sol, rmax=Rc, gamma_check=False)
        res["an"] = a
        res["shares"] = L.cell_shares(c, pr)
        res["mean_density"] = L.cell_mean_density(c, sol)
        r1 = np.geomspace(c.r0, min(100.0, Rc), 4000)
        p1 = c.profile(sol, r1)
        res["ref_phantom_density_100k"] = float(p1["QP"][-1] / (4 / 3 * math.pi * r1[-1] ** 3))
        res["C_Phi_rM"] = float(sol.sol(math.log(c.rM))[0, 0])
    return res


def task_lens(args):
    lM, foot, mu = args
    M = 10 ** lM
    c = L.Case(M, foot, mu)
    S = c.select_isolated()
    sol = c.solve(S["cstar"])
    Rc, n = rcell_of(M)
    cc = L.Case(M, foot, mu, Rcell=Rc)
    Sc = cc.select_cell()
    law = L.Case(M, foot, 0.0)
    soll = law.solve(0.0, rend=1.0e6)
    def mk(case, s):
        Mf = lambda r: float(case.profile(s, np.array([r]))["Mtot"][0])
        dMf = lambda r: case.profile(s, r)["dM"]
        return Mf, dMf
    out = dict(lM=lM, footing=foot, muK=mu, r_step_kpc=100 * c.rM, Rcell_kpc=Rc, rows={})
    Ml, dMl = mk(law, soll)
    Mi, dMi = mk(c, sol)
    if Sc["placed"]:
        solc = cc.solve(Sc["cstar"], rend=Rc)
        Mc, dMc = mk(cc, solc)
    for R in ESD_R:
        el = L.esd(Ml, dMl, R, math.sqrt(1.0e6 ** 2 - R * R), n=400000)
        ei = L.esd(Mi, dMi, R, math.sqrt(c.rend ** 2 - R * R), n=400000)
        ei2 = L.esd(Mi, dMi, R, math.sqrt(c.rend ** 2 - R * R), n=800000)
        ec = (L.esd(Mc, dMc, R, math.sqrt(Rc ** 2 - R * R), n=400000) if (Sc["placed"] and R < Rc) else None)
        out["rows"][f"{R:g}"] = dict(law=el, iso=ei, iso_conv=abs(ei2 / ei - 1) if ei else None, cell=ec,
                                     iso_over_law=ei / el, cell_over_law=(ec / el if ec is not None else None))
    return out


# ---------------------------------------------------------------- known answers
def known_answers():
    KA = {}
    P("== Known answers (before any graded number) ==")
    # KA1
    ok1 = True; worst = 0.0; growth = []
    for foot in FOOT:
        for M in MASSES:
            c = L.Case(M, foot, 0.0)
            sol = c.solve(0.0, rend=3.0e4 * 1.0001)
            for R in L.RADII:
                p = c.profile(sol, np.array([R]))
                worst = max(worst, abs(p["g"][0] / L.g_law(R, M, c.a0) - 1))
            q3 = c.profile(sol, np.array([3000.0]))["Qclock"][0]; q30 = c.profile(sol, np.array([30000.0]))["Qclock"][0]
            growth.append(q30 / q3)
    ok1 = worst <= 1e-8 and min(growth) > 5
    P(f"KA1 mu_K = 0: max |g/g_law - 1| = {worst:.2e} (line 1e-8); Q_enc(30 Mpc)/Q_enc(3 Mpc) = {min(growth):.2f}-{max(growth):.2f} (> 5) -> {'PASS' if ok1 else 'FAIL'}")
    P("    meaning: at mu_K = 0 the enclosed charge grows as r without bound; no finite radius compensates it, and with I0 = 0")
    P("    the compensating charge would have to sit at infinity (a non-normalisable configuration).")
    KA["KA1"] = dict(worst=worst, growth=[min(growth), max(growth)], pass_=ok1)
    # KA2 (+ Yukawa)
    rows = []; ok2 = True
    for (mu, sK, scale) in [(0.1, 1, 1e-20), (1.0, 1, 1e-20), (0.1, -1, 1e-20), (0.1, 1, 1e-8)]:
        c = L.Case(1e10, "canonical", mu, sK=sK, a0_scale=scale)
        S = c.select_isolated(); k = c.mu; GM = L.G * c.M
        sol = c.solve(S["cstar"])
        if sK == 1:
            Cex = -GM * math.cos(k * c.rM) / c.rM
            ge = lambda r: GM * (np.cos(k * r) / r ** 2 + k * np.sin(k * r) / r)
        else:
            Cex = -GM * math.exp(-k * c.rM) / c.rM
            ge = lambda r: GM * np.exp(-k * r) * (1 / r ** 2 + k / r)
        C = sol.sol(math.log(c.rM))[0, 0]
        errs = []
        for R in L.RADII:
            p = c.profile(sol, np.array([R])); rr = np.geomspace(R / 3, R * 3, 400)
            errs.append(abs(p["g"][0] - ge(R)) / np.max(np.abs(ge(rr))))
        dC = abs(C - Cex) / (GM / c.rM)
        nz = len(sol.t_events[0])
        nz10 = sum(1 for u in sol.t_events[0] if math.exp(u) <= 10.0 / k)      # D3
        okr = dC <= 1e-4 and max(errs) <= 1e-4
        if scale == 1e-20:
            ok2 &= okr
        rows.append(dict(mu=mu, sK=sK, a0_scale=scale, dC=dC, maxerr=max(errs), nzeros=nz, nzeros10=nz10, pass_=okr))
        P(f"KA2 {'Helmholtz' if sK == 1 else 'Yukawa  '} mu_K {mu} a0 x {scale:g}: |dC| {dC:.1e}, max g err {max(errs):.1e}, zeros of g to 10/mu_K: {nz10}, to 60/mu_K: {nz}"
          + ("" if scale == 1e-20 else "  (information, D2)") + f" -> {'PASS' if okr else 'FAIL'}")
    KA["KA2"] = dict(rows=rows, pass_=ok2)
    # KA3
    ok3 = True; r3 = []
    for foot in FOOT:
        c = L.Case(1e8, foot, 0.1); S = c.select_isolated(); sol = c.solve(S["cstar"])
        R = 30 * c.rM; rr = np.array([R * 0.999, R, R * 1.001])
        g = c.profile(sol, rr)["g"]
        slope = (math.log(g[2]) - math.log(g[0])) / (math.log(rr[2]) - math.log(rr[0]))
        norm = g[1] * R / c.vL2
        ok = abs(slope + 1) <= 2e-2 and abs(norm - 1) <= 2e-2
        ok3 &= ok; r3.append(dict(footing=foot, slope=slope, norm=norm))
        P(f"KA3 {foot}: d ln g / d ln r at 30 r_M = {slope:.4f}, g r / v_L^2 = {norm:.4f} (lines 2e-2) -> {'PASS' if ok else 'FAIL'}")
    KA["KA3"] = dict(rows=r3, pass_=ok3)
    # KA4
    ok4 = True; r4 = []
    for foot in FOOT:
        res = {}
        for tag, kw in (("rtol9", dict(rtol=1e-9)), ("rtol11", dict(rtol=1e-11)), ("base", {}),
                        ("window2", dict(wfac=(60.0, 120.0)))):
            c = L.Case(1e10, foot, 0.1, **kw); S = c.select_isolated(); sol = c.solve(S["cstar"])
            res[tag] = np.array([c.profile(sol, np.array([R]))["g"][0] / L.g_law(R, 1e10, c.a0) for R in L.RADII])
        d_rtol = float(np.max(np.abs(res["rtol9"] - res["rtol11"])))
        d_win = float(np.max(np.abs(res["window2"][:4] - res["base"][:4])))
        ok = d_rtol <= 1e-5 and d_win <= 1e-3
        ok4 &= ok
        r4.append(dict(footing=foot, d_rtol=d_rtol, d_window=d_win, d_window_10_30=float(np.max(np.abs(res["window2"][4:] - res["base"][4:])))))
        P(f"KA4 {foot} 1e10 mu_K 0.1: rtol 1e-9 vs 1e-11 max d(g/g_law) {d_rtol:.1e} (1e-5); window/r_max doubled, r <= 3 Mpc {d_win:.1e} (1e-3); at 10-30 Mpc {r4[-1]['d_window_10_30']:.1e} (information) -> {'PASS' if ok else 'FAIL'}")
    KA["KA4"] = dict(rows=r4, pass_=ok4)
    # KA-L
    Mp = 1e10; v2 = 200.0 ** 2
    e1 = L.esd(lambda r: Mp, lambda r: 0 * r, 800.0, 1e6) / (Mp / (math.pi * 800.0 ** 2)) - 1
    e2 = L.esd(lambda r: v2 * r / L.G, lambda r: v2 / L.G + 0 * r, 800.0, 1e9, n=400000) / (v2 / (4 * L.G * 800.0)) - 1
    okL = abs(e1) <= 1e-3 and abs(e2) <= 1e-3
    P(f"KA-L projection: point mass {e1:.1e}, SIS {e2:.1e} (1e-3) -> {'PASS' if okL else 'FAIL'}")
    KA["KA-L"] = dict(point=e1, sis=e2, pass_=okL)
    return KA


# ---------------------------------------------------------------- KA5: fixed-step RK4 in SI, written apart
def rk4_si(M, foot, mu_Mpc, c_off, radii_kpc, nsteps_per_unit=200000):
    Gs = 6.6743e-11; Ms = 1.98892e30; kpc = 3.0856775814913673e19
    a0 = L.A0_SI[foot]; k = mu_Mpc / (1000 * kpc)
    GM = Gs * M * Ms
    rM = math.sqrt(GM / a0); vL2 = math.sqrt(GM * a0); r0 = 0.01 * rM
    # the law's potential at r0 relative to r_M (closed form, FMC1 D1)
    def Fcl(r):
        return -math.sqrt(GM + 4 * a0 * r * r) / r + 2 * math.sqrt(a0) * math.asinh(2 * math.sqrt(a0) * r / math.sqrt(GM))
    intg = (GM / 2) * (1 / r0 - 1 / rM) + (math.sqrt(GM) / 2) * (Fcl(rM) - Fcl(r0))
    phi = -intg + c_off * vL2
    F = GM * (1 + k * k * r0 * r0 / 2)
    def f(u, ph, FF):
        r = math.exp(u); y = FF / (r * r); ay = abs(y)
        g = math.copysign(0.5 * (ay + math.sqrt(ay * ay + 4 * a0 * ay)), y) if ay > 0 else 0.0
        return r * g, -k * k * r ** 3 * ph
    u = math.log(r0); targets = sorted(math.log(R * kpc) for R in radii_kpc)
    out = []; h0 = 1.0 / nsteps_per_unit
    for ut in targets:
        n = max(1, int(math.ceil((ut - u) / h0))); h = (ut - u) / n
        for _ in range(n):
            k1 = f(u, phi, F); k2 = f(u + h / 2, phi + h / 2 * k1[0], F + h / 2 * k1[1])
            k3 = f(u + h / 2, phi + h / 2 * k2[0], F + h / 2 * k2[1]); k4 = f(u + h, phi + h * k3[0], F + h * k3[1])
            phi += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); F += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            u += h
        r = math.exp(u); y = F / (r * r); ay = abs(y)
        out.append(math.copysign(0.5 * (ay + math.sqrt(ay * ay + 4 * a0 * ay)), y) * kpc / 1e6)   # (km/s)^2/kpc
    return out


def main():
    t0 = time.time()
    P("FMC3 main run. POST HOC, information only. Form C adopts nothing; no gate word of form B changes.")
    P("Criteria d89d483b76; departures D1, D2. Frozen word: NO VERDICT on every footing and mu_K (KA2 fails with the frozen")
    P("far-field measure, D1). Every word below is read under D1 / D2.")
    P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    KA = known_answers()
    with Pool(2) as pool:
        iso = pool.map(task_isolated, [(M, f, mu, 1) for f in FOOT for mu in MUS for M in MASSES], chunksize=1)
        P(f"[isolated done {time.time() - t0:.0f} s]")
        cells = pool.map(task_cell, [(M, f, mu) for f in FOOT for mu in MUS for M in MASSES], chunksize=1)
        P(f"[cells done {time.time() - t0:.0f} s]")
        lens = pool.map(task_lens, [(lM, f, mu) for f in FOOT for mu in MUS for lM in KIDS], chunksize=1)
        P(f"[lensing done {time.time() - t0:.0f} s]")
    key = lambda d: (d["footing"], d["muK"], d["M"])
    ISO = {key(d): d for d in iso}; CEL = {key(d): d for d in cells}
    # KA5
    P("== KA5 second route (fixed-step RK4 in SI, written apart) ==")
    ok5 = True; r5 = []
    for (M, f, mu) in [(1e9, "canonical", 0.1), (1e11, "alt", 1.00), (1e12, "canonical", 0.01)]:
        d = ISO[(f, mu, M)]; c = L.Case(M, f, mu); sol = c.solve(d["sel"]["cstar"])
        gr = rk4_si(M, f, mu, d["sel"]["cstar"], L.RADII)
        errs = []
        for R, g2 in zip(L.RADII, gr):
            rr = np.geomspace(R / 3, R * 3, 400); gm = c.profile(sol, rr)["g"]
            errs.append(abs(c.profile(sol, np.array([R]))["g"][0] - g2) / np.max(np.abs(gm)))
        ok = max(errs) <= 1e-4; ok5 &= ok; r5.append(dict(M=M, footing=f, muK=mu, maxerr=max(errs)))
        P(f"KA5 {M:.0e} {f} mu_K {mu}: max |g_RK4 - g| / decade max = {max(errs):.1e} (1e-4) -> {'PASS' if ok else 'FAIL'}")
    KA["KA5"] = dict(rows=r5, pass_=ok5)
    allka = all(v["pass_"] for v in KA.values())
    P(f"Known answers all pass: {allka}")
    # gamma_L check
    gmax = max(d["an"]["cstar"]["max_gammaL_Fprime"] for d in iso)
    P(f"Largest |gamma_L F'(Pi)| on every isolated grid: {gmax:.1e} (line 1e-6) -> {'OK' if gmax <= 1e-6 else 'DEPARTURE NEEDED'}")

    # ---------------- graded table
    P("")
    P("== Isolated solutions at C* (g / g_law at 0.1, 0.3, 1, 3, 10, 30 Mpc; first exit from [0.9, 1.1]; first zero of g;")
    P("   first Phi > 0 (rho_K < 0, Q < 1); first rho_Q < 0; R_comp) ==")
    for f in FOOT:
        for mu in MUS:
            tag = " (TK1 A5 ceiling, canonical)" if mu == 1.00 else (" (TK1 A5 ceiling, alt)" if mu == 0.765 else (" (form C)" if mu == 0.1 else ""))
            P(f"[{f} | mu_K {mu} per Mpc{tag}]")
            for M in MASSES:
                d = ISO[(f, mu, M)]; a = d["an"]["cstar"]
                ra = " ".join(fmt(a["ratio_at"][f"{R:g}"]) for R in L.RADII)
                P(f"  M_b {M:.0e}: {ra} | exit {fmt(a['first_exit_kpc'], '%.0f')} kpc | g=0 {fmt(a['first_g_zero_kpc'], '%.0f')} | Phi>0 {fmt(a['first_rhoK_neg_kpc'], '%.0f')} | rhoQ<0 {fmt(a['first_rhoQ_neg_kpc'], '%.0f')} | R_comp {fmt(a['R_comp_kpc'], '%.0f')} kpc | c* {d['sel']['cstar']:.3f} band {d['sel']['band']} interior {d['sel']['interior']}")
                ch = a["charge_at"]
                P("      Q_enc/M_b (phantom, K) at 0.1..30 Mpc: " + "; ".join(
                    f"{ch[k]['Qclock_Mb']:.2f} ({ch[k]['QP_Mb']:.2f}, {ch[k]['QK_Mb']:.2f})" for k in ch))
    P("")
    P("== Wigner-Seitz cells (zero flux at R_cell = n^(-1/3)/2, Driver+2022 GSMF n(M* >= M_b/sqrt(10)), h70 = 1) ==")
    for f in FOOT:
        for mu in MUS:
            P(f"[{f} | mu_K {mu}]")
            for M in MASSES:
                d = CEL[(f, mu, M)]
                if not d["sel"]["placed"]:
                    P(f"  M_b {M:.0e}: R_cell {d['Rcell_kpc']:.0f} kpc (n {d['n_Mpc3']:.2e}/Mpc^3): NOT PLACED"); continue
                a = d["an"]; s = d["shares"]
                ra = " ".join(fmt(a["ratio_at"][f"{R:g}"]) for R in L.RADII)
                P(f"  M_b {M:.0e}: R_cell {d['Rcell_kpc']:.0f} kpc (n {d['n_Mpc3']:.2e}; baryon cell {d['Rbar_kpc']:.0f}) roots {d['sel']['nroots']} | {ra} | exit {fmt(a['first_exit_kpc'], '%.0f')} | g=0 {fmt(a['first_g_zero_kpc'], '%.0f')} | Phi>0 {fmt(a['first_rhoK_neg_kpc'], '%.0f')} | R_comp {fmt(a['R_comp_kpc'], '%.0f')} | negative charge {s['neg_total_Mb']:.2f} M_b, beyond 0.8 R {fmt(s['share_beyond_0p8'])}, inside 0.5 R {fmt(s['share_inside_0p5'])}: {s['label']} | cell mean / phantom(<100 kpc) {d['mean_density'] / d['ref_phantom_density_100k']:.1e}")
    # ---------------- twins
    P("")
    P("== Twins ==")
    TW = {}
    zp = [r for r in KA["KA2"]["rows"] if r["a0_scale"] == 1e-20 and r["mu"] == 0.1]
    nz_h = [r["nzeros10"] for r in zp if r["sK"] == 1][0]; nz_y = [r["nzeros10"] for r in zp if r["sK"] == -1][0]
    tw = task_isolated((1e10, "canonical", 0.1, -1))
    d3_main = ISO[("canonical", 0.1, 1e10)]["an"]["cstar"]["ratio_at"]["3000"]
    d3_tw = tw["an"]["cstar"]["ratio_at"]["3000"]
    b1 = nz_y == 0 and nz_h >= 1 and abs(d3_tw - d3_main) > 0.05
    P(f"T1 sign flip: Newtonian zeros of g inside 10/mu_K (D3): Helmholtz {nz_h}, Yukawa {nz_y}; form C 1e10 canonical g/g_law at 3 Mpc main {d3_main:.3f} vs twin {d3_tw:.3f} -> {'BITES' if b1 else 'DOES NOT BITE'}")
    TW["T1"] = dict(nz_h=nz_h, nz_y=nz_y, main3=d3_main, twin3=d3_tw, twin_row=tw["an"]["cstar"], bites=b1)
    Rc, _ = rcell_of(1e10)
    cc = L.Case(1e10, "canonical", 0.1, Rcell=Rc); S = cc.select_cell(); sol = cc.solve(S["cstar"], rend=Rc)
    q0 = 1e-6
    m0 = L.cell_mean_density(cc, sol, 0.0); m1 = L.cell_mean_density(cc, sol, q0)
    target = cc.mu ** 2 * q0 / (4 * math.pi * L.G)
    b2 = abs(m1) >= 0.5 * target
    P(f"T2 planted I0 (q0 1e-6): cell mean {m1:.3e} vs mu_K^2 q0 / K = {target:.3e} (main {m0:.1e}) -> {'BITES' if b2 else 'DOES NOT BITE'}")
    TW["T2"] = dict(mean=m1, target=target, main=m0, bites=b2)
    c3 = L.Case(1e10, "canonical", 0.1, Rcell=Rc, bgsub=False); S3 = c3.select_cell()
    ref = CEL[("canonical", 0.1, 1e10)]["ref_phantom_density_100k"]
    if S3["placed"]:
        sol3 = c3.solve(S3["cstar"], rend=Rc); p3 = c3.profile(sol3, np.array([Rc]))
        m3 = float(p3["Qclock"][0] / (4 / 3 * math.pi * Rc ** 3))
        b3 = abs(m3 - m0) > 1e-3 * ref
        P(f"T3 background subtraction dropped: cell mean {m3:.3e} (main {m0:.1e}; line 1e-3 x {ref:.2e}) -> {'BITES' if b3 else 'DOES NOT BITE'}")
    else:
        m3 = None; b3 = True
        P("T3 background subtraction dropped: no cell root -> BITES")
    TW["T3"] = dict(mean=m3, bites=b3)

    # ---------------- lensing
    P("")
    P("== Lensing, 0.5-3 Mpc (information only; not a grade of G11a). ESD_C / ESD_law, single mass at KRR1's bin medians ==")
    for f in FOOT:
        for mu in MUS:
            P(f"[{f} | mu_K {mu}]  R (Mpc): " + " ".join(f"{R / 1000:g}" for R in ESD_R))
            for d in [x for x in lens if x["footing"] == f and x["muK"] == mu]:
                iso_r = " ".join(f"{d['rows'][f'{R:g}']['iso_over_law']:.3f}" for R in ESD_R)
                cel_r = " ".join(fmt(d['rows'][f'{R:g}']['cell_over_law']) for R in ESD_R)
                conv = max(d['rows'][f'{R:g}']['iso_conv'] for R in ESD_R)
                P(f"  log M_b {d['lM']}: isolated {iso_r} | cell (R_cell {d['Rcell_kpc']:.0f} kpc) {cel_r} | r_step {d['r_step_kpc']:.0f} kpc | proj. conv {conv:.1e}")

    # ---------------- words
    P("")
    P("== W1 words (isolated, five masses, at C* and both band ends; under D1 / D2) ==")
    WORDS = {}
    def word_of(rows):
        flags = dict(reversal=any(a["reversal_le3M"] for a in rows), rhoQneg=any(a["rhoQ_neg_le3M"] for a in rows),
                     rhoKneg=any(a["rhoK_neg_le3M"] for a in rows), exit1=any(a["exit_le1M"] for a in rows),
                     exit3=any(a["exit_le3M"] for a in rows))
        if (max(a["maxdev_reported_le3M"] for a in rows) <= 0.01 and not flags["reversal"] and not flags["rhoQneg"]):
            return "BYPASSED BY CONSTRUCTION", flags
        if not flags["exit3"] and not flags["reversal"] and not flags["rhoQneg"]:
            return "BYPASSED WITH A STATED COMPENSATION", flags
        return "NOT BYPASSED: THE COMPENSATION CUTS THE LAW INSIDE 3 Mpc", flags
    for f in FOOT:
        for mu in MUS:
            ds = [ISO[(f, mu, M)] for M in MASSES]
            ws = {}
            for tag in ("cstar", "band_lo", "band_hi"):
                ws[tag] = word_of([d["an"][tag] for d in ds])
            interior = all(d["sel"]["interior"] for d in ds)
            words = {ws[t][0] for t in ws}
            if not interior:
                W = "OPEN (selection NOT PLACED)"
            elif len(words) > 1:
                W = "OPEN (SELECTION: " + " / ".join(f"{t} {ws[t][0]}" for t in ws) + ")"
            else:
                W = ws["cstar"][0]
            fl = ws["cstar"][1]
            exits = ", ".join(f"{M:.0e}: {fmt(ISO[(f, mu, M)]['an']['cstar']['first_exit_kpc'], '%.0f')}" for M in MASSES)
            costs = max(ISO[(f, mu, M)]["an"]["cstar"]["maxdev_100k_3M"] for M in MASSES)
            P(f"W1 [{f}, mu_K {mu}]: {W}")
            P(f"    reported first: reversal <= 3 Mpc {fl['reversal']}; rho_Q < 0 <= 3 Mpc {fl['rhoQneg']}; rho_K < 0 (Q < 1) <= 3 Mpc {fl['rhoKneg']}; law leaves [0.9, 1.1] inside 1 Mpc {fl['exit1']}")
            P(f"    first exit (kpc) per mass: {exits}; largest |g/g_law - 1| over 0.1-3 Mpc {costs:.3f}")
            WORDS[f"{f}|{mu}"] = dict(word=W, flags=fl, exits=exits, cost=costs, words_band={t: ws[t][0] for t in ws})
    if not allka:
        P("A known answer failed: every word above is a would-be word; the lane reads NO VERDICT.")
    P(f"[total {time.time() - t0:.0f} s]")
    P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    json.dump(dict(KA=KA, isolated=iso, cells=cells, lensing=lens, twins=TW, words=WORDS, all_ka_pass=allka),
              open("fmc3.json", "w"), indent=1, default=float)
    open("fmc3.out", "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    if sys.argv[1:] == ["ka"]:
        KA = known_answers()
        json.dump(KA, open("fmc3_ka.json", "w"), indent=1, default=float)
        open("fmc3_ka.out", "w").write("\n".join(OUT) + "\n")
    else:
        main()
