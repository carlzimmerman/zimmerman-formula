#!/usr/bin/env python3
"""MGMI1 stage 2: the mixed MG-MI family (Milgrom arXiv:2610.21699, AQUAL-like Eqs. 40-44) with
nu_G = nu^(1-eta), nu_k = nu(y(s))^eta. Criteria MGMI1_CRITERIA.md (65b4540d3e), committed alone first.
V3W/F2 lensing machinery and confront.py read-only. kappa = 1/2 FITTED; footings never pooled; adopts nothing.

Run from the repo root:
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/MGMI1_mixed_gravity_inertia/mgmi1.py stage2 [--mutate]
"""
import os, sys, io, json, math, contextlib, warnings
import numpy as np
from scipy import stats

warnings.filterwarnings("ignore", category=RuntimeWarning)
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
REB = os.path.join(REPO, "rebuild_2026_10_22")
FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
ETAS = np.round(np.arange(0.0, 1.0001, 0.01), 2)


# ------------------------------------------------------------------ the family
def nu(y):
    y = np.asarray(y, float)
    return 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(y, 1e-300))


def dlnnu(y):
    y = np.asarray(y, float)
    r = np.sqrt(0.25 + 1.0 / y)
    return -1.0 / (2.0 * y * nu(y) * r)


_LY = np.linspace(math.log(1e-14), math.log(1e14), 40001)


def yinv(s, eta):
    """inverse of s(y) = y nu(y)^(1-eta): interpolation in log space, then Newton polish."""
    s = np.asarray(s, float)
    ls_tab = _LY + (1 - eta) * np.log(nu(np.exp(_LY)))
    ls = np.log(np.maximum(s, 1e-300))
    ly = np.interp(ls, ls_tab, _LY)
    for _ in range(6):
        y = np.exp(ly)
        f = ly + (1 - eta) * np.log(nu(y)) - ls
        ly = ly - f / (1.0 + (1 - eta) * dlnnu(y))
    return np.exp(ly)


def nu_G(y, eta):
    return nu(y) ** (1.0 - eta)


def nu_k(s, eta, mutate=False):
    return nu(yinv(s, eta)) ** (eta / 2.0 if mutate else eta)


def mu_G(x, eta):
    x = np.asarray(x, float)
    return yinv(x, eta) / np.maximum(x, 1e-300)


# ------------------------------------------------------------------ output
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def stage2(mutate):
    tag = "_MUTATE" if mutate else ""
    RES = dict(lane="MGMI1", stage=2, criteria="65b4540d3e", mutate=mutate, etas=ETAS.tolist())
    P(f"MGMI1 stage 2{' -- MUTATE (M1 lensing sees nu; M2 nu_k = nu^(eta/2))' if mutate else ''}. "
      "kappa = 1/2 FITTED; footings never pooled; adopts nothing.")

    # ---------------- S0, S1, S2
    yg = np.logspace(-10, 10, 4001)
    s0_ok, s1_max = True, 0.0
    for eta in ETAS:
        s = yg * nu_G(yg, eta); a = yg * nu(yg)
        s0_ok &= bool(np.all(np.diff(s) > 0) and np.all(np.diff(a) > 0))
        r = nu_G(yg, eta) * nu_k(s, eta, mutate) / nu(yg)
        s1_max = max(s1_max, float(np.max(np.abs(r - 1))))
    s2_dev = 0.0
    for eta in ETAS:
        y1, y2 = 1e-8, 1e-8 * 1.001
        sl_g = (math.log(nu_G(y2, eta)) - math.log(nu_G(y1, eta))) / math.log(1.001)
        x1, x2 = y1 * nu(y1), y2 * nu(y2)
        mk = lambda y: (y * nu_G(y, eta)) / (y * nu(y))          # mu_k = s / x = nu^-eta
        sl_k = (math.log(mk(y2)) - math.log(mk(y1))) / (math.log(x2) - math.log(x1))
        s2_dev = max(s2_dev, abs(sl_g - (eta - 1) / 2), abs(sl_k - eta))
    w_s0 = "WELL-POSED" if s0_ok else "NOT WELL-POSED"
    w_s1 = "EXACT" if s1_max <= 1e-10 else "NOT EXACT"
    w_s2 = "MATCHES MILGROM" if s2_dev <= 1e-3 else "DOES NOT MATCH"
    P(f"\nS0 monotone s(y), a(y) on 1e-10..1e10, every eta: {w_s0}")
    P(f"S1 max |nu_G nu_k / nu - 1| over y and eta: {s1_max:.2e} (<= 1e-10) -> {w_s1}")
    P(f"S2 DML slopes (Milgrom Eqs. 29, 36) max deviation {s2_dev:.2e} (<= 1e-3) -> {w_s2}")
    RES.update(S0=w_s0, S1=dict(max=s1_max, word=w_s1), S2=dict(max=s2_dev, word=w_s2))
    kl0_nu = max(float(np.max(np.abs(nu_G(yg, 0.0) / nu(yg) - 1))), float(np.max(np.abs(nu_k(yg * nu(yg), 0.0) - 1))))
    kl2_nu = float(np.max(np.abs(nu_G(yg, 1.0) - 1)))
    P(f"KL0 nu_G(eta=0) = nu, nu_k = 1: max {kl0_nu:.1e}; KL2 nu_G(eta=1) = 1: max {kl2_nu:.1e} (<= 1e-12)")
    ok_ctrl = kl0_nu <= 1e-12 and kl2_nu <= 1e-12
    P(f"G5 (literal): M_lens/M_dyn = nu^-eta; at y = 0.1: nu {nu(0.1):.4f}, at y = 1: nu {nu(1.0):.4f}; "
      f"e.g. eta 0.05 -> {nu(0.1) ** -0.05:.4f} / {nu(1.0) ** -0.05:.4f}. FAILS literally for every eta > 0 (printed, not a window gate)")

    # ---------------- F2 machinery (read-only), as V3W W3
    F2SRC = os.path.join(REB, "F2_outer_lensing", "f2_outer_lensing.py")
    TF = open(F2SRC).read()
    s1 = TF[:TF.index("# ============================================================================ 2. K0")]
    s4 = TF[TF.index("# ============================================================================ 4. lens inventory"):
            TF.index("# ============================================================================ 5. Track A")]
    NF = {"__file__": F2SRC, "__name__": "f2_ro"}
    argv0 = sys.argv; sys.argv = [F2SRC]
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(s1 + "\n" + s4, F2SRC, "exec"), NF)
    sys.argv = argv0
    AQ, C = NF["AQ"], NF["C"]
    IDX_PRIM = NF["IDX_PRIM"]; data_native, stack_model, sel_of = NF["data_native"], NF["stack_model"], NF["sel_of"]
    H_NAT = 0.679
    CENTRAL0 = dict(h=H_NAT, dMs=0.0, dcold=0.0, fhot=0.5, ye="zero", pz=1.0)
    Rn, Yn, FN = data_native(H_NAT); Cn = C * FN * FN
    nu_law = AQ.nu_simple
    W3 = json.load(open(os.path.join(REB, "V3W_v3s_weak_spots", "w3_lensing.json")))

    def gls(y, m, Cm):
        Ci = np.linalg.inv(Cm)
        F = float(m @ Ci @ m); A = float(m @ Ci @ y) / F
        r = y - A * m; x2 = float(r @ Ci @ r); n = len(y)
        s = 1 / math.sqrt(F); sc = max(1.0, math.sqrt(x2 / (n - 1)))
        return dict(A=A, s_scaled=s * sc, chi2=x2, n=n)

    def model(foot, cfg, eta):
        AQ.nu_simple = (lambda y: nu_law(y)) if mutate else (lambda y, e=eta: nu_G(y, e))
        try:
            return stack_model(foot, Rn, cfg)
        finally:
            AQ.nu_simple = nu_law

    Rflat = np.asarray(Rn, float).ravel()
    sel_d2 = np.where((Rflat >= 0.05) & (Rflat <= 0.30))[0]

    # ---------------- KiDS RAR loader (confront.py's P2 loader) and KL1
    B = os.path.join(REPO, "real_research", "data", "lensing_rar", "brouwer2021_rar")
    PC_PER_M = 3.086e16; G_PC = 4.52e-30; CONV = 4 * G_PC * PC_PER_M
    d = np.genfromtxt(os.path.join(B, "Fig-4-5-C1_RAR-KiDS-isolated_Nobins.txt"), comments="#")
    gbar, gobs = d[:, 0], CONV * d[:, 1] / d[:, 4]
    n = len(gbar)
    dc = np.genfromtxt(os.path.join(B, "Fig-4-5-C1_RAR-KiDS-isolated_covmatrix.txt"), comments="#")
    CR = (dc[:, 4] / dc[:, 6]).reshape(n, n) * CONV * CONV
    rail = gbar >= 1e-13; full = gbar > 0

    def chi2(gp, mask):
        dv = (gobs - gp)[mask]
        return float(dv @ np.linalg.solve(CR[np.ix_(mask, mask)], dv))

    CF = os.path.join(REPO, "prep_2026", "mi_lensing_final", "confront.py")
    NC = {"__file__": CF, "__name__": "confront_ro"}
    with contextlib.redirect_stdout(io.StringIO()):
        try:
            exec(compile(open(CF).read(), CF, "exec"), NC)
        except SystemExit:
            pass
    kl1 = 0.0
    for a0c, tg, sol in ((NC["A0_CAN"], "CANONICAL", NC["sol_can"]), (NC["A0_ALT"], "ALT", NC["sol_alt"])):
        c1, c2, dchi, _ = NC["results"][(tg, "RAIL g_bar >= 1e-13")]
        m1 = chi2(NC["model_F1"](gbar, a0c), rail); m2 = chi2(NC["model_MI"](gbar, a0c, sol), rail)
        kl1 = max(kl1, abs(m1 / c1 - 1), abs(m2 / c2 - 1))
        P(f"KL1 [{tg}] confront.py rail chi2(F=1) {c1:.3f} / mine {m1:.3f}; chi2(MI) {c2:.3f} / mine {m2:.3f}; record Delta chi2 {dchi:+.1f}")
    P(f"KL1 max rel {kl1:.1e} (<= 1e-6) -> {'PASS' if kl1 <= 1e-6 else 'FAIL'}")
    ok_ctrl &= kl1 <= 1e-6

    # ---------------- per footing
    RES["footings"] = {}
    for foot, a0 in FOOT.items():
        P(f"\n=== {foot} (a0 {a0:.4e} m/s^2)")
        w3 = W3["D1"][foot]; d2 = W3["D2"][foot]["fit"]
        A_law_d2, s_law_d2 = d2["A"], W3["D2"][foot]["s_tot"]
        rows = []
        for eta in ETAS:
            # L1: D1 refit on the mixed model
            mL = model(foot, CENTRAL0, eta)
            s = sel_of(IDX_PRIM)
            pr = gls(Yn.ravel()[s], mL.ravel()[s], Cn[np.ix_(s, s)])
            sysA = {}
            for nm, cfg in (("Ms-", dict(CENTRAL0, dMs=-0.2)), ("Ms+", dict(CENTRAL0, dMs=0.2)),
                            ("c-", dict(CENTRAL0, dcold=-0.2)), ("c+", dict(CENTRAL0, dcold=0.2))):
                mm = model(foot, cfg, eta)
                sysA[nm] = gls(Yn.ravel()[s], mm.ravel()[s], Cn[np.ix_(s, s)])["A"]
            s_sys = math.sqrt((0.5 * (sysA["Ms+"] - sysA["Ms-"])) ** 2 + (0.5 * (sysA["c+"] - sysA["c-"])) ** 2)
            s_tot = math.sqrt(pr["s_scaled"] ** 2 + s_sys ** 2)
            L1 = abs(pr["A"] - 1) <= 2 * s_tot
            # L2 PROXY: ratio of mixed to law on the D1 stack at 0.05-0.30 Mpc
            mLaw = mL if eta == 0 else model(foot, CENTRAL0, 0.0)
            rr = gls(mL.ravel()[sel_d2], mLaw.ravel()[sel_d2], Cn[np.ix_(sel_d2, sel_d2)])["A"]
            A2, s2 = A_law_d2 / rr, s_law_d2 / rr
            # V3W's rule verbatim (w3_lensing.py lines 165-167): true A in [A, 1.1 A] (one-sided photo-z allowance)
            z2 = (A2 - 1) / s2 if A2 > 1 else (0.0 if 1.10 * A2 >= 1 else (A2 * 1.10 - 1) / s2)
            L2 = abs(z2) <= 2
            # L3: KiDS lensing RAR
            gl = (nu(gbar / a0) if mutate else nu_G(gbar / a0, eta)) * gbar
            c_rail, c_full = chi2(gl, rail), chi2(gl, full)
            c_prof = min(chi2(gl * 10 ** dd, rail) for dd in np.linspace(-0.3, 0.3, 601))
            rows.append(dict(eta=float(eta), A_D1=pr["A"], s_tot_D1=s_tot, s_sys=s_sys, L1=L1, r_D2=rr, A_D2=A2,
                             s_D2=s2, z_D2=z2, L2=L2, chi2_rail=c_rail, chi2_full=c_full, chi2_prof=c_prof))
        c0, cf0, cp0 = rows[0]["chi2_rail"], rows[0]["chi2_full"], rows[0]["chi2_prof"]
        for r in rows:
            r["dchi2_rail"] = r["chi2_rail"] - c0; r["dchi2_full"] = r["chi2_full"] - cf0; r["dchi2_prof"] = r["chi2_prof"] - cp0
            r["L3"] = r["dchi2_rail"] <= 4.0
        kl0 = abs(rows[0]["A_D1"] - w3["fits"]["primary"]["A"])
        P(f"KL0 eta = 0 D1 A {rows[0]['A_D1']:.6f} vs V3W {w3['fits']['primary']['A']:.6f}: |d| {kl0:.1e} (<= 1e-6) -> {'PASS' if kl0 <= 1e-6 else 'FAIL'}")
        okf = ok_ctrl and (kl0 <= 1e-6 or mutate)

        def emax(key):
            e = -1.0
            for r in rows:
                if not r[key]: break
                e = r["eta"]
            return e
        e1, e2, e3 = emax("L1"), emax("L2"), emax("L3")
        eall = -1.0
        for r in rows:
            if not (r["L1"] and r["L2"] and r["L3"]): break
            eall = r["eta"]
        P(" eta |  A_D1   s_tot  L1 | r_D2  A_D2  s_D2  z_D2  L2 | dchi2 rail  full   prof  L3")
        for r in rows:
            if r["eta"] in (0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.75, 1.0) or abs(r["eta"] - eall) < 1e-9 or abs(r["eta"] - eall - 0.01) < 1e-9:
                P(f" {r['eta']:.2f} | {r['A_D1']:.3f} {r['s_tot_D1']:.3f}  {'P' if r['L1'] else 'F'} | {r['r_D2']:.3f} {r['A_D2']:.3f} {r['s_D2']:.3f} {r['z_D2']:+.2f}  {'P' if r['L2'] else 'F'} |"
                  f" {r['dchi2_rail']:+9.2f} {r['dchi2_full']:+8.1f} {r['dchi2_prof']:+7.1f}  {'P' if r['L3'] else 'F'}")
        P(f"windows (largest contiguous eta from 0): L1 G11c D1 <= {e1:.2f}; L2 G11c D2 PROXY <= {e2:.2f}; L3 KiDS RAR <= {e3:.2f}")
        P(f"KL2 eta = 1 KiDS rail Delta chi2 {rows[-1]['dchi2_rail']:+.1f} (record's MI, old relation + stress dressing: +722 / +754; both >> 4: "
          f"{'PASS' if rows[-1]['dchi2_rail'] > 4 or mutate else 'FAIL'})")
        okf &= rows[-1]["dchi2_rail"] > 4 or mutate
        # Solar System
        gE = 5.93e-3; yE = gE / a0
        ss = []
        for eta in (0.0, 0.25, 0.5, 0.75, 1.0):
            an = (nu(yE) - 1) * gE; grav = (nu_G(yE, eta) - 1) * gE; inert = an - grav
            ss.append(dict(eta=eta, anomaly=an, gravity=grav, inertia=inert))
        anom_all = [(nu(yE) - 1) * gE]
        ss_word = "FAILS UNSCREENED (every eta)" if min(anom_all) > 3.66e-14 else "PASSES SOME"
        P(f"SS Earth g_N {gE:.2e}: a - g_N = {(nu(yE) - 1) * gE:.4e} m/s^2 for every eta (circular law exact) vs bound 3.66e-14 -> "
          f"ratio {(nu(yE) - 1) * gE / 3.66e-14:.0f}; split eta 0/0.5/1: gravity (light) {ss[0]['gravity']:.3e} / {ss[2]['gravity']:.3e} / {ss[4]['gravity']:.3e}, "
          f"inertia {ss[0]['inertia']:.3e} / {ss[2]['inertia']:.3e} / {ss[4]['inertia']:.3e} -> {ss_word}")
        if okf:
            P(f"WORDS [{foot}]: lensing window eta in [0, {eall:.2f}]" + (" (EMPTY beyond eta = 0)" if eall < 0.01 else "") +
              f"; G5 literal FAILS for eta > 0; Solar System {ss_word}; stage 3 {'TRIGGERED' if eall >= 0.01 else 'NOT TRIGGERED'}")
        else:
            P(f"WORDS [{foot}]: GRADER FAILED (a control failed)")
        RES["footings"][foot] = dict(rows=rows, eta_max=dict(L1=e1, L2=e2, L3=e3, all=eall), solar=ss, solar_word=ss_word,
                                     controls_ok=bool(okf), KL0=kl0)
    if mutate:
        base = json.load(open(os.path.join(HERE, "mgmi1.json")))
        b1 = all(RES["footings"][f]["eta_max"]["all"] != base["footings"][f]["eta_max"]["all"] for f in FOOT)
        b2 = RES["S1"]["word"] == "NOT EXACT"
        P(f"\nMUTATE: M1 window changes on both footings: {'BITES' if b1 else 'DOES NOT BITE'}; M2 S1 NOT EXACT: {'BITES' if b2 else 'DOES NOT BITE'}")
        RES["mutate_bites"] = bool(b1 and b2)
    P("kappa = 1/2 FITTED; not theory closed; adopts nothing.")
    json.dump(RES, open(os.path.join(HERE, f"mgmi1{tag}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"mgmi1{tag}.out"), "w").write("\n".join(OUT) + "\n")
    if mutate and not RES["mutate_bites"]:
        sys.exit(1)      # criteria: the twin exits 1 if it does not bite


if __name__ == "__main__":
    if sys.argv[1] == "stage2":
        stage2("--mutate" in sys.argv)
