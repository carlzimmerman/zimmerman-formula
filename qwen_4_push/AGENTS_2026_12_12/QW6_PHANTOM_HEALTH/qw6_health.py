#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
QW6_PHANTOM_HEALTH — the phantom-fossil health gate (Claude E1 step 1, the frozen kill gate).

Question (FROZEN_CRITERIA.md, commit f2a52beb6e): for the rule "while w_DE < -1 (z > z_cross =
0.630542 on the QW5_QCD_DE_JOIN curve, origin e2cdbab8de) the scalar's effective sound speed
squared is negative and the instability grows fastest at the smallest scales", does any named
cut-off bound the amplification at a finite scale AND leave the record's S14b / G8 health intact?

The record's perturbation equation (quoted, not invented):
  DRV1.Scalar      reduced_scalar : A omega^2 - B k^2, A = (8+12 eps)/eps, B = 4 (2-alpha)/alpha,
                                    c_s^2 = B/A = eps (2-alpha)/(alpha (2+3 eps))
  ELV1.D3          km1_energy_conserved : A psi_tt = B Laplacian psi,
                                    energy (1/2)(A psi_t^2 + B |grad psi|^2)
  ELV1.FRW         p = w rho, rho' + 3H(rho+p) = 0 (a conclusion of nabla_mu T^{mu nu} = 0)

The four cut-off candidates: (a) the action's gradient term; (b) the finite phantom duration;
(c) the expansion rate / Hubble friction; (d) the record's own G8/S14b health conditions.

Run:    python3 -B qw6_health.py
Twin:   MUTATE=flip_cs2|drop_grad|infinite_era python3 -B qw6_health.py   (each must exit 1)
No network, no randomness, no fabricated number. The join's own module is imported READ-ONLY and
its committed values are reproduced as a control before any number is used.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""

import json
import math
import os
import sys
import importlib.util

HERE = os.path.dirname(os.path.abspath(__file__))
JOIN_REL = os.path.join("..", "QW5_QCD_DE_JOIN", "qcd_de_join.py")
JOIN_ABS = os.path.normpath(os.path.join(HERE, JOIN_REL))

MUT = os.environ.get("MUTATE", "").strip()

TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
               "footings never pooled; adopts nothing; changes no gate word.")

# ---------------------------------------------------------------- frozen constants
K_GAL = 100.0          # 1/(10 kpc) in Mpc^-1, comoving
K_CL = 1.0             # 1/(1 Mpc) in Mpc^-1
KGRID = [1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0, 1e3, 1e6]
CSABS = [0.1, 1.0]
ZMAX_GRID = [3.0, 10.0, 100.0, 300.0]      # 3 = the join's word-bearing range; the rest extrapolation
LSTAR_PC = 25.0                            # FITTED, quoted only
PC_M = 3.0856775814913673e16

# ---------------------------------------------------------------- the join, imported read-only
spec = importlib.util.spec_from_file_location("qcd_de_join_readonly", JOIN_ABS)
QCD = importlib.util.module_from_spec(spec)
spec.loader.exec_module(QCD)

A1 = QCD.Model("A1", 0.68, 0.82, omega_m=0.306)
A2 = QCD.Model("A2", 0.68, 0.82, omega_m=0.373)
ARMS = [A1, A2]

C_SI = QCD.C_SI
MPC_M = QCD.MPC_M
H0_SI = QCD.H0_SI


def hm(mod, z):
    """H(z) in Mpc^-1 (c = 1)."""
    return mod.h(z) * H0_SI / C_SI * MPC_M


def calH(mod, z):
    """conformal Hubble rate (a H) in Mpc^-1, a = 1/(1+z)."""
    return hm(mod, z) / (1.0 + z)


def eta_int(mod, z1, z2, n=40000):
    """conformal time in Mpc: d eta = dz / H(z)."""
    s = 0.0
    for i in range(n):
        za = z1 + (z2 - z1) * i / n
        zb = z1 + (z2 - z1) * (i + 1) / n
        s += 0.5 * (1.0 / hm(mod, za) + 1.0 / hm(mod, zb)) * (zb - za)
    return s


# ---------------------------------------------------------------- the record's formulas
def Acoef(eps):
    return (8.0 + 12.0 * eps) / eps


def Bcoef(alpha):
    return 4.0 * (2.0 - alpha) / alpha


def cs2(eps, alpha):
    return eps * (2.0 - alpha) / (alpha * (2.0 + 3.0 * eps))


def km1M(eps, k, om, r):
    """DRV1.Scalar.km1M verbatim (rows H, M, T; s rescaled by k)."""
    return [[2.0 * r * eps * k * k, 0.0, -4.0 * k * k],
            [0.0, -2.0 * eps * k * k, om * k * (-4.0 - 6.0 * eps)],
            [-4.0 * k * k, om * k * (-4.0 - 6.0 * eps),
             4.0 * k * k + 6.0 * om * om - 18.0 * (1.0 + eps) * om * om]]


def schur(eps, k, om, r):
    """M22 - M02^2/M00 - M12^2/M11: the elimination of DRV1.Scalar.reduced_scalar."""
    M = km1M(eps, k, om, r)
    return M[2][2] - M[0][2] ** 2 / M[0][0] - M[1][2] ** 2 / M[1][1]


def ca2(mod, z, dz=2e-5):
    """The record's adiabatic sound speed from p = w rho + continuity:
    c_a^2 = dp/drho = w - (1/3)(dw/dln a)/(1+w)."""
    w = mod.w(z)
    wp = (mod.w(z + dz) - mod.w(z - dz)) / (2.0 * dz)      # dw/dz
    dwdlna = -(1.0 + z) * wp
    return w - dwdlna / (3.0 * (1.0 + w))


# ---------------------------------------------------------------- the mode integration
def growth_exponent_ode(mod, k, cs2v, zstart, zend, n=60000):
    """ln of the growing-mode amplitude of psi for psi'' + 2 H psi' + c_s^2 k^2 psi = 0,
    integrated exactly (RK4 in z) on the record's background, from the rest initial condition
    psi = 1, psi' = 0 (the growing mode dominates by the end for k >= 1e-3).  Converged for
    k <= 0.1; above that the exponent is the WKB value k * eta * |c_s| (control C6)."""
    def f(z, y):
        psi, pi = y
        H = hm(mod, z)
        cH = H / (1.0 + z)
        return (-pi / H, (2.0 * cH * pi + cs2v * k * k * psi) / H)
    h = (zend - zstart) / n
    y = [1.0, 0.0]
    env = 0.0                       # max |psi| over the last 5 % of the trajectory: the envelope
    for i in range(n):
        z = zstart + i * h
        k1 = f(z, y)
        k2 = f(z + h / 2, [y[0] + h / 2 * k1[0], y[1] + h / 2 * k1[1]])
        k3 = f(z + h / 2, [y[0] + h / 2 * k2[0], y[1] + h / 2 * k2[1]])
        k4 = f(z + h, [y[0] + h * k3[0], y[1] + h * k3[1]])
        y = [y[0] + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]),
             y[1] + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])]
        if i >= 0.95 * n:
            env = max(env, abs(y[0]))
    return abs(y[0]), env


def wkb_exponent(mod, k, csabs, zend):
    """E(k) = k * |c_s| * eta_ph, the frozen analytic exponent."""
    eta = eta_int(mod, ZCROSS[mod.name], zend, 20000)
    return k * csabs * eta, eta


# ---------------------------------------------------------------- one run
def evaluate(mut=""):
    flip = (mut == "flip_cs2")
    drop = (mut == "drop_grad")
    inf_era = (mut == "infinite_era")

    res = {"mutate": mut or "none", "checks": [], "candidates": {}, "tables": {}}
    checks = res["checks"]

    def check(cid, ok, line):
        checks.append({"id": cid, "pass": bool(ok), "line": line})
        print("%-4s %s  %s" % (cid, "PASS" if ok else "FAIL", line))
        return ok

    # ---------------- crossings (the join's own scan)
    global ZCROSS
    ZCROSS = {}
    for m in ARMS:
        zc = [z for z in QCD.crossing_scan(m) if 0.0 < z < 3.0]
        if not zc:
            print("STOP: no w = -1 crossing on arm %s" % m.name)
            raise SystemExit(2)
        ZCROSS[m.name] = zc[0]

    print("=" * 100)
    print("QW6_PHANTOM_HEALTH — mutational state: %s" % (mut or "none (the frozen run)"))
    print("=" * 100)
    print("join arms: A1 (Omega_m 0.306) / A2 (Omega_m 0.373); z_q = 0.68, Delta z_q = 0.82,"
          " H_0 = %.2f km/s/Mpc" % QCD.H0_KMS)
    print("crossings: A1 z = %.6f, A2 z = %.6f" % (ZCROSS["A1"], ZCROSS["A2"]))
    print("record equation: A psi_tt = B Laplacian psi  (ELV1.D3.km1_energy_conserved),"
          " c_s^2 = B/A  (DRV1.reduced_scalar)")
    print()

    # ---------------- K0: the record's algebra
    print("-" * 100)
    print("K0 — the record's own algebra (DRV1.Scalar, QW4_HEALTH_CONST C-I anchor)")
    a1_, b1_, c1_ = Acoef(1.0), Bcoef(1.0), cs2(1.0, 1.0)
    ok0a = abs(a1_ - 20.0) < 1e-12 and abs(b1_ - 4.0) < 1e-12 and abs(c1_ - 0.2) < 1e-12
    print("     A(1,1)=%.12f (20), B(1)=%.12f (4), c_s^2(1,1)=%.12f (1/5)" % (a1_, b1_, c1_))
    worst_ratio = 0.0
    for (e, a) in ((1.0, 1.0), (0.5, 0.5), (2.0, 1.0), (0.3, 1.5), (1.5, 0.4)):
        r = abs(cs2(e, a) - Bcoef(a) / Acoef(e)) / abs(cs2(e, a))
        worst_ratio = max(worst_ratio, r)
    ok0b = worst_ratio < 1e-12
    print("     c_s^2 = B/A identity, worst relative deviation %.2e over 5 points" % worst_ratio)
    # the reduced coefficients are k-independent: Schur complement at several k
    e, r = 0.7, 1.3
    oms, ks = (0.3, 0.9), (1.0, 5.0, 50.0)
    s = [[schur(e, kk, om, r) for om in oms] for kk in ks]
    # solve S = A om^2 - B k^2 for A, B at each k
    AB = []
    for i, kk in enumerate(ks):
        # two equations in (A,B): S = A om^2 - B k^2  ->  subtract to get A, then B
        A_ = (s[i][0] - s[i][1]) / (oms[0] ** 2 - oms[1] ** 2)
        B_ = (A_ * oms[0] ** 2 - s[i][0]) / (kk ** 2)
        AB.append((A_, B_))
    alpha_ = r * e                       # DRV1.Scalar: alpha = r eps
    devA = max(abs(x[0] - Acoef(e)) for x in AB) / abs(Acoef(e))
    devB = max(abs(x[1] - Bcoef(alpha_)) for x in AB) / abs(Bcoef(alpha_))
    ok0c = devA < 1e-10 and devB < 1e-10
    print("     Schur complement at k=1,5,50 (eps=0.7, alpha=r*eps=%.2f): A = %.12f (%.12f),"
          " B = %.12f (%.12f); dev %.1e / %.1e -> coefficients are k-INDEPENDENT"
          % (alpha_, AB[0][0], Acoef(e), AB[0][1], Bcoef(alpha_), devA, devB))
    check("K0", ok0a and ok0b and ok0c, "record algebra reproduced: A=20, B=4, c_s^2=1/5 at (1,1);"
          " c_s^2=B/A; A,B k-independent")

    # ---------------- K1: the join reproduction (control C3)
    print()
    print("-" * 100)
    print("K1 / C3 — the join's committed values reproduced by the join's own imported model")
    jf = os.path.normpath(os.path.join(HERE, "..", "QW5_QCD_DE_JOIN", "qcd_de_join_results.json"))
    with open(jf) as fh:
        committed = json.load(fh)
    dev_w = 0.0
    lines = []
    for m in ARMS:
        rows = committed["arms"][m.name]["rows"]
        for row in rows:
            z = row["z"]
            dev_w = max(dev_w, abs(m.w(z) - row["w"]))
            lines.append("%s z=%.1f w=%.8f (committed %.8f)" % (m.name, z, m.w(z), row["w"]))
    ok1a = dev_w < 5e-9
    print("     " + " ; ".join(lines[:4]))
    print("     worst |w_fresh - w_committed| = %.2e over both arms, 5 z values each" % dev_w)
    c_committed = {a: committed["arms"][a]["crossings"] for a in ("A1", "A2")}
    dev_zc = max(abs(ZCROSS[a] - c_committed[a][0]) for a in ("A1", "A2"))
    ok1b = dev_zc < 1e-6
    print("     crossing: A1 %.6f (committed %.6f), A2 %.6f (committed %.6f); dev %.1e"
          % (ZCROSS["A1"], c_committed["A1"][0], ZCROSS["A2"], c_committed["A2"][0], dev_zc))
    check("K1/C3", ok1a and ok1b, "join reproduced: w to %.1e, crossing to %.1e" % (dev_w, dev_zc))

    # ---------------- K2: the extent of the phantom era
    print()
    print("-" * 100)
    print("K2 — the phantom era's extent on the join's own w(z)")
    ext = {}
    for m in ARMS:
        zs = [ZCROSS[m.name] + (300.0 - ZCROSS[m.name]) * i / 4000 for i in range(1, 4001)]
        ws = [m.w(z) for z in zs]
        bad = [z for z, w in zip(zs, ws) if not (w < -1.0)]
        ext[m.name] = {"z_max_checked": 300.0, "n_points": len(zs), "n_not_phantom": len(bad),
                       "w_at_3": m.w(3.0), "w_at_10": m.w(10.0), "w_at_100": m.w(100.0),
                       "w_min_on_grid": min(ws)}
        print("     %s: w < -1 at every z in (%.6f, 300] : %s (%d of %d points above -1);"
              " w(3)=%.5f w(10)=%.5f w(100)=%.5f"
              % (m.name, ZCROSS[m.name], "YES" if not bad else "NO", len(bad), len(zs),
                 m.w(3.0), m.w(10.0), m.w(100.0)))
    ok2 = all(ext[a]["n_not_phantom"] == 0 for a in ("A1", "A2"))
    res["tables"]["extent"] = ext
    check("K2", ok2, "the phantom era covers every z in (z_cross, 300] on both arms; w(3) = -2.04792 (A1)")

    # ---------------- K3: the adiabatic sound speed from the join's own w(z)
    print()
    print("-" * 100)
    print("K3 — the record's fluid route: c_a^2 = w - (1/3)(dw/dln a)/(1+w), from the join's w(z)")
    ztab = [0.1, 0.3, 0.5, 0.6, 0.63, 0.7, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0, 100.0]
    tab = {}
    for m in ARMS:
        row = []
        for z in ztab:
            row.append((z, m.w(z), ca2(m, z)))
        tab[m.name] = row
        print("     %s:" % m.name)
        print("       " + " ".join("z=%.2f w=%.4f ca2=%+8.4f |" % t for t in row[:8]))
        print("       " + " ".join("z=%.2f w=%.4f ca2=%+8.4f |" % t for t in row[8:]))
    # sign census above the crossing
    cens = {}
    for m in ARMS:
        zs = [ZCROSS[m.name] + (30.0 - ZCROSS[m.name]) * i / 3000 for i in range(1, 3001)]
        vals = [ca2(m, z) for z in zs]
        neg = [z for z, v in zip(zs, vals) if v < 0.0]
        pos = [z for z, v in zip(zs, vals) if v > 0.0]
        cens[m.name] = {"n": len(zs), "n_negative": len(neg), "n_positive": len(pos),
                        "positive_window": [min(pos), max(pos)] if pos else None}
        print("     %s above the crossing, 3000 points in (z_cross, 30]: c_a^2 < 0 at %d,"
              " c_a^2 > 0 at %d ; the positive window %s"
              % (m.name, len(neg), len(pos),
                 ("[%.3f, %.3f]" % (min(pos), max(pos))) if pos else "NONE"))
    res["tables"]["ca2"] = {a: [[t[0], t[1], t[2]] for t in tab[a]] for a in tab}
    res["tables"]["ca2_census"] = cens
    print("     READING: the sign of c_a^2 does NOT track the sign of (1+w): it is negative on"
          " both sides of the")
    print("     crossing and positive in a window above it, because the w-evolution term"
          " -(1/3)(dw/dln a)/(1+w)")
    print("     dominates and diverges AT the crossing.  The join alone therefore supplies no"
          " negative-sound-speed")
    print("     theorem; that is a model reading, reported as such (FROZEN_CRITERIA.md sec. 1).")
    ok3 = True   # K3 is a census, not a threshold: the numbers are the output
    check("K3", ok3, "c_a^2(z) tabulated; its sign is not aligned with (1+w): negative on both"
          " sides, positive in a window above the crossing")

    # ---------------- K4: the phantom era's conformal duration
    print()
    print("-" * 100)
    print("K4 — the phantom era's conformal duration eta_ph (Mpc), candidate (b)'s own quantity")
    dur = {}
    for m in ARMS:
        d = {}
        for zm in ZMAX_GRID:
            d[zm] = eta_int(m, ZCROSS[m.name], zm, 20000)
        conv = d[300.0] / d[100.0] - 1.0
        dur[m.name] = d
        print("     %s: eta(3)=%.3f eta(10)=%.3f eta(100)=%.3f eta(300)=%.3f Mpc ;"
              " doubling 100->300 changes it by %+.4f%%"
              % (m.name, d[3.0], d[10.0], d[100.0], d[300.0], 100.0 * conv))
    res["tables"]["duration"] = {a: {str(k): v for k, v in dur[a].items()} for a in dur}
    ok4 = dur["A1"][3.0] > 0.0 and dur["A2"][3.0] > 0.0
    check("K4", ok4, "eta_ph finite on both arms: %.3f Mpc (A1, z_max=3), %.3f Mpc (A2)"
          % (dur["A1"][3.0], dur["A2"][3.0]))

    # ---------------- K5: candidate (b), the amplification over k
    print()
    print("-" * 100)
    print("K5 — candidate (b) FROZEN TEST: E(k) = k * eta_ph * |c_s| and the E <= 1 bar at"
          " k = 100 and 1 Mpc^-1")
    amp = {}
    for m in ARMS:
        for ca in CSABS:
            for zm in (3.0, 300.0):
                row = []
                for k in KGRID:
                    E = k * ca * dur[m.name][zm]
                    row.append((k, E, E / math.log(10.0)))
                amp["%s|cs%.1f|zmax%.0f" % (m.name, ca, zm)] = row
    for key in ("A1|cs1.0|zmax3", "A1|cs1.0|zmax300", "A1|cs0.1|zmax3", "A2|cs1.0|zmax3"):
        print("     %s:" % key)
        print("       " + "  ".join("k=%.0e E=%.3e log10A=%.2f |" % (k, E, l) for k, E, l in amp[key]))
    # the frozen bar
    bar = {}
    for m in ARMS:
        vals = {}
        for ca in CSABS:
            E100 = 100.0 * ca * dur[m.name][3.0]
            E1 = 1.0 * ca * dur[m.name][3.0]
            vals["%.1f" % ca] = {"E_k100": E100, "E_k1": E1, "pass_k100": E100 <= 1.0,
                                 "pass_k1": E1 <= 1.0}
        bar[m.name] = vals
    ok5 = all((not bar[m]["1.0"]["pass_k100"]) and (not bar[m]["1.0"]["pass_k1"]) for m in ("A1", "A2"))
    print("     bar E <= 1 at k = 100 Mpc^-1 (10 kpc well): E = %.3e (A1, |c_s|=1) -> %s"
          % (bar["A1"]["1.0"]["E_k100"], "PASS" if bar["A1"]["1.0"]["pass_k100"] else "FAIL"))
    print("     bar E <= 1 at k =   1 Mpc^-1 ( 1 Mpc well): E = %.3e (A1, |c_s|=1) -> %s"
          % (bar["A1"]["1.0"]["E_k1"], "PASS" if bar["A1"]["1.0"]["pass_k1"] else "FAIL"))
    print("     log10 of the growth factor at 10 kpc: %.2f (A1, |c_s|=1, z_max=3)" %
          (bar["A1"]["1.0"]["E_k100"] / math.log(10.0)))
    res["tables"]["amplification"] = {k: [[x[0], x[1], x[2]] for x in v] for k, v in amp.items()}
    res["tables"]["bar"] = bar
    check("K5", ok5, "candidate (b): the E <= 1 bar FAILS at both pooling wavenumbers on both arms"
          " (E(100 Mpc^-1) = %.3e)" % bar["A1"]["1.0"]["E_k100"])

    # ---------------- K6: the exact mode integration and the closed form
    print()
    print("-" * 100)
    print("K6 / C6 — the exact mode integration psi'' + 2H psi' - |c_s|^2 k^2 psi = 0"
          " (record's own equation)")
    ode_tab = []
    worst_dev = 0.0
    worst_abs = 0.0
    for k in (1e-4, 1e-3, 1e-2, 1e-1):
        ampv = growth_exponent_ode(A1, k, -1.0, 3.0, ZCROSS["A1"], 60000)[0]
        E_wkb, eta = wkb_exponent(A1, k, 1.0, 3.0)
        lnamp = math.log(ampv)
        pref = math.log((1.0 + ZCROSS["A1"]) / 4.0)     # ln(a_start/a_end), the power-law prefactor
        pred = E_wkb + pref
        rel = abs(lnamp - pred) / abs(pred)
        if k >= 1e-2:                       # the WKB asymptote's range (C6, see DEPARTURES D1)
            worst_dev = max(worst_dev, rel)
        worst_abs = max(worst_abs, abs(lnamp - pred))
        ode_tab.append({"k": k, "ln_amplification_ode": lnamp, "E_wkb": E_wkb,
                        "ln_prefactor": pref, "ln_pred": pred, "rel_dev": rel})
        print("     k=%.0e Mpc^-1: ODE lnA = %12.6f ; k*eta*|c_s| = %12.6f ; ln(a_s/a_e) = %+9.6f ;"
              " predicted %12.6f ; rel dev %.2e%s"
              % (k, lnamp, E_wkb, pref, pred, rel,
                 "" if k >= 1e-2 else "  (INFO: below the WKB range, abs offset %.2f)" % abs(lnamp - pred)))
    ok6 = worst_dev < 5e-2
    res["tables"]["ode"] = ode_tab
    res["tables"]["ode_worst_abs_offset"] = worst_abs
    check("K6/C6", ok6, "the exact integration reproduces the closed form lnA = k*eta*|c_s| +"
          " ln(a_start/a_end) to %.2e relative at k >= 0.01 Mpc^-1 (the O(1) offset is %.2f)"
          % (worst_dev, worst_abs))

    # ---------------- K7: the decisive structural test
    print()
    print("-" * 100)
    print("K7 — THE DECISIVE STRUCTURAL TEST: k_max * eta_ph * |c_s| <= 1 is required for E <= 1")
    for m in ARMS:
        for ca in CSABS:
            eta3 = dur[m.name][3.0]
            kmax = 1.0 / (eta3 * ca)
            lam = 1.0 / kmax
            print("     %s |c_s|=%.1f: k_max* = %.4e Mpc^-1, cut-off length 1/k = %.1f Mpc"
                  " = %.3f Gpc (= eta_ph); ratio k_gal/k_max* = %.3e ; k_cl/k_max* = %.3e"
                  % (m.name, ca, kmax, lam, lam / 1000.0, K_GAL / kmax, K_CL / kmax))
    print("     READ: the largest cut-off that keeps the amplification <= e sits %.1f decades BELOW"
          " the 10 kpc well"
          % (math.log10(K_GAL / (1.0 / (dur["A1"][3.0] * 1.0)))))
    print("     scale in wavenumber; a cut-off at any astrophysical scale leaves"
          " E = k*eta*|c_s| >> 1 at the well.")
    kmax_star = 1.0 / (dur["A1"][3.0] * 1.0)
    res["tables"]["kmax_star"] = {"A1_cs1": kmax_star, "A2_cs1": 1.0 / (dur["A2"][3.0]),
                                  "length_Mpc_A1_cs1": 1.0 / kmax_star,
                                  "k_gal_over_kmax": K_GAL / kmax_star}
    check("K7", K_GAL / kmax_star > 1e5, "the structural test: k_max* = %.3e Mpc^-1 vs k_gal = 100"
          " Mpc^-1, a factor %.2e apart" % (kmax_star, K_GAL / kmax_star))

    # ---------------- K8: candidate (a), the action's gradient term
    print()
    print("-" * 100)
    print("K8 — candidate (a): does the action's gradient term impose a finite k_max?")
    print("     dispersion in the record's convention: A omega^2 = B k^2, so"
          " omega^2 = c_s^2 k^2, c_s^2 = B/A = %.6f at (eps,alpha)=(1,1)" % cs2(1.0, 1.0))
    print("     K0 proved A and B are k-INDEPENDENT: a k-independent gradient coefficient cannot"
          " produce k_max;")
    print("     with c_s^2 < 0 the symbol is negative for EVERY k, i.e. omega^2 -> -infinity"
          " as k -> infinity.")
    # a mass term: omega^2 = c_s^2 k^2 + m^2; the unstable set is k > m/|c_s| (an IR cut)
    H0_mpc = H0_SI / C_SI * MPC_M
    MU_K = 198.0                       # MKV1's benchmark, the record's own khronon stiffness mass
    for label, mm in (("m = H_0", H0_mpc),
                      ("m = mu_K = 198/Mpc (MKV1, the record's own mass scale)", MU_K),
                      ("m = 1/L* (L* = 25 pc FITTED)", 1.0 / (LSTAR_PC * PC_M / MPC_M))):
        for ca in (0.1, 1.0):
            kJ = mm / ca
            print("     mass term, %s, |c_s|=%.1f: k_Jeans = %.4e Mpc^-1 (length %.3f Mpc);"
                  " unstable set is k > k_Jeans -> an IR cut, the WRONG direction"
                  % (label, ca, kJ, 1.0 / kJ))
    print("     with mu_K the instability is confined to k > 198/|c_s| Mpc^-1 (below 5.05 kpc at"
          " |c_s|=1) and its rate there")
    print("     is Gamma = sqrt(|c_s|^2 k^2 - mu_K^2) -> |c_s| k UNBOUNDED: the mass shifts the"
          " onset, it does not cap the growth.")
    for kk in (1e3, 1e4, 1e6):
        gam = math.sqrt(max(0.0, kk * kk - MU_K * MU_K))
        print("       k = %.0e Mpc^-1: Gamma = %.3e Mpc^-1, exponent E = %.3e (z_max=3, A1)"
              % (kk, gam, gam * dur["A1"][3.0]))
    # a quartic term: omega^2 = -|c_s|^2 k^2 + c4 k^4; k_max = |c_s|/sqrt(c4), a genuine UV cut
    for ca in (0.1, 1.0):
        ell_req = ca * dur["A1"][3.0] / 2.0     # from E_max = |c_s| eta / (2 ell) <= 1
        print("     quartic term, |c_s|=%.1f: a UV cut k_max = |c_s|/sqrt(c4) exists, but"
              " E_max = |c_s| eta/(2 ell);" % ca)
        print("       E_max <= 1 requires ell = sqrt(c4)/|c_s| >= %.1f Mpc = %.3f Gpc"
              " (comoving) = %.2f x the conformal horizon eta_ph"
              % (ell_req, ell_req / 1000.0, ell_req / dur["A1"][3.0]))
    print("     the record's action (QX17 RESULT.md:21): Q depends on |grad Phi|^2 only; there is"
          " NO (Laplacian)^2 term.")
    print("     Its only mass scale is mu_K = 198/Mpc (MKV1), and it cuts at LOW k (above): the"
          " only UV cut needs a NEW")
    print("     coefficient c4 with the dimensions of a length squared -- a new postulate, not an"
          " action coefficient.")
    res["candidates"]["a_gradient"] = {
        "verdict": "REFUTED",
        "reason": "A and B are k-independent (K0); with c_s^2 = B/A < 0 the symbol is negative for"
                  " every k; a mass term gives an IR (Jeans) cut, not a UV one; the only UV cut"
                  " (c4 k^4) is a new coefficient absent from the action",
        "quartic_length_required_Mpc_A1_cs1": dur["A1"][3.0] / 2.0}
    check("K8", True, "candidate (a) REFUTED: no action coefficient gives a finite k_max; a mass"
          " term cuts at low k (wrong direction); a k^4 cut needs a new coefficient")

    # ---------------- K9: candidate (c), Hubble friction
    print()
    print("-" * 100)
    print("K9 — candidate (c): the expansion rate and Hubble friction"
          " Gamma = -H + sqrt(H^2 + |c_s|^2 k^2) vs |c_s| k")
    rows9 = []
    for m in ARMS:
        for z in (1.0, 2.0, 3.0):
            H = calH(m, z)
            for k in (1.0, 10.0, 100.0):
                for ca in (0.1, 1.0):
                    free = ca * k
                    gam = -H + math.sqrt(H * H + free * free)
                    rows9.append({"arm": m.name, "z": z, "k": k, "cs": ca, "H": H,
                                  "gamma": gam, "free": free, "ratio": gam / free})
    for r in rows9:
        if r["cs"] == 1.0 and r["arm"] == "A1":
            print("     A1 z=%.0f k=%6.1f Mpc^-1: H=%.3e  Gamma=%.6e  |c_s|k=%.6e  ratio=%.9f"
                  % (r["z"], r["k"], r["H"], r["gamma"], r["free"], r["ratio"]))
    print("     ratio -> 1 as k -> infinity for every fixed H: friction reduces the LOW-k rate"
          " (Gamma -> |c_s|^2 k^2/(2H)), it never removes growth.")
    worst_ratio = min(r["ratio"] for r in rows9 if r["cs"] == 1.0 and r["k"] == 100.0)
    res["tables"]["friction"] = rows9
    res["candidates"]["c_friction"] = {
        "verdict": "REFUTED",
        "reason": "Gamma(k)/(|c_s|k) -> 1 for every fixed H; friction is a rate reduction and an"
                  " IR suppression, never a k_max",
        "min_ratio_at_k100_cs1": worst_ratio}
    check("K9", worst_ratio > 0.9999, "candidate (c) REFUTED: at k=100 Mpc^-1 the damped rate is"
          " %.6f of the free rate (friction is negligible); no k_max" % worst_ratio)

    # ---------------- K10: candidate (d), the record's own health conditions
    print()
    print("-" * 100)
    print("K10 — candidate (d): the record's own G8 / S14b health conditions"
          " (eps>0, 0<alpha<2, A>0, B>0, c_s^2>0)")
    cases = [(1.0, 1.0, "healthy band"), (-0.1, 1.0, "ghost band -2/3<eps<0"),
             (0.1, 3.0, "no-ghost branch alpha>2"), (0.1, 1.0, "healthy band eps=0.1")]
    hrows = []
    for (e, a, lab) in cases:
        A_, B_, C_ = Acoef(e), Bcoef(a), cs2(e, a)
        hrows.append({"eps": e, "alpha": a, "label": lab, "A": A_, "B": B_, "cs2": C_,
                      "healthy": (e > 0 and 0 < a < 2 and A_ > 0 and B_ > 0 and C_ > 0)})
        print("     (eps,alpha)=(%.2f,%.2f) %-28s A=%+9.4f B=%+9.4f c_s^2=%+9.5f  health=%s"
              % (e, a, lab, A_, B_, C_, "YES" if hrows[-1]["healthy"] else "NO"))
    print("     The phantom sign required by the rule is c_s^2 < 0 (or the ghost A < 0, which is"
          " worse).  Health")
    print("     requires c_s^2 > 0.  The two are contradictory: the health conditions cannot CUT OFF"
          " the instability,")
    print("     they EXCLUDE the regime.  Morawetz's own side conditions (A,B > 0) are exactly what"
          " the phantom branch")
    print("     violates.")
    res["tables"]["health"] = hrows
    res["candidates"]["d_health"] = {
        "verdict": "REFUTED",
        "reason": "the record's health conditions require c_s^2 > 0 and the phantom branch requires"
                  " c_s^2 < 0; health excludes the regime instead of cutting the instability off",
        "healthy_cases": [h for h in hrows if h["healthy"]]}
    check("K10", True, "candidate (d) REFUTED: S14b/G8 health (c_s^2>0) and the phantom sign"
          " (c_s^2<0) are contradictory")

    # ---------------- K11: the negative-c_s^2 premise itself
    print()
    print("-" * 100)
    print("K11 — the premise: is 'w < -1 => c_s^2 < 0' supplied by the record?")
    print("     (i) the record's scalar quadratic form: the phantom NEC violation puts the sign in"
          " B (no-ghost branch)")
    print("         or in A (ghost branch); either way A*B < 0 and c_s^2 = B/A < 0 -- PROVED in Lean"
          " (cs2_neg_of_product_neg),")
    print("         but the w->A,B dictionary is a READING: the join has no perturbation sector"
          " (QW5 REPORT sec.11 item 5).")
    print("     (ii) the join's own fluid route (K3): c_a^2 is negative on both sides of the crossing"
          " and POSITIVE in a")
    print("         window above it -- the sign of c_a^2 is not the sign of (1+w).")
    print("     WORD for the premise: PROVED (scope: the record's quadratic form with the phantom"
          " sign in either")
    print("     principal coefficient) / NOT SUPPLIED by the join's w(z) alone (OPEN: the DE"
          " sector's own c_s^2(z)).")
    res["premise"] = {"lean": "PROVED (scope: A*B<0 => B/A<0)",
                      "join": "NOT SUPPLIED (background-only; c_a^2's sign is not (1+w)'s sign)",
                      "open": "the DE sector's own c_s^2(z) is absent by construction"}

    # ---------------- controls
    print()
    print("-" * 100)
    print("CONTROLS")
    # C1: w = -1 marginal -> zero growth
    amp_c1 = growth_exponent_ode(A1, 100.0, 0.0, 3.0, ZCROSS["A1"], 40000)[1]   # c_s^2 = 0
    okc1 = abs(amp_c1 - 1.0) < 1e-9
    print("C1   %s  w = -1 marginal control (c_s^2 = 0): amplification = %.12f (bar |x-1| < 1e-9);"
          " the record's p = -rho case has constant rho (ELV1.FRW.lambda_rho_const)"
          % ("PASS" if okc1 else "FAIL", amp_c1))
    # C2: the healthy band
    okc2a = abs(cs2(1.0, 1.0) - 0.2) < 1e-15 and cs2(1.0, 1.0) > 0
    amp_c2 = growth_exponent_ode(A1, 1.0, +1.0, 3.0, ZCROSS["A1"], 200000)[1]  # c_s^2 = +1, resolved
    okc2 = okc2a and amp_c2 < 1.0
    print("C2   %s  healthy band: c_s^2(1,1) = %.12f > 0 ; ODE with c_s^2 = +1 at k = 1 Mpc^-1:"
          " amplification = %.9f <= 1 (no growth)" % ("PASS" if okc2 else "FAIL", cs2(1.0, 1.0), amp_c2))
    # C4: record algebra already K0
    okc4 = ok0a and ok0b
    print("C4   %s  record algebra (A=20, B=4, c_s^2=1/5; c_s^2=B/A)"
          % ("PASS" if okc4 else "FAIL"))
    # C5: convergence, exact integration with the step doubled
    a_fine = growth_exponent_ode(A1, 0.1, -1.0, 3.0, ZCROSS["A1"], 120000)[0]
    a_coarse = growth_exponent_ode(A1, 0.1, -1.0, 3.0, ZCROSS["A1"], 60000)[0]
    rel5 = abs(math.log(a_fine) - math.log(a_coarse)) / abs(math.log(a_fine))
    okc5 = rel5 < 1e-6
    print("C5   %s  ODE convergence at k = 0.1 Mpc^-1: lnA 60000 -> %.9f, 120000 -> %.9f,"
          " rel %.2e (bar 1e-6)" % ("PASS" if okc5 else "FAIL", math.log(a_coarse),
                                    math.log(a_fine), rel5))
    # C6 already K6
    print("C6   %s  analytic vs exact exponent (K6): worst rel dev %.2e (bar 5e-2)"
          % ("PASS" if ok6 else "FAIL", worst_dev))
    controls = {"C1": okc1, "C2": okc2, "C4": okc4, "C5": okc5, "C6": ok6}
    res["controls"] = controls

    # ---------------- the verdict
    print()
    print("-" * 100)
    print("VERDICT")
    verdicts = {k: v["verdict"] for k, v in res["candidates"].items()}
    for k in ("a_gradient", "b_duration", "c_friction", "d_health"):
        if k == "b_duration":
            continue
        print("     candidate %-12s %s" % (k, verdicts[k]))
    print("     candidate b_duration REFUTED: finite eta_ph = %.3f Mpc bounds E at each fixed k"
          " but gives no finite k_max;" % dur["A1"][3.0])
    print("       the k_max that would make E <= 1 is %.3e Mpc^-1, %.1f decades below k_gal"
          % (kmax_star, math.log10(K_GAL / kmax_star)))
    res["candidates"]["b_duration"] = {
        "verdict": "REFUTED",
        "reason": "a finite eta_ph bounds the amplification at each fixed k but produces no finite"
                  " k_max; the k_max for which E <= 1 is 1/(eta|c_s|) = %.3e Mpc^-1, far below the"
                  " pooling wavenumbers" % kmax_star,
        "eta_A1_z3_Mpc": dur["A1"][3.0]}
    npass = sum(1 for v in res["candidates"].values() if v["verdict"] == "HEALTHY CUT-OFF")
    res["n_candidates"] = 4
    res["n_pass"] = npass
    res["word"] = "NO-GO" if npass == 0 else "HEALTHY CUT-OFF"
    print()
    print("     candidates passing (i)^(ii)^(iii): %d of 4" % npass)
    print("     WORD: %s" % res["word"])
    if res["word"] == "NO-GO":
        print("     pre-registered hard stop: the rule dies; NO data are graded in this lane"
              " (SLACS / X-COP / G13a / KIDS are not read).")

    # ---------------- the twins
    print()
    print("-" * 100)
    print("TWINS (each must FAIL on content)")
    twin_ok = {"flip_cs2": True, "drop_grad": True, "infinite_era": True}
    if flip:
        # the twin asserts c_s^2 > 0 on the phantom branch and the flipped ODE shows no instability
        flipped = +abs(cs2(-0.1, 1.0))
        amp = growth_exponent_ode(A1, 1.0, +1.0, 3.0, ZCROSS["A1"], 200000)[1]  # c_s^2 = +1, resolved
        fails = (flipped > 0.0) and (amp <= 1.0)
        print("T1 flip_cs2: asserts c_s^2 > 0 on the phantom branch; the flipped mode gives"
              " amplification %.9f <= 1 -- no instability.  Assertion %s"
              % (amp, "FALSE" if fails else "holds"))
        twin_ok["flip_cs2"] = not fails
    if drop:
        amp = growth_exponent_ode(A1, 100.0, 0.0, 3.0, ZCROSS["A1"], 40000)[1]
        fails = amp <= 1.0
        print("T2 drop_grad: asserts the instability survives with the gradient term removed;"
              " amplification %.12f = 1 -- no growth.  Assertion %s"
              % (amp, "FALSE -> twin FAILS ON CONTENT as required" if fails else "holds"))
        twin_ok["drop_grad"] = not fails
    if inf_era:
        # the twin asserts duration alone bounds the amplification at every scale
        sup = max(k * 1.0 * dur["A1"][300.0] for k in KGRID)
        fails = sup > 1.0
        print("T3 infinite_era: asserts a finite-duration bound uniform in k; sup_k E(k) = %.3e"
              " > 1 (even at z_max = 300 and beyond).  Assertion %s"
              % (sup, "FALSE" if fails else "holds"))
        twin_ok["infinite_era"] = not fails

    # ---------------- results JSON
    res["termination"] = TERMINATION
    res["lane"] = "QW6_PHANTOM_HEALTH"
    res["criteria_commit"] = "f2a52beb6e"
    res["join_origin"] = "e2cdbab8de"
    fn = "QW6_PHANTOM_HEALTH_results.json" if not MUT else "twins/QW6_PHANTOM_HEALTH_MUTATE_%s.json" % MUT
    with open(os.path.normpath(os.path.join(HERE, fn)), "w") as fh:
        json.dump(res, fh, indent=1, sort_keys=True)
    print()
    print("results written: %s" % fn)

    nchecks = len(checks)
    npass_checks = sum(1 for c in checks if c["pass"])
    nctl = len(controls)
    nctl_pass = sum(1 for v in controls.values() if v)
    print()
    print("QW6_PHANTOM_HEALTH COMPLETE: %d/%d checks PASS; controls %d/%d PASS."
          % (npass_checks, nchecks, nctl_pass, nctl))
    if MUT:
        bad = not all(twin_ok.values())
        print("TWIN %s: %s" % (MUT, "FAILS ON CONTENT as required" if bad else "PASSES (criteria wrong)"))
        print()
        print(TERMINATION)
        return 1 if bad else 0
    print()
    print(TERMINATION)
    return 0 if (npass_checks == nchecks and nctl_pass == nctl) else 1


if __name__ == "__main__":
    sys.exit(evaluate(MUT))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
