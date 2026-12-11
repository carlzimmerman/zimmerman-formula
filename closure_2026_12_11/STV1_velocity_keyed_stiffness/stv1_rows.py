#!/usr/bin/env python3
"""STV1 row grader: the velocity-keyed stiffness mu_eff = mu0 S(Delta), one row at a time, both footings.

Criteria FROZEN_CRITERIA.md (commit e09eac0d2b, committed alone before this script). Carl's decision (2026-12-11).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.
mu_K/H = 1.72 is not used. Usage: python3 stv1_rows.py [--mutate]   (MUTATE: S = 1, key off; separate outputs)
"""
import json
import math
import sys

import numpy as np
import sympy as sp

MUTATE = "--mutate" in sys.argv
TAG = "_MUTATE" if MUTATE else ""
HERE = __file__.rsplit('/', 1)[0] if '/' in __file__ else '.'

G = 6.67430e-11
C = 299792458.0
MSUN = 1.98847e30
MPC = 3.0856775814913673e22
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}

# record bounds per footing (per Mpc), section 3 of the criteria
B = {
    "canonical": dict(forest=17.02, z3400=198.25, sparc=7.08, kids=1.00, grp=(0.912, 1.514), solar=6.22e3, mars=1.417e5,
                      kids_uncapped=0.3149, kids_aest=0.063),
    "alt": dict(forest=17.02, z3400=198.24, sparc=5.62, kids=0.765, grp=(0.759, 1.380), solar=6.22e3, mars=1.417e5,
                kids_uncapped=0.3149, kids_aest=0.063),
}
FOREST_BESIDE = (30.0, 100.0)  # FRS1 k* matter level, flux level


def Delta(v_kms):
    b = v_kms * 1e3 / C
    return 1.0 / math.sqrt(1.0 - b * b) - 1.0


def vc(Mb, a0):
    return (G * a0 * Mb * MSUN) ** 0.25 / 1e3


def S(D, p, Ds):
    if MUTATE:
        return 1.0
    return 1.0 / (1.0 + (D / Ds) ** p)


def spans(reading, a0, b):
    """Rows: (name, kind, (vmin, vmax) km/s, bound(s)). kind: 'stiff' (>= lo), 'soft' (<= hi), 'band' (lo, hi)."""
    v9, v11 = vc(1e9, a0), vc(1e11, a0)
    v10h, v12h = vc(1e10, a0), vc(1e12, a0)
    rows = []
    if reading == "H":
        rows = [("R1 forest", "stiff", (20, 80), b["forest"]),
                ("R0 z3400", "stiff", (0, 0), b["z3400"]),
                ("R2 SPARC", "soft", (v9, v11), b["sparc"]),
                ("R3 KiDS hosts (G11a line)", "soft", (0, 0), b["kids"]),
                ("R4 groups", "band", (0, 0), b["grp"]),
                ("R6 Solar System", "soft", (0, 48), b["solar"]),
                ("R6 Mars", "soft", (0, 48), b["mars"])]
    elif reading == "K":
        s = math.sqrt(1.5)
        rows = [("R1 forest", "stiff", (20, 80), b["forest"]),
                ("R0 z3400", "stiff", (0, 0), b["z3400"]),
                ("R2 SPARC", "soft", (v9, v11), b["sparc"]),
                ("R3 KiDS hosts (G11a line)", "soft", (s * v10h, s * v12h), b["kids"]),
                ("R4 groups", "band", (300, 500), b["grp"]),
                ("R6 Solar System", "soft", (0, 48), b["solar"]),
                ("R6 Mars", "soft", (0, 48), b["mars"])]
    elif reading == "C":
        rows = [("R1 forest", "stiff", (20, 600), b["forest"]),
                ("R0 z3400", "stiff", (0, 0), b["z3400"]),
                ("R2 SPARC", "soft", (200, 600 + v11), b["sparc"]),
                ("R3 KiDS hosts (G11a line)", "soft", (200, 600), b["kids"]),
                ("R4 groups", "band", (200, 600), b["grp"]),
                ("R6 Solar System", "soft", (340, 400), b["solar"]),
                ("R6 Mars", "soft", (340, 400), b["mars"])]
    elif reading == "B":
        rows = [("R1 forest", "stiff", (20, 80), b["forest"]),
                ("R0 z3400", "stiff", (0, 0), b["z3400"]),
                ("R2' galaxies (brief: stiff >= 198)", "stiff", (50, 300), b["z3400"]),
                ("R3' KiDS wells (brief: 400-1200)", "soft", (400, 1200), b["kids"])]
    elif reading == "K1":
        rows = [("R1 forest", "stiff", (20, 80), b["forest"]),
                ("planted soft row 400-1200", "soft", (400, 1200), 1.00)]
    return rows


def constraints(rows, p, Ds):
    """Each row -> (lo, hi) on mu0."""
    out = []
    for name, kind, (v1, v2), bd in rows:
        Dmin, Dmax = Delta(v1), Delta(v2)
        if kind == "stiff":
            out.append((name, bd / S(Dmax, p, Ds), math.inf))
        elif kind == "soft":
            out.append((name, 0.0, bd / S(Dmin, p, Ds)))
        else:
            lo, hi = bd
            out.append((name, lo / S(Dmax, p, Ds), hi / S(Dmin, p, Ds)))
    return out


def grade(rows, p, Ds):
    cs = constraints(rows, p, Ds)
    lo = max(c[1] for c in cs)
    hi = min(c[2] for c in cs)
    anchor = cs[0]
    pair = {}
    for c in cs[1:]:
        ok = max(anchor[1], c[1]) <= min(anchor[2], c[2])
        pair[c[0]] = "PASSES" if ok else "FAILS"
    return lo, hi, lo <= hi, pair, cs


P_FROZEN = (2, 3)
DS_FROZEN = {"Delta(130)": Delta(130), "1e-7": 1e-7, "Delta(200)": Delta(200)}
SCAN_DS = np.logspace(-12, -3, 181)
SCAN_P = (2, 3, 4, 6, 10, 20)

L = []
J = {"mutate": MUTATE}


def say(s=""):
    L.append(s)


say("# STV1 row grader%s. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word." % (" MUTATE (S = 1)" if MUTATE else ""))
say("# kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Criteria e09eac0d2b.")

# ---- K0 ----
k0a = abs(Delta(80) / (0.5 * (80e3 / C) ** 2) - 1)
say(f"K0 Delta(80 km/s) = {Delta(80):.6e}; relative to v^2/2c^2: {k0a:.3e} (expected ~ (3/4) beta^2 = {0.75*(80e3/C)**2:.3e})")
say(f"K0 S(Delta_*) = {1.0/(1.0+1.0):.3f} (closed form)")
say(f"K0 BTFR v_c(1e11 Msun) canonical = {vc(1e11, FOOT['canonical']):.2f} km/s (hand 188 +- 1)")
for f, a0 in FOOT.items():
    say(f"   {f}: v_c(1e9, 1e10, 1e11, 1e12) = " + ", ".join(f"{vc(m, a0):.2f}" for m in (1e9, 1e10, 1e11, 1e12)) + " km/s")
say(f"   Delta(20, 48, 80, 130, 200, 300, 370, 400, 1200) = " + ", ".join(f"{Delta(v):.4e}" for v in (20, 48, 80, 130, 200, 300, 370, 400, 1200)))
say(f"   Delta(400)/Delta(300) = {Delta(400)/Delta(300):.8f} (Lean L4 uses <= 1.78)")
J["K0"] = dict(D80=Delta(80), rel=k0a, vc11=vc(1e11, FOOT['canonical']))

results = {}
for reading in ("H", "K", "C", "B", "K1"):
    say("")
    say(f"## Reading {reading}")
    results[reading] = {}
    for f, a0 in FOOT.items():
        b = B[f]
        rows = spans(reading, a0, b)
        cellres = {}
        for p in P_FROZEN:
            for dn, Ds in DS_FROZEN.items():
                lo, hi, ok, pair, cs = grade(rows, p, Ds)
                cellres[f"p={p}, Delta_*={dn}"] = dict(lo=lo, hi=hi, nonempty=ok, pair=pair, rows={n_: [l_, h_] for n_, l_, h_ in cs})
                say(f"{f:9s} p={p} Delta_*={dn:10s} ({Ds:.3e}): mu0 in [{lo:.4g}, {hi:.4g}] -> {'NON-EMPTY' if ok else 'EMPTY'}")
                for name, l_, h_ in cs:
                    say(f"      {name:34s} mu0 >= {l_:.4g}  mu0 <= {h_:.4g}" + ("" if name == cs[0][0] else f"   pair with R1: {pair[name]}"))
        n_ok = sum(1 for v in cellres.values() if v["nonempty"])
        # scan
        scan_ok = []
        for p in SCAN_P:
            for Ds in SCAN_DS:
                lo, hi, ok, _, _ = grade(rows, p, Ds)
                if ok:
                    scan_ok.append((p, Ds, lo, hi))
        # rows failing pairwise with R1 in every frozen cell
        names = list(next(iter(cellres.values()))["pair"].keys())
        fail_all = [n for n in names if all(c["pair"][n] == "FAILS" for c in cellres.values())]
        scan_fail_all = []
        for n in names:
            allfail = True
            for p in SCAN_P:
                for Ds in SCAN_DS:
                    _, _, _, pair, _ = grade(rows, p, Ds)
                    if pair[n] == "PASSES":
                        allfail = False
                        break
                if not allfail:
                    break
            if allfail:
                scan_fail_all.append(n)
        say(f"{f}: frozen cells non-empty {n_ok} of 6; rows failing with R1 in every frozen cell: {fail_all}")
        say(f"{f}: scan (p in {SCAN_P}, 181 Delta_* in 1e-12..1e-3) non-empty points: {len(scan_ok)} of {len(SCAN_P)*len(SCAN_DS)}; rows failing with R1 at every scan point: {scan_fail_all}")
        if scan_ok:
            say(f"      first non-empty scan points: {[(p, f'{d:.3e}', f'{l:.3g}', f'{h:.3g}') for p, d, l, h in scan_ok[:5]]}")
        results[reading][f] = dict(cells=cellres, n_nonempty=n_ok, fail_all=fail_all, scan_nonempty=len(scan_ok),
                                   scan_fail_all=scan_fail_all)
    if reading == "H":
        # FRS1 beside: forest at 30 and 100
        for f, a0 in FOOT.items():
            for fb in FOREST_BESIDE:
                b = dict(B[f]); b["forest"] = fb
                rows = spans("H", a0, b)
                n = sum(1 for p in P_FROZEN for Ds in DS_FROZEN.values() if grade(rows, p, Ds)[2])
                say(f"beside {f}: forest floor {fb}: frozen cells non-empty {n} of 6")
            for kk in ("kids_uncapped", "kids_aest"):
                b = dict(B[f]); b["kids"] = B[f][kk]
                rows = spans("H", a0, b)
                n = sum(1 for p in P_FROZEN for Ds in DS_FROZEN.values() if grade(rows, p, Ds)[2])
                say(f"beside {f}: KiDS line {kk} = {B[f][kk]}: frozen cells non-empty {n} of 6")
J["readings"] = results

# ---- L3 hypothesis check (any antitone S): soft row's smallest Delta <= stiff row's largest Delta ----
say("")
say("## L3 (any antitone S): pairs whose hypothesis holds, reading H")
for f, a0 in FOOT.items():
    rows = spans("H", a0, B[f])
    st = rows[0]
    for r in rows[1:]:
        if r[1] in ("soft", "band"):
            dsoft = Delta(r[2][0])
            dstiff = Delta(st[2][1])
            hi = r[3] if r[1] == "soft" else r[3][1]
            holds = dsoft <= dstiff and hi < st[3]
            say(f"{f}: {r[0]:30s} Delta_soft {dsoft:.3e} <= Delta_stiff(R1) {dstiff:.3e}: {dsoft <= dstiff}; bound {hi} < {st[3]}: {hi < st[3]} -> L3 {'APPLIES (no mu0 for ANY antitone S)' if holds else 'does not apply'}")
for f, a0 in FOOT.items():
    rows = spans("K", a0, B[f])
    st = rows[0]
    for r in rows[1:]:
        if r[1] in ("soft", "band"):
            dsoft = Delta(r[2][0]); dstiff = Delta(st[2][1])
            hi = r[3] if r[1] == "soft" else r[3][1]
            holds = dsoft <= dstiff and hi < st[3]
            say(f"K {f}: {r[0]:30s} v_soft_min {r[2][0]:.1f} vs 80 -> L3 {'APPLIES' if holds else 'does not apply'}")

# ---- health (frozen numeric line): full Hessian from stv1_sympy.json ----
say("")
say("## Health, decoupling limit (Hessian from stv1_sympy.json; geometric units G = c = 1, K = 4 pi)")
SJ = json.load(open(f"{HERE}/stv1_sympy.json"))
sym = {n: sp.Symbol(n) for n in ("S0", "S1", "S2", "mu0", "q", "v", "K", "rho")}
ent = {}
for key in ("pi_t,pi_t", "pi_t,V_x", "V_x,V_x", "V_y,V_y"):
    e = sp.sympify(SJ[f"S5 Hessian[{key}]"], locals=sym)
    ent[key] = sp.lambdify([sym[n] for n in ("S0", "S1", "S2", "mu0", "q", "v", "K", "rho")], e, "math")


def Sderivs(D, p, Ds):
    x = D / Ds
    S0 = 1 / (1 + x ** p)
    Sx = -p * x ** (p - 1) / (1 + x ** p) ** 2
    Sxx = (p * x ** (p - 2) * ((p + 1) * x ** p - (p - 1))) / (1 + x ** p) ** 3
    return S0, Sx / Ds, Sxx / Ds ** 2


def hessian_eigs(p, Ds, v_kms, rho_si, q, mu0_permpc):
    S0, S1, S2 = Sderivs(Delta(v_kms), p, Ds)
    if MUTATE:
        S0, S1, S2 = 1.0, 0.0, 0.0
    mu0 = mu0_permpc / MPC
    rho = G * rho_si / C ** 2
    beta = v_kms * 1e3 / C
    Kg = 4 * math.pi
    args = (S0, S1, S2, mu0, q, beta, Kg, rho)
    a = ent["pi_t,pi_t"](*args); c = ent["pi_t,V_x"](*args); mx = ent["V_x,V_x"](*args); my = ent["V_y,V_y"](*args)
    M = np.array([[a, c, 0], [c, mx, 0], [0, 0, my]])
    return np.linalg.eigvalsh(M), rho, (a, c, mx, my)


Jh = {}
for f, a0 in FOOT.items():
    v9 = vc(1e9, a0)
    q = (v9 * 1e3 / C) ** 2
    for p in P_FROZEN:
        for dn, Ds in DS_FROZEN.items():
            mu0 = B[f]["forest"] / S(Delta(80), p, Ds)
            ev, rho_g, parts = hessian_eigs(p, Ds, v9, 4.20e-28, q, mu0)
            word = "GHOST" if ev.min() < 0 else "no ghost"
            say(f"{f:9s} p={p} Delta_*={dn:10s} SPARC 1e9 at v_c {v9:.1f}, rho_b 4.20e-28, q {q:.3e}, mu0 {mu0:.4g}/Mpc: "
                f"eigs/rho_b = {ev.min()/rho_g:+.3e} .. {ev.max()/rho_g:+.3e}; transverse inertia/rho_b = {parts[3]/rho_g:+.3e} -> {word}")
            Jh[f"{f} p={p} {dn}"] = dict(min_over_rho=ev.min() / rho_g, word=word)
    # beside: forest point v = 80, rho_b 1.134e-27, q from rho_Q = mu^2 q / K with the z 2 mean cold density
    for p in P_FROZEN:
        Ds = 1e-7
        mu0 = B[f]["forest"] / S(Delta(80), p, Ds)
        qf = 4 * math.pi * G * 6.13e-26 / (C ** 2 * (mu0 / MPC) ** 2)
        ev, rho_g, parts = hessian_eigs(p, Ds, 80, 1.134e-27, qf, mu0)
        say(f"beside {f} p={p} Delta_*=1e-7 forest v 80, rho_b 1.134e-27, q {qf:.3e}: min eig/rho_b {ev.min()/rho_g:+.3e}")
J["health"] = Jh

# ---- PF1 alpha1, alpha2 effective ----
say("")
say("## PF1 alpha1_eff = mu0^2 r^2 max|dS/dDelta| over the span (r = 2e9 m pulsar binary; alpha2 at r = 6.957e8 m)")
PF = {}
for rd, span in (("H", (0, 48)), ("C", (340, 400))):
    for mu0pm in (2.512e4, 1.417e5):
        worst1 = worst2 = 0.0
        for p in P_FROZEN:
            for dn, Ds in DS_FROZEN.items():
                vs = np.linspace(span[0], span[1], 2001)
                dS = max(abs(Sderivs(Delta(vv), p, Ds)[1]) for vv in vs)
                if MUTATE:
                    dS = 0.0
                m = mu0pm / MPC
                worst1 = max(worst1, m ** 2 * (2e9) ** 2 * dS)
                worst2 = max(worst2, m ** 2 * (6.957e8) ** 2 * dS)
        say(f"reading {rd}, mu0 {mu0pm:.4g}/Mpc: alpha1_eff max {worst1:.3e} (bound 3.3e-5: {'PASSES' if worst1 < 3.3e-5 else 'FAILS'}); "
            f"alpha2_eff max {worst2:.3e} (bound 1.6e-9: {'PASSES' if worst2 < 1.6e-9 else 'FAILS'})")
        PF[f"{rd} {mu0pm}"] = (worst1, worst2)
J["PF1"] = PF

# ---- words ----
say("")
H = results["H"]
k1 = results["K1"]
k1_ok = all(k1[f]["n_nonempty"] >= 1 for f in FOOT)
say(f"K1 (known PASS, the proposal's own picture): non-empty frozen cells canonical {k1['canonical']['n_nonempty']}, alt {k1['alt']['n_nonempty']} -> {'PASS' if k1_ok else 'BROKEN'}")
if not MUTATE:
    if not k1_ok:
        word = "NOT DECIDED (K1 failed)"
    elif all(H[f]["n_nonempty"] == 0 for f in FOOT):
        rows_f = sorted(set(H["canonical"]["fail_all"]) & set(H["alt"]["fail_all"]))
        word = "VELOCITY KEY FAILS (" + ", ".join(rows_f) + ")"
        if all(H[f]["scan_nonempty"] == 0 for f in FOOT):
            word += " FOR EVERY Delta_*, p (scan)"
    elif all(H[f]["n_nonempty"] >= 1 for f in FOOT):
        word = "VELOCITY KEY PASSES (reading H rows; health and PF beside)"
    else:
        word = "NOT DECIDED (footings differ)"
    say(f"WORD (reading H): {word}")
    J["word"] = word
else:
    say(f"MUTATE bite line: K1 non-empty cells must fall from >= 1 to 0 -> canonical {k1['canonical']['n_nonempty']}, alt {k1['alt']['n_nonempty']}: "
        + ("BITES" if all(k1[f]['n_nonempty'] == 0 for f in FOOT) else "DOES NOT BITE"))
    J["mutate_bites"] = all(k1[f]['n_nonempty'] == 0 for f in FOOT)

open(f"{HERE}/stv1_rows{TAG}.out", "w").write("\n".join(L) + "\n")
json.dump(J, open(f"{HERE}/stv1_rows{TAG}.json", "w"), indent=1, default=str)
print("\n".join(L))
if MUTATE and not J["mutate_bites"]:
    sys.exit(1)
if MUTATE:
    sys.exit(1)  # a MUTATE run that bites exits 1 by convention (planted error)
