#!/usr/bin/env python3
"""QW5_CARRIER_DYN W2/W3/W4 - solve the held system, no fitting anywhere.

The carrier is a solution of (E2)+(E5) of scripts/qw5_derive.py:
    T = ((1+C) + sqrt((1+C)^2 + 4(1+C)u^2))/2 ,   C'' - 2C'/u = -eta^2 T
with the origin series C = (eta^2/2)u^2 + a3 u^3 + a4 u^4 + a5 u^5 + a6 u^6 + O(u^7)
(a3 free; a2, a4, a5, a6 fixed by the recursion).  eta = mu r_M per cell and
footing.  a3 is fixed by matched donors C(3.5 x_ta) = 0 when such a member exists.
No parameter is fitted to any score.

Reads: astra_63_push/compensated_results.json, compensated.json, shells.json, RGK1 node machinery.
Writes: QW5_CARRIER_DYN_results.json, QW5_SOLVE.out.

Run: python3 -B scripts/qw5_solve.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import math
import runpy
import resource
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

T0 = time.time()
LOG = []


def P(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]
assert (REPO / "astra_63_push" / "CLOSURE.md").is_file(), "run from inside the repository checkout"
RGK1 = REPO / "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule"
rgk = runpy.run_path(str(RGK1 / "rgk1_layout_eval.py"))
RESULTS = json.loads((REPO / "astra_63_push" / "compensated_results.json").read_text())

MPC = 3.0856775814913673e22
MU_BENCH = 198.0 / MPC
VARIANTS = ["c", "m", "p"]
FOOTINGS = ["canonical", "alt"]
LOG10_MB = 10.75
Z = 0.3
X_DON = 3.5
EDGES = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 4.00])
TOL_POS = -1e-15
TOL_DON = 1e-9
MU_LADDER = [198.0, 19.8, 1.98, 0.198, 0.0198, 0.00198]


# ------------------------------------------------------------------ the held system
def apparent_T(C, u):
    one = np.asarray(1.0 + C, float)
    out = np.full(one.shape, np.nan)
    ok = one > 0.0
    o = one[ok]
    uu = np.asarray(u, float)[ok]
    out[ok] = 0.5 * (o + np.sqrt(o * o + 4.0 * o * uu * uu))
    return out


def series_coeffs(eta, a3):
    a2 = 0.5 * eta * eta
    a4 = -eta * eta * (a2 + 1.0) / 4.0
    a5 = -eta * eta * a3 / 10.0
    a6 = eta * eta * (1.0 - a4) / 18.0
    return a2, a4, a5, a6


def integrate(eta, a3, x_end, n_nodes=2001, variant="T"):
    """u-form integration of E5 from the origin series. Returns dict with the
    survival radius `end`, or None on numerical failure."""
    x0 = 1e-5 * x_end
    a2, a4, a5, a6 = series_coeffs(eta, a3)
    C0 = a2 * x0**2 + a3 * x0**3 + a4 * x0**4 + a5 * x0**5 + a6 * x0**6
    v0 = 2 * a2 * x0 + 3 * a3 * x0**2 + 4 * a4 * x0**3 + 5 * a5 * x0**4 + 6 * a6 * x0**5

    def rhs(u, y):
        C, Cp = y
        src = apparent_T(C, u) if variant == "T" else 1.0 + C
        if not np.isfinite(src):
            return [np.nan, np.nan]
        return [Cp, 2.0 * Cp / u - eta * eta * src]

    def stop(u, y):
        return (1.0 + y[0]) - 1e-12
    stop.terminal = True
    stop.direction = -1
    try:
        sol = solve_ivp(rhs, (x0, x_end), [C0, v0], method="DOP853", rtol=1e-12, atol=1e-30,
                        dense_output=True, events=stop)
    except (ValueError, RuntimeError):
        return None
    end = float(sol.t[-1])
    out = dict(end=end, survived=bool(end >= x_end * (1 - 1e-9)), C_end=float(sol.y[0, -1]),
               C_max=float(np.max(sol.y[0])), x_end=x_end, eta=eta, a3=a3)
    if not out["survived"]:
        return out
    u = np.linspace(x0, x_end, n_nodes)
    C, Cp = sol.sol(u)
    out.update(u=u, C=C, Cp=Cp, T=apparent_T(C, u))
    return out


def density_from(sol):
    u, Cp = sol["u"], sol["Cp"]
    w = Cp / (u * u)
    return u, w, w / (4 * np.pi)


def interp_at(sol, x):
    return float(np.interp(x, sol["u"], sol["C"]))


def max_extent(eta, x_end, n_scan=44):
    """Largest survival radius over an amplitude scan (the branch's reach)."""
    scale = eta * eta / (2.0 * x_end)
    best, best_a3, best_cmax = 0.0, None, np.nan
    for f in np.geomspace(1e-8, 1e24, n_scan):
        a3 = f * scale
        r = integrate(eta, a3, x_end, 201)
        if r is not None and r["end"] > best:
            best, best_a3, best_cmax = r["end"], a3, r["C_max"]
    return best, best_a3, best_cmax


def member(eta, x_end, variant="T", n_scan=110):
    """Matched-donor member: a3 with C(x_end) = 0 among solutions that survive."""
    scale = eta * eta / (2.0 * x_end)
    prev = None
    hit = None
    for f in np.geomspace(1e-8, 1e24, n_scan):
        a3 = f * scale
        r = integrate(eta, a3, x_end, 401, variant)
        if r is not None and r["survived"]:
            if r["C_end"] > 0:
                hit = a3
                break
            prev = a3
    if hit is None:
        return None, None

    def g(a3):
        r = integrate(eta, a3, x_end, 401, variant)
        return -1.0 if (r is None or not r["survived"]) else r["C_end"]

    lo = prev if prev is not None else 1e-8 * scale
    if g(lo) > 0:
        return None, None
    a3r = brentq(g, lo, hit, xtol=1e-300, rtol=1e-13, maxiter=200)
    return a3r, integrate(eta, a3r, x_end, 4001, variant)


def profile_stats(sol, x):
    u, w, rho = density_from(sol)
    m = (u > 0) & (u <= x * (1 + 1e-12))
    mall = u > 0
    Cx, C08 = interp_at(sol, x), interp_at(sol, 0.8 * x)
    inc = np.array([interp_at(sol, e * x) for e in EDGES])
    idx = np.where(np.diff(np.sign(w[mall])) != 0)[0]
    xz = float(u[mall][idx[0]]) if len(idx) else float("nan")
    return dict(C_x=Cx, C_08=C08, ratio=C08 / Cx, T_x=float(np.interp(x, u, sol["T"])),
                T_08=float(np.interp(0.8 * x, u, sol["T"])), rho_min=float(np.min(rho[m])),
                C_max=float(np.max(sol["C"])), x_z=xz, dw_max=float(np.max(np.diff(w[m]))),
                shells=np.diff(inc).tolist(), inside_012=float(inc[0]), edges=EDGES.tolist())


# ------------------------------------------------------------------ cells
_NPZ = None


def _npz():
    global _NPZ
    if _NPZ is None:
        _NPZ = dict(np.load(RGK1 / "rgk1_layout.npz"))
    return _NPZ


def cell_params(variant, footing):
    dd = _npz()
    i = int(np.argmin(abs(dd["LMG"] - LOG10_MB)))
    j = int(np.argmin(abs(dd["ZG"] - Z)))
    p = rgk["node_params"](dd, FOOTINGS.index(footing), VARIANTS.index(variant), i, j)
    key = f"{variant}|{footing}"
    st = RESULTS["rows"][key]["static"]
    return dict(key=key, x_ta=float(p["xta"]), rM=float(p["rM"]), X=float(p["X"]),
                A=float(st["T"][0]), B=float(st["T"][1]),
                cA=float(st["carrier"][0]), cB=float(st["carrier"][1]))


# ------------------------------------------------------------------ W2 machinery controls
P("=" * 100)
P("QW5_CARRIER_DYN  W2 machinery controls")
P("=" * 100)
s0 = integrate(0.0, 0.3, 4.0, 4001, "T")
resid_a = float(np.max(np.abs(s0["C"] - 0.3 * s0["u"]**3)))
u0, w0, r0 = density_from(s0)
P(f"W2a eta=0 exact family C=a u^3 (a=0.3): max|C_num - a u^3| = {resid_a:.3e}  (<= 1e-12 required)")
P(f"     uniform rho~ = 3a/(4 pi) = {3*0.3/(4*np.pi):.9f} ; measured spread {float(np.max(r0)-np.min(r0)):.3e}")
w2a = resid_a <= 1e-12

eta_g, a3_g, xg = 0.002, 1e-2, 60.0
sA = integrate(eta_g, a3_g, xg, 1001, "T")
sB = integrate(eta_g, a3_g, xg, 2001, "T")


def ode_resid(sol, eta):
    u, Cp, T = sol["u"], sol["Cp"], sol["T"]
    Cpp = np.gradient(Cp, u)
    r = Cpp - 2.0 * Cp / u + eta * eta * T
    return float(np.sqrt(np.mean(r[20:-20]**2)) / (np.max(np.abs(eta * eta * T)) + 1e-30))


ok_b = bool(sA and sA.get("survived") and sB and sB.get("survived"))
rA, rB = (ode_resid(sA, eta_g), ode_resid(sB, eta_g)) if ok_b else (np.nan, np.nan)
P(f"W2b E5 normalised residual: 1001 nodes {rA:.3e} ; 2001 nodes {rB:.3e} ; ratio {rA/rB:.3f} (>=3.5 required)")
w2b = bool((rA / rB) >= 3.5 and rB < 1e-6)
Tcheck = apparent_T(sB["C"][1:-1], sB["u"][1:-1])
res_c = float(np.max(np.abs(Tcheck - sB["T"][1:-1])))
P(f"W2c |T_from_quadratic(C,u) - T| max = {res_c:.3e}  (<= 1e-12 required)")
w2c = res_c <= 1e-12
P(f"W2 :: eta=0 control {'PASS' if w2a else 'FAIL'} ; convergence {'PASS' if w2b else 'FAIL'} ; algebra {'PASS' if w2c else 'FAIL'}")
W2 = dict(eta0_resid=resid_a, eta0_spread=float(np.max(r0) - np.min(r0)), resid_1001=rA, resid_2001=rB,
          ratio=float(rA / rB) if rB else None, algebra=res_c, pass_=bool(w2a and w2b and w2c))
P("")

# ------------------------------------------------------------------ W3 per cell, benchmark
P("=" * 100)
P("QW5_CARRIER_DYN  W3 the derived family, six cells, benchmark mu = 198/Mpc, footings separate")
P("=" * 100)
cells = {}
W3_pass = True
for footing in FOOTINGS:
    for variant in VARIANTS:
        cp = cell_params(variant, footing)
        x, x3 = cp["x_ta"], X_DON * cp["x_ta"]
        eta = MU_BENCH * cp["rM"]
        umax, a3max, cmax = max_extent(eta, x3)
        a3, sol = member(eta, x3)
        row = dict(key=cp["key"], footing=footing, variant=variant, x_ta=x, x_don=x3, eta=eta,
                   mu_per_Mpc=198.0, rM=cp["rM"], X=cp["X"], u_max=umax, eta_u_max=eta * umax,
                   stored_A=cp["A"], stored_B=cp["B"], stored_c08=cp["cA"], stored_cx=cp["cB"],
                   stored_ratio=cp["cB"] / cp["cA"])
        if sol is None:
            row.update(member_exists=False)
            W3_pass = False
            P(f"{cp['key']:12s} eta={eta:.6f}  MAX EXTENT over the amplitude scan u_max={umax:.4f} "
              f"({eta*umax:.4f}/eta) = {umax/x:.4f} x_ta  < x_ta => NO matched-donor member reaches turnaround")
        else:
            st = profile_stats(sol, x)
            st.update(member_exists=True, a3=a3)
            row.update(st)
            ok_pos = st["rho_min"] >= TOL_POS
            ok_two = st["C_x"] >= st["C_08"]
            ok_win = 0.512 <= st["ratio"] <= 1.0
            ok_don = abs(sol["C_end"]) <= TOL_DON * max(st["C_max"], 1.0) and st["x_z"] >= x
            row.update(ok_pos=bool(ok_pos), ok_two=bool(ok_two), ok_window=bool(ok_win), ok_donor=bool(ok_don),
                       ok=bool(ok_pos and ok_two and ok_win and ok_don))
            W3_pass &= row["ok"]
            P(f"{cp['key']:12s} eta={eta:.6f} a3={a3:+.4e} C(x)={st['C_x']:+.6e} ratio={st['ratio']:.6f} "
              f"rho_min={st['rho_min']:+.3e} x_z={st['x_z']:.3f} C_max={st['C_max']:+.3e} "
              f"-> {'PASS' if row['ok'] else 'REJECTED'}")
        cells[cp["key"]] = row
P(f"W3 :: {'PASS on all six cells' if W3_pass else 'FAIL - no matched-donor member reaches turnaround at the benchmark (see above)'}")
P("")
P("the reach law measured here (three stiffnesses, frozen ladder):")
reach = []
for mu in (198.0, 19.8, 1.98):
    eta = mu / MPC * cells["c|canonical"]["rM"]
    u, _, cm = max_extent(eta, cells["c|canonical"]["x_don"])
    reach.append(dict(mu=mu, eta=eta, u_max=u, eta_u_max=eta * u))
    P(f"   mu={mu:9.4f}/Mpc eta={eta:.4e} u_max={u:.4f} eta*u_max={eta*u:.4f}")
P("   => a held member reaches 3.5 x_ta only if eta <= (eta*u_max)/(3.5 x_ta); at these nodes "
  f"eta_limit = {reach[0]['eta_u_max']/(3.5*cells['c|canonical']['x_ta']):.6e} "
  f"(mu_limit = {reach[0]['eta_u_max']/(3.5*cells['c|canonical']['x_ta'])/cells['c|canonical']['rM']*MPC:.4f}/Mpc)")
P("")

# ------------------------------------------------------------------ W3c amplitude vs stiffness
P("=" * 100)
P("QW5_CARRIER_DYN  W3c matched-donor members across the descriptive mu ladder (post hoc, never evidence)")
P("=" * 100)
ladder = {}
for key in ["c|canonical", "c|alt"]:
    c = cells[key]
    x, x3 = c["x_ta"], c["x_don"]
    for mu in MU_LADDER:
        eta = mu / MPC * c["rM"]
        a3, s = member(eta, x3)
        if s is None:
            ladder[f"{key}|{mu}"] = dict(member_exists=False, eta=eta, mu_per_Mpc=mu)
            P(f"   {key:12s} mu={mu:10.6f}/Mpc eta={eta:.4e} : NO matched-donor member (u_max/x_ta = "
              f"{max_extent(eta, x3)[0]/x:.3f})")
            continue
        st = profile_stats(s, x)
        st.update(member_exists=True, a3=float(a3), eta=float(eta), mu_per_Mpc=float(mu),
                  ok_pos=bool(st["rho_min"] >= TOL_POS))
        ladder[f"{key}|{mu}"] = st
        P(f"   {key:12s} mu={mu:10.6f}/Mpc eta={eta:.4e} a3={a3:+.4e} C(0.8x)={st['C_08']:+.6e} C(x)={st['C_x']:+.6e} "
          f"ratio={st['ratio']:.6f} T(x)={st['T_x']:.4f} x_z={st['x_z']:.2f} pos={'Y' if st['ok_pos'] else 'N'} "
          f"(stored {c['stored_c08']:+.3f}/{c['stored_cx']:+.3f})")
P("")

# record-amplitude member: C(x_ta) = the stored outer carrier, eta interpolated in log-log (C ~ eta^2)
P("record-amplitude matched-donor member (C(x) = the stored outer carrier):")
rec_member = None
for key in ["c|canonical", "c|alt"]:
    c = cells[key]
    x, x3 = c["x_ta"], c["x_don"]
    target = c["stored_cx"]
    pts = [(ladder[f"{key}|{mu}"]["eta"], ladder[f"{key}|{mu}"]["C_x"])
           for mu in MU_LADDER if ladder.get(f"{key}|{mu}", {}).get("member_exists") and ladder[f"{key}|{mu}"]["C_x"] > 0]
    eta_r = None
    for (e1, c1), (e2, c2) in zip(pts, pts[1:]):
        lo, hi = min(c1, c2), max(c1, c2)
        if lo <= target <= hi:
            t = (math.log(target) - math.log(c1)) / (math.log(c2) - math.log(c1))
            eta_r = math.exp(math.log(e1) + t * (math.log(e2) - math.log(e1)))
            break
    if eta_r is None:
        P(f"   {key:12s} not bracketed by the ladder -> NOT EVALUATED")
        continue
    a3r, sr = member(eta_r, x3, n_scan=200)
    if sr is None:
        P(f"   {key:12s} eta={eta_r:.4e} shooting failed")
        continue
    st = profile_stats(sr, x)
    st.update(eta=float(eta_r), mu_per_Mpc=float(eta_r / c["rM"] * MPC), a3=float(a3r),
              ok_pos=bool(st["rho_min"] >= TOL_POS))
    P(f"   {key:12s} mu={st['mu_per_Mpc']:.6f}/Mpc eta={eta_r:.4e} C(0.8x)={st['C_08']:+.6f} C(x)={st['C_x']:+.6f} "
      f"ratio={st['ratio']:.6f} (window [0.512,1]) T(0.8x)={st['T_08']:.4f} T(x)={st['T_x']:.4f} "
      f"rho_min={st['rho_min']:+.3e} x_z={st['x_z']:.3f} -> stored A={c['stored_A']:.4f} B={c['stored_B']:.4f}")
    if key == "c|canonical":
        rec_member = st
P("")

# ------------------------------------------------------------------ W4 record comparison
P("=" * 100)
P("QW5_CARRIER_DYN  W4 record comparison (descriptive, no threshold)")
P("=" * 100)
n_out = 0
for k, c in cells.items():
    out = not (0.512 <= c["stored_ratio"] <= 1)
    n_out += out
    P(f"   {k:12s} stored C(0.8x)={c['stored_c08']:+.6f} C(x)={c['stored_cx']:+.6f} ratio={c['stored_ratio']:+.6f} "
      f"-> {'OUTSIDE the window [0.512,1]' if out else 'INSIDE'}")
P(f"   :: {n_out}/6 stored ratios outside [0.512, 1]")
P("")
for k, c in cells.items():
    y = max(1.0, c["stored_A"]**2 / (c["stored_A"] + 0.64 * c["x_ta"]**2))
    R = 0.5 * (y + math.sqrt(y * y + 4 * y * c["x_ta"]**2))
    c["forced_R"] = R
    c["forced_excess"] = R - c["stored_B"]
    P(f"   {k:12s} y={y:.6f} R(y,x)={R:.6f} B_stored={c['stored_B']:.6f} excess={R-c['stored_B']:+.6f}")
P("")

# ------------------------------------------------------------------ robustness: (1+C) reading
P("=" * 100)
P("QW5_CARRIER_DYN  robustness - the alternative held reading source = 1+C (the QW4 K7 form)")
P("=" * 100)
variant_check = {}
for key in ["c|canonical", "c|alt"]:
    c = cells[key]
    x, x3 = c["x_ta"], c["x_don"]
    umax, _, _ = max_extent(c["eta"], x3)
    a3v, sv = member(c["eta"], x3, variant="1+C")
    if sv is None:
        variant_check[key] = dict(member_exists=False, u_max=umax, mu_limit=None)
        P(f"   {key:12s} u_max={umax:.4f} ({umax/x:.4f} x_ta) ; no matched-donor member at the benchmark")
        continue
    st = profile_stats(sv, x)
    variant_check[key] = dict(member_exists=True, u_max=umax, **st)
    P(f"   {key:12s} a3={a3v:+.4e} C(0.8x)={st['C_08']:+.4e} C(x)={st['C_x']:+.4e} ratio={st['ratio']:.6f}")
P("")

rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
rss_mb = rss / (1024.0 * 1024.0) if sys.platform == "darwin" else rss / 1024.0
P("=" * 100)
P(f"W2 {'PASS' if W2['pass_'] else 'FAIL'} ; W3 {'PASS' if W3_pass else 'FAIL (no member reaches turnaround at the benchmark)'} ; "
  f"run {time.time()-T0:.2f} s ; peak RSS {rss_mb:.2f} MB")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")

out = dict(lane="QW5_CARRIER_DYN", wave="2026-12-12",
           constants=dict(mu_per_Mpc=198.0, donor_outer=X_DON, log10_Mb=LOG10_MB, z=Z,
                          a0_canonical=9.3603e-11, a0_alt=1.1312e-10, tol_pos=TOL_POS, tol_donor=TOL_DON),
           W2=W2, W3_pass=bool(W3_pass), cells=cells, reach=reach, ladder=ladder,
           record_member=rec_member, variant_1pC=variant_check,
           seconds=round(time.time() - T0, 3), peak_rss_MB=round(rss_mb, 2))
(LANE / "QW5_CARRIER_DYN_results.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
(LANE / "QW5_SOLVE.out").write_text("\n".join(LOG) + "\n")
P(f"written {LANE.name}/QW5_CARRIER_DYN_results.json and QW5_SOLVE.out")
