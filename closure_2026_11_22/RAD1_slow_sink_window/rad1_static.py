"""RAD1 static side of Part 1 (FROZEN_CRITERIA.md section 4, Bounds and KA-S), coupling (i):
- KA-S: STP1's point-mass static kernel and beta_max_local (1e-3 line) reproduced (within 1 %).
- Plummer law (b = 0.3) with the held field's tail: Phi_u(r) = (1/r) Int_0^r u r'^2 + Int_r^inf u r'  (u = w - wstar);
  delta(r) = (2 beta^2/cd^4)|Phi_u(r)|; beta_loc from max_{r <= x_k} |Delta log10 g_obs| = 0.054 dex (primary) and from
  max |delta| = 1e-3 (strict, STP1's line).
- Health H: radial l = 0 operator -lap + U, U = (2 beta^2/cd^4) q(s), q = (4 w w'' - s w' w'' - w'^2)/w''; negative mode
  iff the zero-energy solution has a node in (0, 20 x_k); beta_H by bisection. STP1's local T3 pairing reported.
Usage: nice -n 19 python3 -I -B rad1_static.py OUT.json > rad1_static.out
Run units G = a0 = M_b = 1. Cold dark energy is a gravitating field component, never a particle. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from scipy.integrate import quad, solve_ivp

T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = sys.argv[1]
stp = json.load(open(os.path.join(REPO, "closure_2026_11_22", "STP1_stopping_term", "stp1_numbers.json")))
rrg = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
qd = lambda f, a, b: quad(f, a, b, limit=500, epsabs=1e-14, epsrel=1e-10)[0]
SCL = 0.999999

def w(s): return -s - math.log1p(-s)
def u(s): return 2 * w(s) - s * s / (1 - s)
def q_of(s):
    w1 = s / (1 - s); w2 = 1 / (1 - s)**2; ww = w(s)
    return (4 * ww * w2 - s * w1 * w2 - w1 * w1) / w2
# ---- KA-S: STP1's point-mass kernel (copy of stp1_numbers' s_law with 1 - s carried exactly, and pot())
def s_pm(x):
    y = 1 / x**2; rt = math.sqrt(y * y + 4 * y); return (-y + rt) / 2, 2 / (2 + y + rt)
def u_pm(x):
    s, om = s_pm(x); ww = -s - math.log(om); return ww - (s * s / om - ww)
def pot_pm(r, X):
    return qd(lambda q: u_pm(q) * q * q, 1e-6, min(r, X)) / r + (qd(lambda q: u_pm(q) * q, r, X) if r < X else 0.0)
ka = []
for c in stp["cells"]:
    if abs(c["z"]) > 1e-9: continue
    kern = max(abs(pot_pm(r, c["x_k"])) for r in np.geomspace(0.05, c["x_k"], 40))
    bl = math.sqrt(1e-3 * c["c_over_vf"]**4 / (2 * kern))
    ka.append(dict(footing=c["footing"], logMb=c["logMb"], k=c["k"], kern=kern, kern_stp1=c["kernel_max"], beta=bl, beta_stp1=c["beta_max_local"],
                   rel=max(abs(kern / c["kernel_max"] - 1), abs(bl / c["beta_max_local"] - 1))))
ka_ok = all(x["rel"] <= 0.01 for x in ka)
P(f"KA-S (STP1 point-mass kernel and beta_max_local, {len(ka)} z = 0 cells): max rel diff {max(x['rel'] for x in ka):.2e} -> {'PASS' if ka_ok else 'FAIL'}")

# ---- Plummer law with tail
B = 0.3
def Mb(x): return x**3 / (x * x + B * B) ** 1.5
def slaw(y): return (-y + math.sqrt(y * y + 4 * y)) / 2
def Qlaw(x): return x * x * slaw(Mb(x) / x**2)
def s_prof(x, xk, Qk): return slaw(Mb(x) / x**2) if x <= xk else min(Qk / x**2, SCL)
def gobs(y, d): return y + (1 + d) * slaw(y / (1 + d))
cells = []
for fo in ("canonical", "alt"):
    for lM in (9.4, 10.45):
        for k in (2, 3):
            row = rrg[f"{fo}|z0.0|k{k}|{lM:g}"]; xk = row["x_k"]; Qk = Qlaw(xk)
            sc = [c for c in stp["cells"] if c["footing"] == fo and abs(c["logMb"] - lM) < 1e-9 and c["k"] == k and abs(c["z"]) < 1e-9][0]
            cd = sc["c_over_vf"]; vf = 299792.458 / cd; tunit = sc["tunit_Gyr"]; rM = sc["rM_kpc"]
            XT = 60 * xk
            uu = lambda q: u(s_prof(q, xk, Qk))
            def Phi(r):
                inner = qd(lambda q: uu(q) * q * q, 1e-6, min(r, xk)) + (qd(lambda q: uu(q) * q * q, xk, r) if r > xk else 0.0)
                outer = qd(lambda q: uu(q) * q, r, xk) if r < xk else 0.0
                outer += qd(lambda q: uu(q) * q, max(r, xk), XT)
                return inner / r + outer
            rg = np.geomspace(0.01, xk, 120)
            Ph = np.array([abs(Phi(r)) for r in rg])
            S_tot = qd(lambda q: uu(q) * q * q, 1e-6, xk) + qd(lambda q: uu(q) * q * q, xk, XT)
            def dlog_max(beta):
                d = 2 * beta**2 / cd**4 * Ph; y = np.array([Mb(r) / r**2 for r in rg])
                return float(np.max(np.abs(np.log10(np.array([gobs(yy, dd) for yy, dd in zip(y, d)]) / np.array([gobs(yy, 0.0) for yy in y])))))
            lo, hi = 1.0, 1e9
            for _ in range(200):
                mid = math.sqrt(lo * hi)
                if dlog_max(mid) > 0.054: hi = mid
                else: lo = mid
            beta_loc = lo
            beta_strict = math.sqrt(1e-3 * cd**4 / (2 * Ph.max()))
            delta_at_loc = 2 * beta_loc**2 / cd**4 * Ph.max()
            # ---- health H: zero-energy radial solution node count
            def nodes(beta, Rout=20 * xk):
                C = 2 * beta**2 / cd**4
                def rhs(r, Y): return [Y[1], C * q_of(s_prof(r, xk, Qk)) * Y[0]]
                sol = solve_ivp(rhs, [1e-4, Rout], [1e-4, 1.0], rtol=1e-9, atol=1e-14, max_step=0.02 * xk, dense_output=False)
                ph = sol.y[0]
                return int(np.sum(np.sign(ph[1:]) != np.sign(ph[:-1]))), float(ph[-1])
            n_loc, _ = nodes(beta_loc)
            # beta_H: smallest beta with a node
            lo, hi = beta_loc, beta_loc
            while nodes(hi)[0] == 0 and hi < 1e12: lo = hi; hi *= 4
            if hi >= 1e12: beta_H = float("inf")
            else:
                for _ in range(60):
                    mid = math.sqrt(lo * hi)
                    if nodes(mid)[0] > 0: hi = mid
                    else: lo = mid
                beta_H = hi
            # STP1's local T3 pairing at a given beta (analytic Hessian of a^2 w(p/a) in (p, ln a))
            def t3(beta):
                worst = None
                for sv in (0.05, 0.5, 0.95):
                    w1 = sv / (1 - sv); w2 = 1 / (1 - sv)**2; ww = w(sv)
                    Wpp = w2; Wqq = beta**2 * (4 * ww - 3 * sv * w1 + sv * sv * w2); Wpq = beta * (w1 - sv * w2)
                    for kk in (1 / xk, 1 / (11 * xk)):
                        gr = cd**4 * kk**2 / 2
                        rel = (Wpp * (Wqq + gr) - Wpq**2) / (Wpp * gr); worst = rel if worst is None else min(worst, rel)
                return worst
            # beta at which STP1's pairing first fails
            lo2, hi2 = 1.0, 1e9
            for _ in range(200):
                mid = math.sqrt(lo2 * hi2)
                if t3(mid) <= 0: hi2 = mid
                else: lo2 = mid
            o = dict(footing=fo, logMb=lM, k=k, x_k=xk, Q_k=Qk, cd=cd, v_f_kms=vf, t_unit_Gyr=tunit, rM_kpc=rM, R_k_kpc=xk * rM,
                     Phi_max=float(Ph.max()), S_static=S_tot, beta_loc=beta_loc, delta_max_at_beta_loc=delta_at_loc, beta_strict=beta_strict,
                     beta_cos_c=stp["per_footing"][fo]["beta_max_cosmic"], nodes_at_beta_loc=n_loc, H_pass_at_beta_loc=bool(n_loc == 0),
                     beta_H=beta_H, beta_H_over_beta_loc=beta_H / beta_loc, T3_stp1_at_253=t3(253.0), T3_stp1_at_beta_loc=t3(beta_loc),
                     beta_T3_stp1_fail=hi2, beta_loc_over_cd2=beta_loc / cd**2)
            cells.append(o)
            P(f"[{fo}] log M_b {lM} k {k}: cd {cd:.0f} v_f {vf:.1f} km/s R_k {xk*rM:.1f} kpc | Phi_max {o['Phi_max']:.4f} S_static {S_tot:+.4f} | "
              f"beta_loc(0.054 dex) {beta_loc:.3e} (delta_max {delta_at_loc:.3f}) strict(1e-3) {beta_strict:.3e} cosmic(c) {o['beta_cos_c']:.1f} | "
              f"H: nodes at beta_loc {n_loc} -> {'PASS' if n_loc == 0 else 'FAIL'}; beta_H {beta_H:.3e} ({beta_H/beta_loc:.1f} x beta_loc) | "
              f"STP1 T3 pairing: {o['T3_stp1_at_253']:.4f} at 253, {o['T3_stp1_at_beta_loc']:.3e} at beta_loc, fails above {hi2:.3e}")
res = dict(lane="RAD1", part="P1 static", criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0],
           KA_S=dict(rows=ka, pass_=bool(ka_ok)), cells=cells, log=LOG, seconds=round(time.time() - T0, 1))
json.dump(res, open(OUT, "w"), indent=1)
P(f"done in {res['seconds']} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
