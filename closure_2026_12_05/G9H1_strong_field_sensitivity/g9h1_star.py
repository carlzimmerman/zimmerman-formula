#!/usr/bin/env python3
"""G9H1 part II and IV: numerical neutron star, KA1 / twin TS / fold / KA3, and the sector sizes.

Criteria: FROZEN_CRITERIA.md (ff06e7db24). Geometric units G = c = 1 inside the TOV solve; physical scale M = 1.4 Msun.
Polytrope p = rho0^Gamma (K_p = 1), e = rho0 + p/(Gamma - 1). Branch G: the metric is GR's (part I), so the moving
star is the boosted static star; the khronon is the unit-rate Hamilton-Jacobi solution, built by tracing timelike
geodesics with speed w at infinity through the star (energy E = 1/sqrt(1 - w^2), the clock frame moving along -z
relative to the star).
KA1 residuals: (i) |Q - 1| along every ray, with Q^2 = e^-nu E^2 - e^-lam p_r^2 - L^2/r^2 on the MATCHED metric;
(ii) |a| along every ray (4th-order differences of the integrated 4-velocity against the Christoffels);
(iii) the mass read from g_tt at the surface against m(R). Twin TS: the interior nu shift with the wrong sign.
Run: caffeinate -i nice -n 17 python3 -I -B g9h1_star.py [--quick]
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
"""
import os, sys, json, time
import numpy as np
from scipy.integrate import solve_ivp, solve_bvp
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
OUT, RES = [], {"lane": "G9H1", "criteria": "ff06e7db24", "part": "II+IV", "checks": {}, "stars": {}}
T0 = time.time()


def say(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, detail):
    RES["checks"][name] = dict(ok=bool(ok), detail=str(detail))
    say(f"{name} {'PASS' if ok else 'FAIL'}  {detail}")


# physical constants (SI)
Gn, c, Msun, pc = 6.67430e-11, 2.99792458e8, 1.98847e30, 3.0856775814913673e16
M_SI = 1.4 * Msun
Mgeo = Gn * M_SI / c ** 2                      # metres
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
Lstar = 25 * pc
muK = 1e9 / (1e6 * pc)                          # per metre
a_bin = 1.7e9                                   # m, PSR J1738+0333 (C8 K7 table via G9P1)


# ------------------------------------------------------------------ TOV
def tov(rho_c, Gam, npts=4000, rtol=1e-12):
    def e_of_p(p):
        rho0 = max(p, 0.0) ** (1.0 / Gam)
        return rho0 + p / (Gam - 1.0)

    def rhs(r, y):
        m, p, nu = y
        if p <= 0:
            return [0.0, 0.0, 0.0]
        e = e_of_p(p)
        dnu = 2.0 * (m + 4 * np.pi * r ** 3 * p) / (r * (r - 2 * m))
        return [4 * np.pi * r ** 2 * e, -(e + p) * dnu / 2.0, dnu]

    pc_ = rho_c ** Gam
    r0 = 1e-8
    e0 = e_of_p(pc_)
    y0 = [4 * np.pi * r0 ** 3 * e0 / 3, pc_, 0.0]
    surf = lambda r, y: y[1] - 1e-14 * pc_
    surf.terminal = True; surf.direction = -1
    sol = solve_ivp(rhs, [r0, 100.0], y0, method="DOP853", rtol=rtol, atol=1e-16 * pc_, events=surf,
                    dense_output=True, max_step=0.5 / np.sqrt(npts))
    R = sol.t_events[0][0]
    M = sol.y_events[0][0][0]
    nuR = sol.y_events[0][0][2]
    return dict(sol=sol, R=R, M=M, nuR=nuR, C=M / R, e_of_p=e_of_p, rho_c=rho_c, Gam=Gam)


def compactness(rho_c, Gam):
    s = tov(rho_c, Gam, npts=400, rtol=1e-9)
    return s["C"], s["M"]


def find_star(Ct, Gam):
    rhos = np.logspace(-3.5, 1.5, 60)
    Cs, Ms = zip(*[compactness(x, Gam) for x in rhos])
    Ms = np.array(Ms); Cs = np.array(Cs)
    imax = int(np.argmax(Ms))                    # stable branch: rho_c below the maximum mass
    Cmax = Cs[imax]
    if Ct > Cmax:
        return None, Cmax
    j = np.where(Cs[:imax + 1] >= Ct)[0][0]
    rc = brentq(lambda x: compactness(x, Gam)[0] - Ct, rhos[j - 1], rhos[j], xtol=1e-14, rtol=1e-13)
    return rc, Cmax


class Metric:
    """Static spherical metric of the star, scaled so that M = 1 (lengths in units of GM/c^2)."""

    def __init__(self, st, twin=False):
        s = st["sol"]; M, R = st["M"], st["R"]
        self.M0, self.R0 = M, R
        self.R = R / M
        shift = np.log(1 - 2 * M / R) - st["nuR"]
        self.shift = -shift if twin else shift
        self.st = st
        rr = np.linspace(1e-8, R, 6001)
        Y = s.sol(rr)
        self.rr = rr / M
        self.m = CubicSpline(self.rr, Y[0] / M)
        self.nu_i = CubicSpline(self.rr, Y[1 - 1 + 2] + self.shift)
        self.p = CubicSpline(self.rr, Y[1] * M ** 2)    # pressure in M = 1 units
        self.dnu_i = self.nu_i.derivative()
        self.dm_i = self.m.derivative()

    def nu(self, r):
        return np.where(r >= self.R, np.log(1 - 2 / np.maximum(r, self.R)), self.nu_i(np.minimum(r, self.R)))

    def mass(self, r):
        return np.where(r >= self.R, 1.0, self.m(np.minimum(r, self.R)))

    def dnu(self, r):     # derivative of the same nu used in Q (interior spline; exterior exact; no surface delta)
        re = np.maximum(r, self.R)
        return np.where(r >= self.R, 2.0 / (re * (re - 2)), self.dnu_i(np.minimum(r, self.R)))

    def lam(self, r):
        return -np.log(1 - 2 * self.mass(r) / r)

    def dlam(self, r):    # derivative of the same lam = -ln(1 - 2 m / r), m from the spline
        m = self.mass(r)
        dm = np.where(r >= self.R, 0.0, self.dm_i(np.minimum(r, self.R)))
        return 2 * (dm * r - m) / (r * (r - 2 * m))

    def edens(self, r):
        p = np.maximum(self.p(np.minimum(r, self.R)), 0) / 1.0
        # back to code units for the EOS, then to M = 1 units
        pc = p / self.M0 ** 2
        return self.st["e_of_p"](pc) * self.M0 ** 2 if np.ndim(pc) == 0 else \
            np.array([self.st["e_of_p"](x) for x in np.atleast_1d(pc)]) * self.M0 ** 2


# ------------------------------------------------------------------ rays
RUN2 = "--run2" in sys.argv          # DEPARTURES D2: tighter ray tolerance; |a| stencils within 1e-3 R of the surface
RTOL, ATOL = (2.3e-14, 1e-16) if RUN2 else (1e-12, 1e-13)
SURF_SKIP = 1e-3 if RUN2 else 0.0
class Seg:
    def __init__(self, sols):
        self.sols = sols


def trace(met, w, b, r_start, rtol=1e-12):
    """Planar timelike geodesic, asymptotic speed w along -z, impact parameter b (M = 1 units).
    State (r, phi, p_r); phi measured from +z. Integrated in three segments (far in, near zone r < 200 R, far out),
    the affine parameter reset at each joint so that the step near the star is resolvable.
    Returns the segments and the first downstream axis crossing radius."""
    E = 1.0 / np.sqrt(1 - w * w)
    L = E * w * b

    def rhs(s, y):
        r, ph, pr = y
        dn, dl = met.dnu(r), met.dlam(r)
        en, el = np.exp(-met.nu(r)), np.exp(-met.lam(r))
        return [el * pr, L / r ** 2, -0.5 * (dn * en * E ** 2 - dl * el * pr ** 2 - 2 * L ** 2 / r ** 3)]

    r0 = r_start
    ph0 = np.arcsin(min(b / r0, 1.0))
    pr2 = np.exp(met.lam(r0)) * (np.exp(-met.nu(r0)) * E ** 2 - 1 - L ** 2 / r0 ** 2)
    y = [r0, ph0, -np.sqrt(max(pr2, 0))]
    rnear = 200 * met.R

    def cross(s, y):
        return np.sin(y[1]) if y[1] > 2.0 else 1.0
    cross.direction = 0
    ev_in = lambda s, y: y[0] - rnear; ev_in.terminal = True; ev_in.direction = -1
    ev_out = lambda s, y: y[0] - rnear; ev_out.terminal = True; ev_out.direction = 1
    ev_end = lambda s, y: y[0] - 1.0001 * r0; ev_end.terminal = True; ev_end.direction = 1
    sols, xc = [], None
    plan = [[ev_in, ev_end], [ev_out], [ev_end]] if r0 > rnear else [[ev_end]]
    for evs in plan:
        rr = max(y[0], 1.0)
        smax = 50 * r0 / max(w, 1e-3)
        sol = solve_ivp(rhs, [0, smax], y, method="DOP853", rtol=RTOL, atol=ATOL * rr, events=[cross] + evs,
                        dense_output=True)
        sols.append(sol)
        if xc is None and len(sol.t_events[0]):
            xc = float(sol.sol(sol.t_events[0][0])[0])
        y = list(sol.y[:, -1])
        if sol.status != 1:
            break
        if any(len(sol.t_events[k]) for k in range(1, len(evs) + 1) if evs[k - 1] is ev_end):
            break
    sg_ = Seg(sols); sg_.rhs = rhs
    return sg_, E, L, xc


def ka1_residuals(met, seg, E, L, nsamp=30):
    qmax, arel, amax = 0.0, 0.0, 0.0
    for sol in seg.sols:
        if sol.status < 0:
            return float("inf"), float("inf"), float("inf")
        r, ph, pr = sol.y
        Q2 = np.exp(-met.nu(r)) * E ** 2 - np.exp(-met.lam(r)) * pr ** 2 - L ** 2 / r ** 2
        qmax = max(qmax, float(np.max(np.abs(np.sqrt(np.abs(Q2)) - 1))))
        s = sol.t[1:-1]
        if len(s) > nsamp:
            s = s[:: max(1, len(s) // nsamp)]
        Y = sol.sol(s)
        r = Y[0]; pr = Y[2]
        uabs = np.sqrt((np.exp(-met.lam(r)) * pr) ** 2 + (L / r) ** 2) + 1e-30
        h = 1e-5 * r / uabs
        ok = (s - 2 * h > sol.t[0]) & (s + 2 * h < sol.t[-1])
        s, h, r, pr = s[ok], h[ok], r[ok], pr[ok]
        # a stencil that straddles the surface (where lam' and nu'' jump) is not a smooth-difference point: skip it
        rlo, rhi = sol.sol(s - 2 * h)[0], sol.sol(s + 2 * h)[0]
        sm = (np.sign(rlo - met.R) == np.sign(r - met.R)) & (np.sign(rhi - met.R) == np.sign(r - met.R))
        sm &= (np.abs(rlo / met.R - 1) > SURF_SKIP) & (np.abs(rhi / met.R - 1) > SURF_SKIP) & (np.abs(r / met.R - 1) > SURF_SKIP)
        s, h, r, pr = s[sm], h[sm], r[sm], pr[sm]
        if len(s) == 0:
            continue

        # u^r at s +- h, s +- 2h from fresh short integrations started at the state y(s) (not the interpolant),
        # rtol 1e-13, so the 4th-order difference is limited by truncation (h^4) and not by dense-output noise
        rhs = seg.rhs
        dur = np.empty(len(s))
        for i, (si, hi) in enumerate(zip(s, h)):
            y0 = sol.sol(si)
            vals = {}
            for sg in (+1, -1):
                ss = sol_short = solve_ivp(rhs, [0, sg * 2 * hi], y0, method="DOP853", rtol=1e-13, atol=1e-15 * max(y0[0], 1),
                                           t_eval=[sg * hi, sg * 2 * hi])
                for tt, yy in zip(ss.t, ss.y.T):
                    vals[round(tt / hi)] = np.exp(-met.lam(yy[0])) * yy[2]
            dur[i] = (-vals[2] + 8 * vals[1] - 8 * vals[-1] + vals[-2]) / (12 * hi)
        ut = E * np.exp(-met.nu(r)); u_r = np.exp(-met.lam(r)) * pr; uph = L / r ** 2
        ar = dur + np.exp(met.nu(r) - met.lam(r)) * met.dnu(r) / 2 * ut ** 2 + met.dlam(r) / 2 * u_r ** 2 \
            - r * np.exp(-met.lam(r)) * uph ** 2
        arel = max(arel, float(np.max(np.abs(ar) * r ** 2)))
        amax = max(amax, float(np.max(np.abs(ar))))
    return qmax, arel, amax


# ------------------------------------------------------------------ main
quick = "--quick" in sys.argv
targets = [0.10, 0.15, 0.20, 0.25]
speeds = {"369km/s": 369e3 / c, "0.01c": 0.01, "0.05c": 0.05}
ka1_all, tw_all, fold_rows = [], [], []
for Gam in (2.0, 3.0):
    for Ct in targets:
        tag = f"Gamma{Gam:g}_C{Ct:.2f}"
        rc, Cmax = find_star(Ct, Gam)
        if rc is None:
            say(f"[{tag}] UNREACHABLE: stable-branch maximum compactness {Cmax:.4f}")
            RES["stars"][tag] = dict(unreachable=True, Cmax=Cmax)
            continue
        st = tov(rc, Gam)
        met = Metric(st)
        Rm = met.R * Mgeo
        # (iii) mass from g_tt at the surface vs m(R)
        M_nu = met.R * (1 - np.exp(float(met.nu_i(met.R)))) / 2
        row = dict(rho_c=rc, C=st["C"], R_km=Rm / 1e3, M_nu_minus_1=M_nu - 1)
        say(f"[{tag}] rho_c={rc:.6g} C={st['C']:.6f} R={Rm/1e3:.3f} km  M(g_tt)/M - 1 = {M_nu-1:.2e}")
        # KA3: TOV at two resolutions
        st2 = tov(rc, Gam, npts=16000, rtol=1e-13)
        row["KA3_dM"] = abs(st2["M"] / st["M"] - 1); row["KA3_dR"] = abs(st2["R"] / st["R"] - 1)
        metT = Metric(st, twin=True)
        M_nuT = metT.R * (1 - np.exp(float(metT.nu_i(metT.R)))) / 2
        row["twin_M_nu_minus_1"] = M_nuT - 1
        bl = [1e-3, 1e-2, 0.1, 0.3, 0.6, 1.0] if quick else [1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 3.0]
        for wn, w in speeds.items():
            RA = 2.0 / w ** 2                            # accretion radius, M = 1 units
            rstart = 100 * RA
            res_q, res_a, res_tq, xcs = [], [], [], []
            for bb in bl:
                b = bb * met.R * np.sqrt(1 + 2 / (met.R * w * w))   # in units of the capture impact parameter
                sol, E, L, xc = trace(met, w, b, rstart)
                q1, a1, _ = ka1_residuals(met, sol, E, L)
                res_q.append(q1); res_a.append(a1); xcs.append(xc)
                solT, ET, LT, _ = trace(metT, w, b, rstart)
                qT, aT, _ = ka1_residuals(metT, solT, ET, LT)
                res_tq.append(qT)
            # KA3 outer radius: 1000 R_A for the smallest and the middle impact parameter
            ka3 = []
            for bb in (bl[0], bl[len(bl) // 2]):
                b = bb * met.R * np.sqrt(1 + 2 / (met.R * w * w))
                _, _, _, x1 = trace(met, w, b, 100 * RA)
                _, _, _, x2 = trace(met, w, b, 1000 * RA)
                ka3.append(abs(x2 / x1 - 1) if (x1 and x2) else None)
            fold = min([x for x in xcs if x is not None], default=None)
            fr = dict(star=tag, w=wn, b_over_bcap=bl, r_cross_over_R=[(x / met.R if x else None) for x in xcs],
                      fold_over_R=(fold / met.R if fold else None), maxQm1=max(res_q), max_a_rel=max(res_a),
                      twin_maxQm1=max(res_tq), KA3_fold_outer=ka3)
            fold_rows.append(fr)
            say(f"   w={wn:8s} R_A/R={RA/met.R:.3g}  fold r/R={fr['fold_over_R']}  max|Q-1|={max(res_q):.2e}  "
                f"max|a|/(M/r^2)={max(res_a):.2e}  twin max|Q-1|={max(res_tq):.2e}  KA3 outer={ka3}")
            say(f"      axis-crossing r/R by b/b_cap: " + ", ".join(
                f"{bb:g}:{(x / met.R if x else float('nan')):.3g}" for bb, x in zip(bl, xcs)))
        RES["stars"][tag] = row
        # sector sizes at this star, both footings
        g_surf = Gn * M_SI / Rm ** 2 / np.sqrt(1 - 2 * st["C"])
        sec = {}
        for fo, a0 in FOOT.items():
            q_hh = Gn * M_SI / Lstar ** 2
            rhoDE_mass = 4 * a0 ** 2 / (Gn * c ** 2) * c ** 2 / c ** 2   # rho_DE from a0 = (1/2) c sqrt(G rho_DE)
            rhoDE = 4 * a0 ** 2 / (Gn * c ** 2)
            # Pi / b at the surface for an unscreened saturated P: K|P| -> a0, Pi ~ 2|P|/r, b = rho_DE (c = 1 units)
            a0g = a0 / c ** 2
            Pi_over_b = (2 * a0g / (4 * np.pi * (Gn / c ** 2) * Rm)) / (4 * a0g ** 2 / (Gn / c ** 2))
            sec[fo] = dict(a0_over_g=a0 / g_surf, a0R_over_c2=a0 * Rm / c ** 2, R_over_Lstar_sq=(Rm / Lstar) ** 2,
                           q_hedgehog_ms2=q_hh, q_over_a0=q_hh / a0, q_over_g=q_hh / g_surf,
                           Psector_fraction_H=q_hh * Rm / c ** 2, muK_R_sq=(muK * Rm) ** 2,
                           muK_abin_sq=(muK * a_bin) ** 2, Pi_over_b_unscreened=Pi_over_b,
                           rhoDE_kgm3=rhoDE)
        RES["stars"][tag]["sectors"] = sec
        say("   sectors canonical: " + ", ".join(f"{k}={v:.3g}" for k, v in sec["canonical"].items()))
        say("   sectors alt:       " + ", ".join(f"{k}={v:.3g}" for k, v in sec["alt"].items()))
        ka1_all.append(row)
RES["folds"] = fold_rows

# ------------------------------------------------------------------ branch H: static screened hedgehog, one star
# Linear screened P equation (q = K|P| << a0, so K W' -> q), flat divergence on the TOV g(r), r << L*:
#   q' = Pi - 2 q/r + g q ;  Pi' = -2 g / M - g Pi   (q, Pi in units of G M / L*^2 and G M / L*^2 per length)
# (the 2 q / L*^2 term is dropped: relative size (r / L*)^2). Regular centre, Pi r -> 2 at the outer edge.
tagH = "Gamma2_C0.15"
rc, _ = find_star(0.15, 2.0)
stH = tov(rc, 2.0); metH = Metric(stH)
Rr = metH.R
gfun = lambda r: metH.dnu(r) / 2
rmin, rmax = 1e-4 * Rr, 1e3 * Rr


def fbvp(r, y):
    q, Pi = y
    g = gfun(r)
    return np.vstack([Pi - 2 * q / r + g * q, -2 * g - g * Pi])


def bc(ya, yb):
    return np.array([ya[0], yb[1] * rmax - 2.0 * np.exp(0)])


rg = np.geomspace(rmin, rmax, 4000)
y0 = np.vstack([np.minimum(rg / Rr, 1.0), 2 / np.maximum(rg, Rr)])
bv = solve_bvp(fbvp, bc, rg, y0, tol=1e-8, max_nodes=200000)
qR = float(bv.sol(Rr)[0]); q10 = float(bv.sol(10 * Rr)[0]); q100 = float(bv.sol(100 * Rr)[0])
RES["branchH"] = dict(status=int(bv.status), q_R_over_est=qR, q_10R_over_est=q10, q_100R_over_est=q100)
check("H_static_estimate_factor2", bv.status == 0 and 0.5 <= q100 <= 2.0,
      f"solve_bvp status {bv.status}; q / (G M / L*^2) at R, 10 R, 100 R = {qR:.4f}, {q10:.4f}, {q100:.4f}")

# ------------------------------------------------------------------ graded checks
reach = [r for r in ka1_all]
check("KA1_mass", all(abs(r["M_nu_minus_1"]) < 1e-8 for r in reach),
      f"max |M(g_tt)/m(R) - 1| = {max(abs(r['M_nu_minus_1']) for r in reach):.2e}")
check("KA1_Q", all(f["maxQm1"] < 1e-8 for f in fold_rows), f"max |Q - 1| = {max(f['maxQm1'] for f in fold_rows):.2e}")
check("KA1_a", all(f["max_a_rel"] < 1e-8 for f in fold_rows),
      f"max |a| / (GM/r^2) = {max(f['max_a_rel'] for f in fold_rows):.2e}")
check("TS_bites", all(abs(r["twin_M_nu_minus_1"]) > 1e-3 for r in reach) and all(f["twin_maxQm1"] > 1e-3 for f in fold_rows),
      f"twin min |M(g_tt)/m(R) - 1| = {min(abs(r['twin_M_nu_minus_1']) for r in reach):.2e}; "
      f"twin min max|Q - 1| = {min(f['twin_maxQm1'] for f in fold_rows):.2e}")
check("KA3_TOV", all(r["KA3_dM"] < 1e-6 and r["KA3_dR"] < 1e-6 for r in reach),
      f"max dM {max(r['KA3_dM'] for r in reach):.1e}, max dR {max(r['KA3_dR'] for r in reach):.1e}")
k3 = [x for f in fold_rows for x in f["KA3_fold_outer"] if x is not None]
check("KA3_fold_outer", len(k3) > 0 and max(k3) < 0.05, f"max relative change of the axis-crossing radius 100 -> 1000 R_A: {max(k3) if k3 else None}")
say(f"total {time.time() - T0:.0f} s")
n_ok = sum(1 for cc in RES["checks"].values() if cc["ok"])
say(f"{n_ok}/{len(RES['checks'])} checks pass")
sfx = "_quick" if quick else ("_run2" if RUN2 else "")
with open(os.path.join(HERE, f"g9h1_star{sfx}.json"), "w") as fh:
    json.dump(RES, fh, indent=1, default=str)
with open(os.path.join(HERE, f"g9h1_star{sfx}.out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")
