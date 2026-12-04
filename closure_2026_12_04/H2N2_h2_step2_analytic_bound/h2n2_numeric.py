#!/usr/bin/env python3
"""H2N2 route (ii), numerical. Criteria FROZEN_CRITERIA.md (87be9cbf08), sections 3-5.

Stages (per-case JSON checkpoints in ckpt/, a killed run resumes):
  calib            K1 (H2N1's stored nd 20 / 24 V_min and A_min on B4 / B5) and K2 (toy with a known spectrum)
  twins <foot>     TW-S (Theta -> -f'' on B4 lo) and TW-N (noscreen B3), incl. H2N1's run_case redirected here
  run <foot>       graded ladder nd 24/48/96/192, B3/B4/B5, lo/hi, l 0..8, dps 50 and 60; bounds c, c(R), c9
  bounds           c, c(R), c9 per background and footing (analytic bound values; no eigenvalue)
  grade            lines N1-N4, words input (writes h2n2_grade.json / .out)
Record code used read-only: closure_2026_12_04/H2N1_h2_nonradial_pi6_at_p9/h2n1_numeric.py (imported; commit
008bb4a603): domain_profiles(), grid_r(), tridiag() (V3X's, copied there from v3x_w4c_health.py ee4210e959),
theta_of_q(), run_case(), spectrum_theta(). H2N1's module-level checkpoint folder CK is REDIRECTED to this lane's ckpt/
before any call, so nothing is written into H2N1's folder; its background arrays were copied here (bg_copies_sha256.txt).
Units: B3 r_M, gamma = Lam^2/2; B4 / B5 L*, gamma = 1/2; K = 1 (as H2N1).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, json, math, time, signal
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import warnings
warnings.filterwarnings("ignore")
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
CK = os.path.join(HERE, "ckpt"); os.makedirs(CK, exist_ok=True)
H2N1DIR = os.path.join(ROOT, "closure_2026_12_04", "H2N1_h2_nonradial_pi6_at_p9")
sys.path.insert(0, H2N1DIR)
import h2n1_numeric as H                                                     # noqa: E402
H.CK = CK                                                                    # redirect every H2N1 checkpoint write
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))

FOOTS = ("canonical", "alt")
BGS = {"B3": ("lo", "hi"), "B4": ("lo", "hi"), "B5": ("lo", "hi")}
RUNGS = (24, 48, 96, 192)
LS = tuple(range(9))
DOMAIN = {"B4": (1e-2, 1e4), "B5": (1.0, 1e6)}


def jload(p): return json.load(open(p))


def jsave(p, o):
    tmp = p + ".tmp"; json.dump(o, open(tmp, "w"), indent=1); os.replace(tmp, p)


# ============================================================================================= discrete operators
class Case:
    """H2N1's discrete V_l = (M - 1) L-hat^-1 + diag(g) and A-hat_l, in Vol-symmetrised form, at working precision.
    L-hat, A-hat: symmetric tridiagonal (diagonal d, off-diagonal e). Pentadiagonal congruence (D6):
      L (V - s W) L = (M - 1) L + L diag(g - s w) L,  W = I (plain L2) or W = diag(g) (weighted)."""

    def __init__(self, rf, rc, rho_f, rho_c, g, M, l, dps):
        self.dps = dps
        with mp.workdps(dps):
            rf = [mp.mpf(float(v)) for v in rf]; rc = [mp.mpf(float(v)) for v in rc]
            n = len(rc); self.n = n
            Vol = [(rf[i + 1] ** 3 - rf[i] ** 3) / 3 for i in range(n)]
            sq = [mp.sqrt(v) for v in Vol]
            dL, eL = H.tridiag(rf, rc, [mp.mpf(1)] * (n + 1), [mp.mpf(1)] * n, l, "neumann")
            dA, eA = H.tridiag(rf, rc, [mp.mpf(float(v)) for v in rho_f], [mp.mpf(float(v)) for v in rho_c], l, "neumann")
            self.Ld = [dL[i] / Vol[i] for i in range(n)]; self.Le = [eL[i] / (sq[i] * sq[i + 1]) for i in range(n - 1)]
            self.Ad = [dA[i] / Vol[i] for i in range(n)]; self.Ae = [eA[i] / (sq[i] * sq[i + 1]) for i in range(n - 1)]
            self.g = [mp.mpf(float(v)) for v in g]
            self.m = mp.mpf(float(M)) - 1
            self.gmin = min(self.g)

    def _bands(self, gv):
        """bands of m L + L diag(gv) L: (diag, super1, super2)."""
        d, e, n, m = self.Ld, self.Le, self.n, self.m
        z = mp.mpf(0)
        b0 = [m * d[i] + d[i] ** 2 * gv[i] + (e[i - 1] ** 2 * gv[i - 1] if i > 0 else z) + (e[i] ** 2 * gv[i + 1] if i < n - 1 else z)
              for i in range(n)]
        b1 = [m * e[i] + e[i] * (d[i] * gv[i] + d[i + 1] * gv[i + 1]) for i in range(n - 1)]
        b2 = [e[i] * e[i + 1] * gv[i + 1] for i in range(n - 2)]
        return b0, b1, b2

    def count_V(self, s, weighted):
        """number of eigenvalues of V (weighted: of the pencil (V, diag g)) below s: negative pivots of banded LDL^T."""
        with mp.workdps(self.dps):
            s = mp.mpf(s)
            gv = [gi * (1 - s) for gi in self.g] if weighted else [gi - s for gi in self.g]
            # the congruence is L (V - s W) L; the m L term is unchanged by s
            b0, b1, b2 = self._bands(gv)
            n = self.n
            D = [mp.mpf(0)] * n; l1 = [mp.mpf(0)] * n; l2 = [mp.mpf(0)] * n   # l1[i] = L[i+1,i], l2[i] = L[i+2,i]
            neg = 0
            tiny = mp.mpf(10) ** (-(self.dps - 5))
            for i in range(n):
                Di = b0[i]
                if i >= 1: Di -= l1[i - 1] ** 2 * D[i - 1]
                if i >= 2: Di -= l2[i - 2] ** 2 * D[i - 2]
                if Di == 0: Di = tiny * (abs(b0[i]) + 1)
                D[i] = Di
                if Di < 0: neg += 1
                if i + 1 < n:
                    a = b1[i]
                    if i >= 1: a -= l2[i - 1] * l1[i - 1] * D[i - 1]
                    l1[i] = a / Di
                if i + 2 < n:
                    l2[i] = b2[i] / Di
            return neg

    def count_A(self, s):
        with mp.workdps(self.dps):
            s = mp.mpf(s); neg = 0; q = None
            tiny = mp.mpf(10) ** (-(self.dps - 5))
            for i in range(self.n):
                q = self.Ad[i] - s - ((self.Ae[i - 1] ** 2 / q) if i > 0 else 0)
                if q == 0: q = tiny * (abs(self.Ad[i]) + 1)
                if q < 0: neg += 1
            return neg

    def bisect(self, cnt, lo, hi, rel=1e-13, geometric=True):
        """cnt(lo) == 0, cnt(hi) >= 1 assumed checked by the caller; returns the bracket midpoint."""
        with mp.workdps(self.dps):
            lo, hi = mp.mpf(lo), mp.mpf(hi)
            while abs(hi - lo) > rel * max(abs(lo), abs(hi)):
                mid = mp.sqrt(lo * hi) if (geometric and lo > 0) else (lo + hi) / 2
                if cnt(mid) >= 1: hi = mid
                else: lo = mid
            return (lo + hi) / 2

    def edge_rayleigh(self):
        """D7 on the grid: Rayleigh quotient of V at the unit vector of the outermost cell: m (L^-1)_nn + g_n."""
        with mp.workdps(self.dps):
            n = self.n; d, e = self.Ld, self.Le
            # (L^-1)_nn by a forward Thomas sweep: the last pivot
            piv = d[0]
            for i in range(1, n):
                piv = d[i] - e[i - 1] ** 2 / piv
            return self.m / piv + self.g[-1], self.m / piv, self.g[-1]


def lam_min(C, which, est, lo_floor):
    """smallest eigenvalue by bisection on inertia. which 'w' (pencil), '2' (L2), 'A' (A-hat). est = float estimate
    (may be None). lo_floor: a value with count 0 to be verified (N1), or None."""
    cnt = (lambda s: C.count_V(s, True)) if which == "w" else (lambda s: C.count_V(s, False)) if which == "2" else C.count_A
    info = {}
    if lo_floor is not None:
        info["count_at_floor"] = cnt(lo_floor)
    lo = hi = None
    if est is not None and est > 0:
        a, b = est * (1 - 1e-4), est * (1 + 1e-4)
        if (lo_floor is None or a > lo_floor) and cnt(a) == 0 and cnt(b) >= 1:
            lo, hi = a, b
    if lo is None:                                     # wide bracket, geometric
        hi = est * 2 if (est and est > 0) else 1.0
        k = 0
        while cnt(hi) == 0:
            hi *= 4; k += 1
            if k > 200: raise RuntimeError("no upper bracket")
        lo = hi / 2
        k = 0
        while cnt(lo) >= 1:
            lo /= 4; k += 1
            if k > 400: raise RuntimeError("no lower bracket")
        info["wide"] = True
    v = C.bisect(cnt, lo, hi)
    return v, info


def float_estimates(rf, rc, rho_f, rho_c, g, M, l):
    """float64 estimates (bracket seeds only; every graded number is the mpmath bisection)."""
    try:
        n = len(rc)
        Vol = (rf[1:] ** 3 - rf[:-1] ** 3) / 3
        def tri(af, ac):
            d = np.zeros(n); e = np.zeros(n - 1)
            for k in range(1, n):
                c = af[k] * rf[k] ** 2 / (rc[k] - rc[k - 1]); d[k - 1] += c; d[k] += c; e[k - 1] -= c
            d[n - 1] += af[n] * rf[n] ** 2 / (rf[n] - rc[n - 1])
            d += ac * l * (l + 1) * (rf[1:] - rf[:-1])
            sq = np.sqrt(Vol)
            return np.diag(d / Vol) + np.diag(e / (sq[:-1] * sq[1:]), 1) + np.diag(e / (sq[:-1] * sq[1:]), -1)
        Lh = tri(np.ones(n + 1), np.ones(n))
        V = (M - 1) * np.linalg.inv(Lh) + np.diag(g); V = (V + V.T) / 2
        e2 = float(np.linalg.eigvalsh(V)[0])
        if np.all(g > 0):
            s = 1 / np.sqrt(g); ew = float(np.linalg.eigvalsh(s[:, None] * V * s[None, :])[0])
        else:
            ew = None
        return e2, ew
    except Exception:
        return None, None


def aitken(x1, x2, x3):
    d1, d2 = x2 - x1, x3 - x2
    if abs(d2) <= 1e-12 * abs(x3):
        return x3, "converged"
    if d1 == 0 or not (0 < d2 / d1 < 1):
        return None, "not extrapolable"
    return x3 - d2 * d2 / (d2 - d1), "aitken"


# ============================================================================================= one graded case
def one_case(foot, bg, nd, l, br, dps, theta_sign=1.0, noscreen=False, tag=""):
    key = f"{foot}|{bg}|nd{nd}|l{l}|{br}|dps{dps}{'|negtheta' if theta_sign < 0 else ''}{'|noscreen' if noscreen else ''}{tag}"
    p = os.path.join(CK, "h2n2_" + key.replace("|", "_") + ".json")
    if os.path.exists(p):
        return jload(p)
    t1 = time.time()
    rf, rc, rho_f, rho_c, g, M, mu2, info = H.domain_profiles(foot, bg, nd, br, noscreen=noscreen, theta_sign=theta_sign)
    C = Case(rf, rc, rho_f, rho_c, g, M, l, dps)
    e2, ew = float_estimates(rf, rc, rho_f, rho_c, g, M, l)
    o = dict(key=key, n=C.n, M=float(M), gmin=float(min(g)), gmax=float(max(g)), **info)
    with mp.workdps(dps):
        if theta_sign > 0 and not noscreen:
            vw, iw = lam_min(C, "w", ew, mp.mpf(1) - mp.mpf("1e-12"))
            v2, i2 = lam_min(C, "2", e2, C.gmin * (1 - mp.mpf("1e-12")))
            o.update(lam_w=mp.nstr(vw, dps - 2), lam_w_floor_count=iw["count_at_floor"],
                     lam_2=mp.nstr(v2, dps - 2), lam_2_floor_count=i2["count_at_floor"], wide=bool(iw.get("wide") or i2.get("wide")))
            er, part_m, gn = C.edge_rayleigh()
            o.update(edge_rayleigh=mp.nstr(er, 20), edge_m_part=mp.nstr(part_m, 20), edge_g=mp.nstr(gn, 20))
        else:
            # twins: lambda_2 may be <= 0; V >= min(g) always (m L^-1 >= 0), so the floor is min(g) - |min g| 1e-12
            fl = C.gmin - abs(C.gmin) * mp.mpf("1e-12") - mp.mpf("1e-300")
            c_fl = C.count_V(fl, False)
            c0 = C.count_V(mp.mpf(0), False)
            if c0 >= 1:
                v2 = C.bisect(lambda s: C.count_V(s, False), fl, mp.mpf(0), geometric=False)
            else:
                v2, _ = lam_min(C, "2", e2, None)
            o.update(lam_2=mp.nstr(v2, dps - 2), count_V_below_0=c0, count_at_min_g=c_fl)
        cA0 = C.count_A(0)
        o["count_A_below_0"] = cA0
        if cA0 == 0:
            vA, iA = lam_min(C, "A", None, None)
            o["lam_A"] = mp.nstr(vA, dps - 2)
        else:
            o["lam_A"] = None
    o["seconds"] = round(time.time() - t1, 1)
    jsave(p, o)
    print(key, o["seconds"], "s  lam_w", str(o.get("lam_w", "-"))[:14], "lam_2", str(o.get("lam_2"))[:14],
          "lam_A", str(o.get("lam_A"))[:14], flush=True)
    return o


# ============================================================================================= analytic bound values
def bound_values(foot):
    """c = gamma inf Theta on the graded domain (dense evaluation of H2N1's interpolation), c(R), c9 (P9 info)."""
    out = {}
    for bg in ("B4", "B5"):
        S = H.bg_lsb1(foot, bg, 1000)
        sm, Zm, Zb = S["smid"], S["Zm"], float(S["Zb"])
        slo, shi = DOMAIN[bg]
        sel = (sm >= slo / 2) & (sm <= shi * 2)
        def theta_at(r):
            z = H.interp_rho(sm[sel], Zm[sel], np.atleast_1d(r))
            return H.theta_of_q(z / Zb), z / Zb
        rr = np.unique(np.concatenate([np.geomspace(slo, shi, 200001), sm[(sm >= slo) & (sm <= shi)], [slo, shi]]))
        th, q = theta_at(rr)
        i = int(np.argmin(th))
        mu2 = (H.MU_K * float(S["Lpc"]) * H.PC) ** 2
        g = 0.5 * th
        out[bg] = dict(c=float(g[i]), r_at=float(rr[i]), q_at=float(q[i]), theta_at=float(th[i]), gamma=0.5,
                       edge_is_outer=bool(abs(rr[i] / shi - 1) < 1e-12), q_outer=float(q[-1]),
                       c9=float((g / (1 + g * mu2)).min()), c9_r_at=float(rr[int(np.argmin(g / (1 + g * mu2)))]), mu2=mu2)
        # c(R): the bound on [slo, R] for several outer radii within the solved range
        cR = {}
        sm_all = sm
        for R in ((1e3, 3e3, 1e4, 3e4) if bg == "B4" else (1e5, 3e5, 1e6, 3e6, 1e7)):
            if R > sm_all.max(): continue
            sel2 = (sm >= slo / 2) & (sm <= R * 2)
            z = H.interp_rho(sm[sel2], Zm[sel2], np.geomspace(slo, R, 100001))
            t = H.theta_of_q(z / Zb)
            cR[f"{R:g}"] = dict(c=float(0.5 * t.min()), q_R=float(z[-1] / Zb))
        out[bg]["c_of_R"] = cR
    B = H.bg_B3(foot); gam3 = float(B["Lam"]) ** 2 / 2; b3 = H.b_B3(foot)
    dom = B["r"] <= float(B["Lam"]) * (1 + 1e-12)
    q3 = (B["rho"][dom] + float(B["rgal_lo"])) / b3
    mu3sq = (H.MU_K * float(B["rM"])) ** 2
    th3 = H.theta_of_q(q3)
    out["B3"] = dict(c=float(gam3 * th3.min()), gamma=gam3, q_min=float(q3.min()), theta_min=float(th3.min()),
                     c9=float((gam3 * th3 / (1 + gam3 * th3 * mu3sq)).min()), mu2=mu3sq)
    out["B2"] = dict(c=0.5 * float(H.theta_of_q(np.array([2.0]))[0]), note="symbol: V(xi) = G + 1/qH - K/k^2 >= G, q = 2")
    out["B1"] = dict(c=0.0, note="Minkowski: Theta = 0, M = 1, V = 0 identically (degenerate, not graded)")
    return out


# ============================================================================================= stages
def stage_calib():
    res = {"K1": {}, "K2": {}}
    # K1: H2N1's stored nd 20 / 24 V_min, A_min on B4 / B5 (dps 30 there); this lane at dps 50
    for foot in FOOTS:
        worst_V = worst_A = 0.0; rows = []
        for bg in ("B4", "B5"):
            for nd in (20, 24):
                for l in LS:
                    for br in ("lo", "hi"):
                        if STOP["flag"]: sys.exit(3)
                        ref = jload(os.path.join(H2N1DIR, "ckpt", f"spec_{foot}_{bg}_nd{nd}_l{l}_{br}_dps30.json"))
                        o = one_case(foot, bg, nd, l, br, 50)
                        dV = abs(float(mp.mpf(o["lam_2"]) / mp.mpf(ref["V_min"]) - 1))
                        dA = abs(float(mp.mpf(o["lam_A"]) / mp.mpf(ref["A_min"]) - 1))
                        worst_V = max(worst_V, dV); worst_A = max(worst_A, dA)
                        rows.append(dict(case=f"{bg} nd{nd} l{l} {br}", V_lane=o["lam_2"][:22], V_h2n1=ref["V_min"], relV=dV,
                                         A_lane=o["lam_A"][:22], A_h2n1=ref["A_min"], relA=dA))
        res["K1"][foot] = dict(max_rel_V=worst_V, max_rel_A=worst_A, PASS=bool(worst_V <= 1e-6 and worst_A <= 1e-6), rows=rows)
        print("K1", foot, worst_V, worst_A, flush=True)
    # K2: toy, known infima 0.5 (L2) and 1 (weighted)
    def toy(nd, r_in, r_out, mm, Dfun, l=1, dps=50):
        rf, rc = H.grid_r(r_in, r_out, nd)
        g = Dfun(rc)
        C = Case(rf, rc, np.ones(len(rf)), np.ones(len(rc)), g, 1 + mm, l, dps)
        e2, ew = float_estimates(rf, rc, np.ones(len(rf)), np.ones(len(rc)), g, 1 + mm, l)
        vw, _ = lam_min(C, "w", ew, mp.mpf(1) - mp.mpf("1e-12"))
        v2, _ = lam_min(C, "2", e2, C.gmin * (1 - mp.mpf("1e-12")))
        return float(vw), float(v2)
    for name, (r_in, r_out, mm, Dfun, inf2) in {
            "K2": (0.1, 1.0, 10.0, lambda r: 0.5 * (2 - r), 0.5),
            "K2c_info": (0.1, 1000.0, 1e-6, lambda r: 0.5 * (0.1 / r) ** 8, 0.5 * (0.1 / 1000.0) ** 8)}.items():
        ws, l2s = [], []
        for nd in RUNGS:
            vw, v2 = toy(nd, r_in, r_out, mm, Dfun); ws.append(vw); l2s.append(v2)
            print(name, nd, vw, v2, flush=True)
        Ea_w, _ = aitken(*ws[:3]); Eb_w, mw = aitken(*ws[1:])
        Ea_2, _ = aitken(*l2s[:3]); Eb_2, m2 = aitken(*l2s[1:])
        r = dict(rungs=list(RUNGS), lam_w=ws, lam_2=l2s, Ea_w=Ea_w, Eb_w=Eb_w, Ea_2=Ea_2, Eb_2=Eb_2, known_inf_w=1.0,
                 known_inf_2=inf2,
                 relerr_w=(abs(Eb_w - 1.0) if Eb_w is not None else None),
                 relerr_2=(abs(Eb_2 / inf2 - 1) if Eb_2 is not None else None))
        if name == "K2":
            r["PASS"] = bool(r["relerr_w"] is not None and r["relerr_w"] <= 0.01 and r["relerr_2"] is not None and r["relerr_2"] <= 0.01)
        res["K2"][name] = r
    jsave(os.path.join(HERE, "h2n2_calib.json"), res)
    print(json.dumps({k: {kk: (vv if kk != "rows" else "...") for kk, vv in v.items()} for k, v in res["K1"].items()}, indent=1))
    print(json.dumps(res["K2"], indent=1))


def stage_twins(foot):
    res = {}
    # TW-S: Theta -> -f'' on B4 lo, l 1..8, rungs 24..192 (this lane's lambda_2), dps 50
    rows = []
    for nd in RUNGS:
        for l in range(1, 9):
            if STOP["flag"]: sys.exit(3)
            o = one_case(foot, "B4", nd, l, "lo", 50, theta_sign=-1.0)
            rows.append(dict(nd=nd, l=l, lam_2=o["lam_2"][:20], count_V_below_0=o["count_V_below_0"]))
    res["TW_S_lane"] = dict(rows=rows, all_negative=all(float(r["lam_2"]) < 0 for r in rows),
                            hypothesis_G_ge_c_violated=True)
    # TW-S (c): H2N1's run_case redirected (writes into this lane's ckpt), nd 24, l 1..8, lo, dps 30
    w = []
    for l in range(1, 9):
        if STOP["flag"]: sys.exit(3)
        o = H.run_case(foot, "B4", 24, l, "lo", theta_sign=-1.0, p9=False)
        w.append(float(o["omega2_min"]))
    ref = {"canonical": -865.8910530507462, "alt": -643.370898425635}[foot]
    res["TW_S_h2n1"] = dict(min_omega2=min(w), ref=ref, rel=abs(min(w) / ref - 1), PASS=bool(abs(min(w) / ref - 1) <= 1e-6))
    # TW-N: noscreen B3 via H2N1's run_case (nd 16, l 0..4, lo / hi), and this lane's flags
    w = []; cA = []
    for l in range(5):
        for br in ("lo", "hi"):
            if STOP["flag"]: sys.exit(3)
            o = H.run_case(foot, "B3", 16, l, br, noscreen=True, p9=False)
            if "omega2_min" in o: w.append(float(o["omega2_min"]))
            ol = one_case(foot, "B3", 16, l, br, 50, noscreen=True)
            cA.append(ol["count_A_below_0"])
    ref = {"canonical": -0.14744782, "alt": -0.059234171}[foot]
    res["TW_N"] = dict(min_omega2=min(w), ref=ref, rel=abs(min(w) / ref - 1), PASS=bool(abs(min(w) / ref - 1) <= 1e-6),
                       gamma_L=0.0, c=0.0, lam_A_negative_cases=sum(1 for c in cA if c >= 1), n_cases=len(cA))
    jsave(os.path.join(HERE, f"h2n2_twins_{foot}.json"), res)
    print(json.dumps(res, indent=1))


def stage_run(foot):
    jsave(os.path.join(HERE, f"h2n2_bounds_{foot}.json"), bound_values(foot))
    for dps in (50, 60):
        for bg, brs in BGS.items():
            for nd in RUNGS:
                for l in LS:
                    for br in brs:
                        if STOP["flag"]: sys.exit(3)
                        one_case(foot, bg, nd, l, br, dps)


def stage_grade():
    G = {}; lines = []
    P = lambda s: (lines.append(s), print(s, flush=True))
    for foot in FOOTS:
        bd = jload(os.path.join(HERE, f"h2n2_bounds_{foot}.json"))
        f = dict(N1=True, N2=True, N3=True, N4=True); worst = {}
        prec = 0.0; prec_at = None
        rows = []
        for bg, brs in BGS.items():
            c = bd[bg]["c"]
            for l in LS:
                for br in brs:
                    seq = {q: [] for q in ("lam_w", "lam_2", "lam_A")}
                    n1 = True
                    for nd in RUNGS:
                        a = jload(os.path.join(CK, f"h2n2_{foot}_{bg}_nd{nd}_l{l}_{br}_dps50.json"))
                        b = jload(os.path.join(CK, f"h2n2_{foot}_{bg}_nd{nd}_l{l}_{br}_dps60.json"))
                        for q in seq:
                            va, vb = mp.mpf(a[q]), mp.mpf(b[q])
                            r = float(abs(va / vb - 1))
                            if r > prec: prec, prec_at = r, f"{bg} nd{nd} l{l} {br} {q}"
                            seq[q].append(float(vb))
                        ok = (a["lam_w_floor_count"] == 0 and a["lam_2_floor_count"] == 0 and mp.mpf(a["lam_w"]) >= 1 - 1e-12
                              and mp.mpf(a["lam_2"]) > 0 and mp.mpf(a["lam_2"]) >= c * (1 - 1e-12) and a["count_A_below_0"] == 0
                              and mp.mpf(a["lam_A"]) > 0)
                        n1 = n1 and ok
                    Ea, ma = aitken(*seq["lam_w"][:3]); Eb, mb = aitken(*seq["lam_w"][1:])
                    n2 = (Ea is not None and Eb is not None and abs(Eb - Ea) <= 0.05 * abs(Eb))
                    n3 = (Eb is not None and Eb >= 0.95)
                    Ea2, _ = aitken(*seq["lam_2"][:3]); Eb2, mb2 = aitken(*seq["lam_2"][1:])
                    R2 = seq["lam_2"][3] + (seq["lam_2"][3] - seq["lam_2"][2]) / 3
                    graded = l >= 1
                    if graded:
                        f["N1"] &= n1; f["N2"] &= bool(n2); f["N3"] &= bool(n3)
                    rows.append(dict(bg=bg, l=l, br=br, graded=graded, lam_w=seq["lam_w"], lam_2=seq["lam_2"], lam_A=seq["lam_A"],
                                     Ea_w=Ea, Eb_w=Eb, mode_w=mb, N1=n1, N2=bool(n2), N3=bool(n3),
                                     Ea_2=Ea2, Eb_2=Eb2, mode_2=mb2, Rich2_2=R2, c=c,
                                     dEw=(abs(Eb - Ea) / abs(Eb) if (Ea is not None and Eb) else None)))
        f["N4"] = prec <= 1e-10
        G[foot] = dict(lines=f, precision_max=prec, precision_at=prec_at, rows=rows, bounds=bd)
        P(f"[{foot}] N1 {f['N1']}  N2 {f['N2']}  N3 {f['N3']}  N4 {f['N4']} (50 vs 60 digits max rel {prec:.2e} at {prec_at})")
        for bg in BGS:
            rs = [r for r in rows if r["bg"] == bg]
            gr = [r for r in rs if r["graded"]]
            P(f"  {bg}: c = {bd[bg]['c']:.6e}; min lam_2 over rungs {min(min(r['lam_2']) for r in rs):.6e}; "
              f"min lam_w {min(min(r['lam_w']) for r in rs):.12f}; min lam_A {min(min(r['lam_A']) for r in rs):.4e}; "
              f"max |Eb-Ea|/Eb (w, graded) {max(r['dEw'] for r in gr if r['dEw'] is not None):.3e}; "
              f"min Eb_w {min(r['Eb_w'] for r in gr if r['Eb_w'] is not None):.8f}")
            for r in rs:
                if r["l"] in (0, 1, 8):
                    P(f"    l{r['l']} {r['br']}: lam_w " + " ".join(f"{v:.8g}" for v in r["lam_w"]) + f" -> Ea {r['Ea_w']} Eb {r['Eb_w']} ({r['mode_w']});"
                      f" lam_2 " + " ".join(f"{v:.5g}" for v in r["lam_2"]) + f" -> Eb_2 {r['Eb_2']} ({r['mode_2']}), Rich p=2 {r['Rich2_2']:.4g}")
    jsave(os.path.join(HERE, "h2n2_grade.json"), G)
    open(os.path.join(HERE, "h2n2_grade.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "calib": stage_calib()
    elif st == "twins": stage_twins(sys.argv[2])
    elif st == "run": stage_run(sys.argv[2])
    elif st == "grade": stage_grade()
    elif st == "bounds":
        for foot in FOOTS:
            b = bound_values(foot); jsave(os.path.join(HERE, f"h2n2_bounds_{foot}.json"), b); print(foot, json.dumps(b, indent=1))
    elif st == "time":
        t1 = time.time(); o = one_case(sys.argv[2], sys.argv[3], int(sys.argv[4]), 1, "lo", 50, tag="|timing"); print(time.time() - t1)
    else:
        sys.exit("stage?")
