#!/usr/bin/env python3
"""CRL1: a Maxwell curl stiffness on the law's polarization, and a thin exponential disc's rotation curve.

Criteria: FROZEN_CRITERIA.md (committed alone, 520a17cbe0). Static, weak field, gamma_L = 0, mu_K = 0, units K = 4 pi G,
Q = K P (an acceleration). Discrete Lagrangian (times K), sum over faces f, cells c, corners k with their volumes:
    L = sum_f V_f [ -(1/2)(G Phi)_f^2 + Q_f (G Phi)_f - K W(|Q|)_f ] - sum_c K M_c Phi_c - (lambda^2/2) sum_k V_k (C Q)_k^2
lambda = 1/m_P. Mimetic staggered grid on QX4's (ln r, theta) mesh: Phi at cells, Q_r on r-faces, Q_theta on theta-faces,
omega = C Q (circulation / area) at interior corners, C G = 0 exactly. Mixed form: beta = lambda^2 V_k omega_k, corner
equation C Q - beta / (lambda^2 V_k) = 0, so 1/lambda^2 = 0 is the curl-free limit. Picard with s frozen per face.
Units kpc, km/s, Msun. Footings never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing.

usage (from this folder):  python3 -I -B crl1.py ka1 | disc canonical | disc alt
"""
import os, sys, json, math, time, signal
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX4_udg"))
import aqual as A                                                    # noqa: E402  read-only import (Grid, deposit, solve)

G = A.G
K = 4 * math.pi * G
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
LAM_ESC = 1.0 / 2965.0 * 1000.0                                      # kpc  (1/m_P, m_P = 2965 per Mpc)
LAM_PROP = 1.0 / 3.2616e-3 * 1000.0                                  # kpc  (c x 1 Gyr = 306.6 Mpc)
CELLS = [9.4, 10.45, 11.5]
RG, RC = (240, 72), (360, 108)
R_MIN, R_MAX = 0.01, 1.0e4
RREAD = np.exp(np.linspace(math.log(1.0), math.log(30.0), 30))
TOL, MAXIT, OMEGA = 1e-9, 800, 0.7                                 # amendment A4 (frozen 1e-11 was below the floor)
R_CONV, TOL_INNER = 0.3, 1e-6                                       # amendment A2
PARTS = os.path.join(HERE, "parts")
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))


def R_d_shen(M):                                                     # EFN1 scs2_aqual.py, verbatim
    return 0.10 * M ** 0.14 * (1 + M / 3.98e10) ** 0.25 / 1.678


def h_z(Rd): return 0.196 * Rd ** 0.633


def nu(y): y = np.maximum(y, 1e-300); return 0.5 + np.sqrt(0.25 + 1.0 / y)


class Ops:
    """Static mimetic operators on an aqual.Grid."""
    def __init__(self, g):
        self.g = g; nr, nt = g.nr, g.nt; rc, rf, tc, tf = g.rc, g.rf, g.tc, g.tf
        self.nr, self.nt = nr, nt
        self.nc = nr * nt; self.nfr = nr * nt; self.nft = nr * (nt - 1); self.nf = self.nfr + self.nft
        self.nk = (nr - 1) * (nt - 1)
        dcos = np.cos(tf[:-1]) - np.cos(tf[1:])
        cell = lambda i, j: i * nt + j
        # gradient: faces x cells
        rows, cols, vals = [], [], []
        Vf = np.zeros(self.nf)
        for i_f in range(1, nr + 1):
            for j in range(nt):
                f = (i_f - 1) * nt + j
                if i_f < nr:
                    d = rc[i_f] - rc[i_f - 1]
                    rows += [f, f]; cols += [cell(i_f, j), cell(i_f - 1, j)]; vals += [1 / d, -1 / d]
                    Vf[f] = 2 * math.pi * (rc[i_f] ** 3 - rc[i_f - 1] ** 3) / 3 * dcos[j]
                else:
                    d = rf[nr] - rc[nr - 1]
                    rows += [f]; cols += [cell(nr - 1, j)]; vals += [-1 / d]
                    Vf[f] = 2 * math.pi * (rf[nr] ** 3 - rc[nr - 1] ** 3) / 3 * dcos[j]
        for i in range(nr):
            for j_f in range(1, nt):
                f = self.nfr + i * (nt - 1) + (j_f - 1)
                d = rc[i] * (tc[j_f] - tc[j_f - 1])
                rows += [f, f]; cols += [cell(i, j_f), cell(i, j_f - 1)]; vals += [1 / d, -1 / d]
                Vf[f] = 2 * math.pi * (rf[i + 1] ** 3 - rf[i] ** 3) / 3 * (math.cos(tc[j_f - 1]) - math.cos(tc[j_f]))
        self.G = sp.csr_matrix((vals, (rows, cols)), shape=(self.nf, self.nc))
        self.Vf = Vf
        # curl: corners x faces
        rows, cols, vals = [], [], []
        Vk = np.zeros(self.nk)
        fr = lambda i_f, j: (i_f - 1) * nt + j
        ft = lambda i, j_f: self.nfr + i * (nt - 1) + (j_f - 1)
        for i in range(1, nr):
            for j in range(1, nt):
                k = (i - 1) * (nt - 1) + (j - 1)
                drc = rc[i] - rc[i - 1]; dtc = tc[j] - tc[j - 1]
                Ar = 0.5 * (rc[i] ** 2 - rc[i - 1] ** 2) * dtc
                rows += [k] * 4; cols += [fr(i, j - 1), fr(i, j), ft(i, j), ft(i - 1, j)]
                vals += [drc / Ar, -drc / Ar, rc[i] * dtc / Ar, -rc[i - 1] * dtc / Ar]
                Vk[k] = 2 * math.pi * (rc[i] ** 3 - rc[i - 1] ** 3) / 3 * (math.cos(tc[j - 1]) - math.cos(tc[j]))
        self.C = sp.csr_matrix((vals, (rows, cols)), shape=(self.nk, self.nf))
        self.Vk = Vk
        self.L = (self.G.T @ sp.diags(Vf) @ self.G).tocsc()                # = -V_c lap (discrete)
        self.GtV = (self.G.T @ sp.diags(Vf)).tocsr()
        cg = abs(self.C @ self.G).max()
        assert cg < 1e-9 * abs(self.C).max() * abs(self.G).max(), f"C G != 0 ({cg})"
        self.cg = float(cg)
        self.rface = np.concatenate([np.repeat(rf[1:], nt), np.repeat(rc, nt - 1)])
        self.inner = self.rface < R_CONV                                   # amendment A2: round-off floor region

    def ds(self, s_new, s):
        d = np.abs(s_new - s)
        return float(np.max(d[~self.inner])), float(np.max(d))

    def ymag(self, Y):
        """|Y| on faces from face-normal components, the other component interpolated (cell average, then face)."""
        nr, nt = self.nr, self.nt
        Yr = Y[:self.nfr].reshape(nr, nt)                                  # r-faces i_f = 1..nr
        Yt = Y[self.nfr:].reshape(nr, nt - 1)                              # theta-faces j_f = 1..nt-1
        Ytp = np.concatenate([np.zeros((nr, 1)), Yt, np.zeros((nr, 1))], axis=1)   # axis and plane faces: 0
        Yt_c = 0.5 * (Ytp[:, :-1] + Ytp[:, 1:])                            # cell centres
        Yrp = np.concatenate([np.zeros((1, nt)), Yr], axis=0)              # inner face 0
        Yr_c = 0.5 * (Yrp[:-1] + Yrp[1:])
        Yt_atr = np.empty((nr, nt)); Yt_atr[:-1] = 0.5 * (Yt_c[:-1] + Yt_c[1:]); Yt_atr[-1] = Yt_c[-1]
        Yr_att = 0.5 * (Yr_c[:, :-1] + Yr_c[:, 1:])
        mr = np.sqrt(Yr ** 2 + Yt_atr ** 2).ravel(); mt = np.sqrt(Yt ** 2 + Yr_att ** 2).ravel()
        return np.concatenate([mr, mt])


def vc2_row(g, Phi):
    d = np.gradient(Phi.reshape(g.nr, g.nt)[:, -1], g.xc)
    return np.interp(np.log(RREAD), g.xc, d)


def scaled_solve(Amat, b):
    Amat = Amat.tocsr()
    rmax = np.sqrt(abs(Amat).max(axis=1).toarray().ravel()); rmax[rmax == 0] = 1.0
    S = sp.diags(1.0 / rmax)
    As = (S @ Amat @ S).tocsc(); bs = S @ b
    lu = spla.splu(As, permc_spec="COLAMD")
    y = lu.solve(bs)
    for _ in range(4):                                                 # iterative refinement (amendment A1)
        r = bs - As @ y
        if np.max(np.abs(r)) <= 1e-15 * np.max(np.abs(bs)): break
        y = y + lu.solve(r)
    return S @ y


def s_of(Y, ops, a0):
    m = ops.ymag(Y); return m / (a0 + m)


def solve_mixed(ops, M, a0, lam, s0=None, sign=1.0):
    """lam = 0: no curl term; lam = np.inf: curl-free limit; sign = -1: twin MT1 (zeta_P flipped)."""
    nc, nf, nk = ops.nc, ops.nf, ops.nk
    b = np.concatenate([K * M.ravel(), np.zeros(nf)] + ([np.zeros(nk)] if lam != 0 else []))
    if s0 is None:
        PhiN = spla.spsolve(ops.L, -K * M.ravel()); s = s_of(ops.G @ PhiN, ops, a0)
    else:
        s = s0.copy()
    v_old = None; it = 0; dmax = np.inf
    Vf = sp.diags(ops.Vf)
    if lam != 0:
        inv = 0.0 if not np.isfinite(lam) else 1.0 / (sign * lam ** 2)
        Dk = sp.diags(inv / ops.Vk)
    for it in range(1, MAXIT + 1):
        c = 1.0 / (1.0 - s)
        blocks = [[-ops.L, ops.GtV, None], [ops.GtV.T, -sp.diags(ops.Vf * c), -ops.C.T], [None, -ops.C, Dk]] if lam != 0 \
            else [[-ops.L, ops.GtV], [ops.GtV.T, -sp.diags(ops.Vf * c)]]
        x = scaled_solve(sp.bmat(blocks, format="csr"), b)
        Phi, Q = x[:nc], x[nc:nc + nf]
        Y = c * Q
        s_new = s_of(Y, ops, a0)
        dmax, dall = ops.ds(s_new, s)
        v = vc2_row(ops.g, Phi)
        dv = np.inf if v_old is None else float(np.max(np.abs(v - v_old) / np.maximum(np.abs(v), 1e-300)))
        v_old = v
        if dmax < TOL and dall < TOL_INNER and dv < TOL:
            return dict(Phi=Phi, Q=Q, s=s, v2=v, it=it, conv=True, ds=dmax, dv=dv, dall=dall)
        if not np.all(np.isfinite(s_new)) or STOP["flag"]:
            break
        s = s + OMEGA * (s_new - s)
    return dict(Phi=Phi, Q=Q, s=s, v2=v_old, it=it, conv=False, ds=dmax, dv=dv, dall=dall)


def solve_curlfree(ops, M, a0, s0=None):
    """Independent curl-free-P solver: Q = G psi, Phi = Phi_N + psi, G^T V (c - 1) G psi = -K M."""
    PhiN = spla.spsolve(ops.L, -K * M.ravel())
    s = s_of(ops.G @ PhiN, ops, a0) if s0 is None else s0.copy()
    v_old = None; psi = np.zeros(ops.nc)
    for it in range(1, MAXIT + 1):
        c = 1.0 / (1.0 - s)
        Lc = (ops.G.T @ sp.diags(ops.Vf * (c - 1.0)) @ ops.G).tocsc()
        psi = scaled_solve(Lc, -K * M.ravel())
        Q = ops.G @ psi
        s_new = s_of(c * Q, ops, a0)
        Phi = PhiN + psi; v = vc2_row(ops.g, Phi)
        dmax, dall = ops.ds(s_new, s)
        dv = np.inf if v_old is None else float(np.max(np.abs(v - v_old) / np.maximum(np.abs(v), 1e-300)))
        v_old = v
        if dmax < TOL and dall < TOL_INNER and dv < TOL:
            return dict(Phi=Phi, v2=v, it=it, conv=True, ds=dmax, dv=dv, dall=dall)
        if STOP["flag"]: break
        s = s + OMEGA * (s_new - s)
    return dict(Phi=Phi, v2=v_old, it=it, conv=False, ds=dmax, dv=dv, dall=dall)


def solve_qumond(ops, M, a0):
    PhiN = spla.spsolve(ops.L, -K * M.ravel())
    YN = ops.G @ PhiN
    n = nu(ops.ymag(YN) / a0)
    Phi = spla.spsolve(ops.L, ops.GtV @ (n * YN))
    return dict(Phi=Phi, v2=vc2_row(ops.g, Phi))


def disc_mass(g, logM):
    M = 10 ** logM; Rd = R_d_shen(M); hz = h_z(Rd)
    rho = lambda R, z: M / (4 * math.pi * Rd ** 2 * hz) * np.exp(-R / Rd) * np.exp(-np.abs(z) / hz)
    return g.deposit(rho, nsub=6), Rd, hz


def dlogv(v2a, v2b):
    return 0.5 * np.log10(np.abs(v2a) / np.abs(v2b))


def trial_mode_form(ops, s, lam, logM_cell_note="10.45"):
    """MT1 bite test: delta Q = V_f^-1 C^T b, b a bump (width 0.05 kpc) at R = 5, z = 0.1 kpc at corners."""
    g = ops.g; nr, nt = g.nr, g.nt
    rk = np.repeat(g.rc[1:nr] * 0 + 0.5 * (g.rc[:-1] + g.rc[1:]), nt - 1)   # corner radius ~ r_f (between centres)
    rk = np.repeat(g.rf[1:nr], nt - 1); tk = np.tile(g.tf[1:nt], nr - 1)
    Rk, zk = rk * np.sin(tk), rk * np.cos(tk)
    bmp = np.exp(-((Rk - 5.0) ** 2 + (zk - 0.1) ** 2) / (2 * 0.05 ** 2))
    dQ = (ops.C.T @ bmp) / ops.Vf
    div = float(np.max(np.abs(ops.GtV @ dQ)) / max(np.max(np.abs(ops.Vf * dQ)), 1e-300))
    om = ops.C @ dQ
    Wt = float(np.sum(ops.Vf * dQ ** 2 / (1 - s))); Wl = float(np.sum(ops.Vf * dQ ** 2 / (1 - s) ** 2))
    Ck = float(lam ** 2 * np.sum(ops.Vk * om ** 2))
    return dict(W_transverse=Wt, W_longitudinal_upper=Wl, curl=Ck, form_true=Wt + Ck, form_flipped=Wt - Ck,
                form_flipped_upper=Wl - Ck, rel_div=div, bump_max=float(bmp.max()))


def save(name, d):
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, name + ".json"), "w") as f: json.dump(d, f, indent=1)


def load(name):
    p = os.path.join(PARTS, name + ".json")
    return json.load(open(p)) if os.path.exists(p) else None


def rec(res, extra=None):
    d = dict(v2=list(map(float, res["v2"])), it=int(res.get("it", 0)), conv=bool(res.get("conv", True)),
             ds=float(res.get("ds", 0)), dv=float(res.get("dv", 0)), dall=float(res.get("dall", 0)))
    if extra: d.update(extra)
    return d


def run_ka1():
    out = {}
    for foot in ("canonical", "alt"):
        name = f"ka1_{foot}"
        if load(name): continue
        a0 = A.a0_kpc(FOOT[foot]); g = A.Grid(R_MIN, R_MAX, *RG, p=2.0); ops = Ops(g)
        Mt, b = 10 ** 10.45, 2.0
        Menc = lambda r: Mt * r ** 3 / (r ** 2 + b ** 2) ** 1.5
        dM = Menc(g.rf[1:]) - Menc(g.rf[:-1]); dcos = np.cos(g.tf[:-1]) - np.cos(g.tf[1:])
        M = 0.5 * dM[:, None] * dcos[None, :]
        t0 = time.time()
        r0 = solve_mixed(ops, M, a0, 0.0)
        re = solve_mixed(ops, M, a0, LAM_ESC, s0=r0["s"])
        rp = solve_mixed(ops, M, a0, LAM_PROP, s0=r0["s"])
        gN = G * Mt * RREAD / (RREAD ** 2 + b ** 2) ** 1.5
        v2law = nu(gN / a0) * gN * RREAD
        d = dict(lam0=rec(r0), esc=rec(re), prop=rec(rp), v2law=list(map(float, v2law)),
                 d_esc=float(np.max(np.abs(dlogv(re["v2"], r0["v2"])))), d_prop=float(np.max(np.abs(dlogv(rp["v2"], r0["v2"])))),
                 d_law=float(np.max(np.abs(dlogv(r0["v2"], v2law)))), cg=ops.cg, secs=time.time() - t0)
        d["pass"] = bool(d["d_esc"] <= 1e-7 and d["d_prop"] <= 1e-7 and d["d_law"] <= 0.005 and r0["conv"] and re["conv"] and rp["conv"])
        save(name, d); print(name, {k: d[k] for k in ("d_esc", "d_prop", "d_law", "pass", "secs")}, flush=True)


def run_disc(foot):
    a0 = A.a0_kpc(FOOT[foot])
    for rung, nrnt in (("G", RG), ("C", RC)):
        g = A.Grid(R_MIN, R_MAX, *nrnt, p=2.0); ops = Ops(g)
        for logM in CELLS:
            tag = f"{foot}_{rung}_{logM}"
            M, Rd, hz = disc_mass(g, logM)
            meta = dict(Rd=Rd, hz=hz, Mgrid=float(2 * M.sum()), cg=ops.cg)
            jobs = [("lam0", 0.0), ("esc", LAM_ESC), ("prop", LAM_PROP)]
            if rung == "G":
                jobs += [("esc10", 10 * LAM_ESC), ("esc100", 100 * LAM_ESC)]
            base = None
            for jn, lam in jobs:
                name = f"{tag}_{jn}"
                if load(name) or STOP["flag"]: continue
                t0 = time.time()
                if base is None:
                    base = solve_mixed(ops, M, a0, 0.0) if jn == "lam0" else solve_mixed(ops, M, a0, 0.0)
                r = base if jn == "lam0" else solve_mixed(ops, M, a0, lam, s0=base["s"])
                extra = dict(meta, lam=lam, secs=time.time() - t0)
                if jn == "esc" and rung == "G":
                    extra["trial_mode"] = trial_mode_form(ops, r["s"], lam)
                save(name, rec(r, extra)); print(name, r["it"], r["conv"], f"{time.time() - t0:.1f}s", flush=True)
            if rung == "G":
                for jn, fn in (("qx4", None), ("curlfree", None), ("qumond", None), ("mt1", None)):
                    name = f"{tag}_{jn}"
                    if load(name) or STOP["flag"]: continue
                    t0 = time.time()
                    if base is None: base = solve_mixed(ops, M, a0, 0.0)
                    if jn == "qx4":
                        Phi, res, it = A.solve(g, M, a0, tol=1e-9, maxit=MAXIT)
                        r = dict(v2=np.interp(np.log(RREAD), g.xc, np.gradient(Phi[:, -1], g.xc)), it=it, conv=bool(res < 1e-8), ds=res, dv=0.0)
                    elif jn == "curlfree":
                        r = solve_curlfree(ops, M, a0, s0=base["s"])
                    elif jn == "qumond":
                        r = solve_qumond(ops, M, a0)
                    else:
                        try:
                            r = solve_mixed(ops, M, a0, LAM_ESC, s0=base["s"], sign=-1.0)
                        except Exception as e:                         # the twin may make the system singular
                            r = dict(v2=np.full(len(RREAD), np.nan), it=0, conv=False, ds=np.nan, dv=np.nan, error=repr(e))
                    save(name, rec(r, dict(meta, secs=time.time() - t0))); print(name, r.get("it"), r.get("conv"), f"{time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "ka1": run_ka1()
    elif sys.argv[1] == "disc": run_disc(sys.argv[2])
    elif sys.argv[1] == "probe":                                       # development timing probe (not graded)
        a0 = A.a0_kpc(FOOT["canonical"]); g = A.Grid(R_MIN, R_MAX, 120, 36, p=2.0); ops = Ops(g)
        M, Rd, hz = disc_mass(g, 10.45); t0 = time.time()
        r0 = solve_mixed(ops, M, a0, 0.0); print("lam0", r0["it"], r0["conv"], time.time() - t0, flush=True)
        r1 = solve_mixed(ops, M, a0, LAM_ESC, s0=r0["s"]); print("esc", r1["it"], r1["conv"], time.time() - t0, flush=True)
        r2 = solve_mixed(ops, M, a0, LAM_PROP, s0=r0["s"]); print("prop", r2["it"], r2["conv"], time.time() - t0, flush=True)
