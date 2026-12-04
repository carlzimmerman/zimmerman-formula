#!/usr/bin/env python3
"""H2N1 route (ii), numerical. Criteria FROZEN_CRITERIA.md (d10bb6a4cc), sections 2-5.

Stages (each checkpointed to ckpt/, a killed run resumes):
  bg                      build the backgrounds B3 (V3X Route N, and its noscreen twin), B4 (LSB1 lone Sun), B5 (galaxy)
  point                   pointwise G1-G5 on B1-B5 (2000 Fibonacci directions; numerical 5-field plane-wave determinant)
  spec <foot>             per-l spectra l = 0..8 on B3 (lo/hi), B4, B5 (lo/hi), nd 16/20/24, mu_K = 0 and P9; K1, K3
  twins <foot>            TW1 (noscreen, l 0-4) and TW2 (Theta -> -f'' on B4, l 1-8)
  prec <foot>             mpmath 30 vs 40 digits on l = 1 and 8 at nd 16
Record code used read-only:
  rebuild_2026_10_22/V3X_v3s_close_undecided/v3x_solver.py (imported, ee4210e959); V3X's background(), tridiag(), tri_inv(),
  grid_r(), interp_rho() and the uniform-ball known answer are COPIED below from v3x_w4c_health.py (ee4210e959) with the
  changes marked "H2N1:" (a per-cell gamma Theta_i; the P9 operator).
  closure_2026_11_30/LSB1_lone_sun_adopted_blend/lsb1_core.py (imported, c0ee97d0cb); LSB1's continuation() copied from
  lsb1_run.py (c0ee97d0cb). The blend f'' is SSG1's fblend (closure_2026_11_30/SSG1_screened_star_superposition/
  ssg1_common.py), built from AC21 iter_6 form.json.
Units: B3 lengths r_M = sqrt(GM/a0), rho~ = K rho r_M/a0, gamma = Lam^2/2 (V3X). B4/B5 lengths L*, gamma = 1/2, rho = Z (LSB1).
K = 1 throughout. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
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
V3XDIR = os.path.join(ROOT, "rebuild_2026_10_22", "V3X_v3s_close_undecided")
LSB1DIR = os.path.join(ROOT, "closure_2026_11_30", "LSB1_lone_sun_adopted_blend")
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))

GM = 1.32712440018e20; PC = 3.0857e16; KPC = 3.0857e19; MPC = 3.0857e22; c_SI = 2.99792458e8; G_SI = 6.674e-11
MSUN = 1.989e30
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
KAPPA = 0.5
MU_K = 1e9 / MPC                                            # P9, per metre
LSTAR_B3 = 24.0                                             # pc, V3X's Solar-System background
LSTAR_B45 = {"canonical": 21.7, "alt": 22.9}               # pc, LSB1's


def rM_of(a0): return math.sqrt(GM / a0)
def rho_DE(a0): return a0 ** 2 / (KAPPA ** 2 * c_SI ** 2 * G_SI)


def jload(p):
    return json.load(open(p))


def jsave(p, o):
    tmp = p + ".tmp"; json.dump(o, open(tmp, "w"), indent=1); os.replace(tmp, p)


# --------------------------------------------------------------------------------------------- the blend (SSG1, read-only)
sys.path.insert(0, os.path.join(ROOT, "closure_2026_11_30", "SSG1_screened_star_superposition"))
from ssg1_common import fblend                                                     # noqa: E402


def theta_of_q(q):
    q = np.asarray(q, float)
    return fblend(q, 0)                                     # f'' (0 for q <= 0, 1 for q >= 1)


# ============================================================================================= backgrounds
def bg_B3(foot, noscreen=False):
    """V3X background() (v3x_w4c_health.py lines 339-362, ee4210e959), copied; the forked RSS watchdog is dropped."""
    p = os.path.join(CK, f"bg_B3_{foot}{'_noscreen' if noscreen else ''}.npz")
    if os.path.exists(p):
        return dict(np.load(p, allow_pickle=True))
    sys.path.insert(0, V3XDIR)
    import v3x_solver as V
    S6 = V.S
    X3J = jload(os.path.join(ROOT, "rebuild_2026_10_22", "X3_switched_stiffness", "x3_switched_stiffness_results.json"))["D2"]["galactic"]
    d7b = jload(os.path.join(ROOT, "doors_push_2026_10_22", "D7b_cassini_Q2", "d7b_cassini_q2_results.json"))
    A0 = FOOT[foot]; rM = rM_of(A0); xe = d7b["grid"][foot]["none"]["E2"]["ge_total"] / A0; Lam = LSTAR_B3 * PC / rM
    Lam_run = 0.0 if noscreen else Lam
    g = V.grid(Lam_run, (30, 48))
    U, fin, it = V.solve_v(g, Lam_run, xe, mu=1e-12, polish=3)
    CT = np.broadcast_to(g.ct, (g.Nr, g.Nt)); ST = np.broadcast_to(g.st, (g.Nr, g.Nt))
    dpr, dpt, _ = S6.dP(xe, CT, ST, U[1], U[2])
    rdiv = np.gradient(dpr, g.x, axis=0, edge_order=2) + 2 * dpr + dpt @ g.D.T
    rho = rdiv / g.r[:, None]
    vr = xe * CT + U[1]; vt = -xe * ST + U[2]
    vm = np.sqrt(vr ** 2 + vt ** 2)
    conv = lambda m_sun_pc3: 4 * math.pi * GM * m_sun_pc3 / PC ** 3 * rM / A0
    out = dict(r=g.r, th=g.th, st=g.st, ct=g.ct, rho=rho, vm=vm, vr=vr, vt=vt, Lam=Lam, xe=xe, rM=rM, A0=A0, fin=float(fin),
               it=int(it), rgal_lo=conv(X3J[foot]["min_box"]), rgal_hi=conv(X3J[foot]["at_sun"]),
               gal_min_box_msun_pc3=X3J[foot]["min_box"], gal_at_sun_msun_pc3=X3J[foot]["at_sun"])
    np.savez(p, **out)
    return dict(np.load(p, allow_pickle=True))


def b_B3(foot):
    """b = rho_DE in V3X's rho~ units: K rho_DE r_M / a0, K = 4 pi G."""
    A0 = FOOT[foot]
    return 4 * math.pi * G_SI * rho_DE(A0) * rM_of(A0) / A0


THETAS = [0.0, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0]        # lsb1_run.py (c0ee97d0cb)


def bg_lsb1(foot, which, npd):
    """which 'B4' lone Sun (s_out 1e6 pc) or 'B5' galaxy (5e10 M_sun, R = 3 kpc, s_out 1e9 pc). LSB1's solver unchanged."""
    p = os.path.join(CK, f"bg_{which}_{foot}_npd{npd}.npz")
    if os.path.exists(p):
        return dict(np.load(p, allow_pickle=True))
    sys.path.insert(0, LSB1DIR)
    from lsb1_core import LoneSun, Stiff
    if which == "B4":
        S = LoneSun(foot, npd=npd, s_out_pc=1e6)
    else:
        S = LoneSun(foot, npd=npd, s_out_pc=1e9, M=5e10 * MSUN, R=3 * KPC)
    Y = None; path = []
    for th in THETAS:                                        # LSB1 continuation() (lsb1_run.py), copied
        Y = S.solve(Stiff(S.Zb, th, "blend"), Y=Y)
        path.append(dict(theta=th, err=S.err, iters=S.iters))
    out = dict(s=S.s, Y=S.Y, Zm=S.Zmv, smid=S.smid, Zb=S.Zb, err=S.err, err_strict=S.err_strict, Lpc=S.Lpc,
               path=json.dumps(path))
    np.savez(p, **out)
    return dict(np.load(p, allow_pickle=True))


def stage_bg():
    rep = {}
    for foot in FOOT:
        B = bg_B3(foot); bN = bg_B3(foot, noscreen=True)
        rep[f"B3|{foot}"] = dict(fin=float(B["fin"]), it=int(B["it"]), Lam=float(B["Lam"]), b=b_B3(foot),
                                 min_rho_lo=float((B["rho"][B["r"] <= B["Lam"] * (1 + 1e-12)] + B["rgal_lo"]).min()))
        rep[f"B3noscreen|{foot}"] = dict(fin=float(bN["fin"]), min_rho=float((bN["rho"][bN["r"] <= B["Lam"] * (1 + 1e-12)] + bN["rgal_lo"]).min()))
        for which in ("B4", "B5"):
            for npd in ((1000,) if which == "B4" else (500, 1000)):
                t1 = time.time()
                S = bg_lsb1(foot, which, npd)
                q = S["Zm"] / float(S["Zb"])
                rep[f"{which}|{foot}|npd{npd}"] = dict(err=float(S["err"]), err_strict=float(S["err_strict"]), Zb=float(S["Zb"]),
                                                       qmin=float(q.min()), qmax=float(q.max()),
                                                       s_q_below_1=float(S["smid"][np.argmax(q < 1)]) if (q < 1).any() else None,
                                                       Ymax=float(S["Y"].max()), seconds=round(time.time() - t1, 1))
                print(which, foot, npd, rep[f"{which}|{foot}|npd{npd}"], flush=True)
    # B5 agreement npd 500 vs 1000 on Z where graded (domain [1, 1e6] L*)
    for foot in FOOT:
        a, b_ = bg_lsb1(foot, "B5", 500), bg_lsb1(foot, "B5", 1000)
        sq = np.geomspace(1.0, 1e6, 400)
        za = np.interp(np.log(sq), np.log(a["smid"]), a["Zm"]); zb = np.interp(np.log(sq), np.log(b_["smid"]), b_["Zm"])
        rep[f"B5|{foot}|npd500_vs_1000_Z_maxrel"] = float(np.max(np.abs(za / zb - 1)))
    jsave(os.path.join(HERE, "h2n1_backgrounds.json"), rep)
    print(json.dumps(rep, indent=1))


# ============================================================================================= pointwise route (ii)(a)
def fib_dirs(n=2000):
    ii = np.arange(n) + 0.5
    ph = np.arccos(1 - 2 * ii / n); th = np.pi * (1 + 5 ** 0.5) * ii
    return np.stack([np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)], 1)


def Q_matrix(om, xi, H, G, mu2, rho):
    """Hermitian matrix of the plane-wave quadratic form of L2 (by hand, K = 1), unknowns (phi, sig, P1, P2, P3):
    L2 -> -k^2|phi|^2/2 - rho k^2|sig|^2/2 - P*HP/2 - G|xi.P|^2/2 + mu^2|Xi|^2/2 - Re(Xi* i xi.P), Xi = phi + i om sig.
    Batched over leading axes of xi (N, 3) and H (N, 3, 3)."""
    N = xi.shape[0]
    k2 = np.einsum("ni,ni->n", xi, xi)
    a = np.zeros((N, 5), complex); a[:, 0] = 1.0; a[:, 1] = 1j * om
    b = np.zeros((N, 5), complex); b[:, 2:5] = xi
    Q = np.zeros((N, 5, 5), complex)
    Q[:, 0, 0] -= k2
    Q[:, 1, 1] -= rho * k2
    Q[:, 2:5, 2:5] -= H
    Q -= G[:, None, None] * np.einsum("ni,nj->nij", b.conj(), b) if np.ndim(G) else G * np.einsum("ni,nj->nij", b.conj(), b)
    Q += mu2 * np.einsum("ni,nj->nij", a.conj(), a)
    Q -= (1j * np.einsum("ni,nj->nij", a.conj(), b) - 1j * np.einsum("ni,nj->nij", b.conj(), a))
    return Q


def pencil_root(xi, H, G, mu2, rho, w_scale):
    """omega^2 root of det Q(omega) = 0 from three samples (det is checked to be linear in omega^2: colinearity reported)."""
    ws = np.array([0.0, 1.0, 2.0]) * w_scale
    d = []
    for w2 in ws:
        Qm = Q_matrix(np.sqrt(w2), xi, H, G, mu2, rho)
        d.append(np.real(np.linalg.det(Qm)))
    d = np.array(d)                                         # (3, N)
    slope = (d[1] - d[0]) / ws[1]
    root = -d[0] / slope
    colin = np.abs((d[2] - d[0]) / ws[2] - slope) / (np.abs(slope) + 1e-300)
    return root, colin


def closed_root(xi, Hinv, G, mu2, rho):
    k2 = np.einsum("ni,ni->n", xi, xi)
    qH = np.einsum("ni,nij,nj->n", xi, Hinv, xi)
    chi = qH / (1 + G * qH) + mu2
    return rho * (k2 / chi - 1.0)


def closed_root_stable(xi, Hinv, Hm, G, mu2, rho):
    """rho (k^2/chi - 1), K = 1, written as rho [ (k^2 - qH) + G qH k^2 - mu2 (1 + G qH) ] / [qH + mu2 (1 + G qH)]
    with k^2 - qH = sum over H's eigenbasis of (xi.e_a)^2 (1 - 1/h_a) (no cancellation)."""
    w, U = np.linalg.eigh(Hm)
    proj = (xi @ U) ** 2
    k2 = proj.sum(1)
    qH = (proj / w).sum(1)
    k2mq = (proj * (1 - 1 / w)).sum(1)
    num = k2mq + G * qH * k2 - mu2 * (1 + G * qH)
    den = qH + mu2 * (1 + G * qH)
    return rho * num / den


def pencil_root_mp(xi, Hm, G, mu2, rho, dps=60):
    """mpmath version of the hand-built plane-wave determinant (Q_matrix), one direction; returns the omega^2 root from
    det Q linear in omega^2 (three samples, colinearity reported) and the closed form in mpmath beside it."""
    with mp.workdps(dps):
        xv = [mp.mpf(float(v)) for v in xi]; Hmm = mp.matrix(Hm.tolist()); Gm = mp.mpf(G); mu2m = mp.mpf(mu2); rhom = mp.mpf(rho)
        k2 = sum(v * v for v in xv)
        def det_at(w2):
            om = mp.sqrt(w2)
            a = [mp.mpf(1), mp.mpc(0, 1) * om, 0, 0, 0]; b = [0, 0, xv[0], xv[1], xv[2]]
            Q = mp.matrix(5, 5)
            Q[0, 0] -= k2; Q[1, 1] -= rhom * k2
            for i in range(3):
                for j in range(3):
                    Q[2 + i, 2 + j] -= Hmm[i, j]
            for i in range(5):
                for j in range(5):
                    Q[i, j] += -Gm * mp.conj(b[i]) * b[j] + mu2m * mp.conj(a[i]) * a[j] \
                               - (mp.mpc(0, 1) * mp.conj(a[i]) * b[j] - mp.mpc(0, 1) * mp.conj(b[i]) * a[j])
            return mp.re(mp.det(Q))
        Hinv = mp.inverse(Hmm)
        qH = sum(xv[i] * Hinv[i, j] * xv[j] for i in range(3) for j in range(3))
        chi = qH / (1 + Gm * qH) + mu2m
        rc = rhom * (k2 / chi - 1)
        wsc = abs(rc) if rc != 0 else mp.mpf(1)
        d0, d1, d2 = det_at(0), det_at(wsc), det_at(2 * wsc)
        slope = (d1 - d0) / wsc
        root = -d0 / slope
        colin = abs((d2 - d0) / (2 * wsc) - slope) / abs(slope)
        return float(root), float(colin), float(rc)



def point_eval(rho, theta, gam, MT, ML, phat, mu, scales, dirs, label):
    """All G-checks at one background point, every direction. Returns a summary dict."""
    G = gam * theta
    ph = np.asarray(phat, float); ph = ph / (np.linalg.norm(ph) + 1e-300) if np.linalg.norm(ph) > 0 else np.array([0, 0, 1.0])
    Hm = MT * (np.eye(3) - np.outer(ph, ph)) + ML * np.outer(ph, ph)
    Hinv = (np.eye(3) - np.outer(ph, ph)) / MT + np.outer(ph, ph) / ML
    N = len(dirs)
    HN = np.broadcast_to(Hm, (N, 3, 3)); HiN = np.broadcast_to(Hinv, (N, 3, 3))
    out = dict(label=label, rho=float(rho), theta=float(theta), G=float(G), MT=float(MT), ML=float(ML), mu=float(mu))
    # G2: lambda_min(H + G xi xi^T) (unit xi and scaled)
    # H2N1 D4: at large |xi| H + G xi xi^T is too ill-conditioned for float64 (G |xi|^2 / h up to ~1e25), so G2 / G3
    # are evaluated in mpmath (50 digits) on every 100th direction at every scale (no closed form used)
    lam, sx = [], []
    with mp.workdps(50):
        Hmp = mp.matrix(Hm.tolist())
        for s in scales:
            for d_ in dirs[::100]:
                xv = mp.matrix([mp.mpf(float(v)) * mp.mpf(s) for v in d_])
                SPm = Hmp + mp.mpf(G) * (xv * xv.T)
                ev = mp.eigsy(SPm, eigvals_only=True)
                lam.append(float(min(ev)))
                sx.append(float((xv.T * mp.lu_solve(SPm, xv))[0] / mp.mpf(s) ** 2))
    out["G2_lambda_min_SP"] = min(lam)
    out["G3_min_sigmaXi_over_k2"] = min(sx)
    # G5: closed form and pencil roots; c^2 from the largest scale
    c2_formula = rho * G / (1 + G * mu * mu) if G != 0 else 0.0
    out["c2_formula"] = float(c2_formula)
    # H2N1 D4: float64 determinants fail at these scales (G down to 1e-23, |xi| up to 1e10); the pencil root is taken
    # in mpmath (60 digits) on every 100th direction; the closed form is evaluated on all 2000 directions in a
    # cancellation-free float form and, beside the pencil, in mpmath.
    agree, colin_max, roots_min, c2_num = 0.0, 0.0, [], None
    hT = [MT, MT, ML]
    for s in scales:
        xi = dirs * s
        rc = closed_root_stable(xi, Hinv, Hm, G, mu * mu, rho)
        rp_list, rcm_list = [], []
        for d_ in dirs[::100]:
            rpm, colin, rcm = pencil_root_mp(d_ * s, Hm, G, mu * mu, rho)
            rp_list.append(rpm); rcm_list.append(rcm)
            colin_max = max(colin_max, colin)
            if abs(rcm) > 0:
                agree = max(agree, abs(rpm / rcm - 1))
        roots_min.append(dict(k=s, min_root_formula=float(rc.min()), min_root_pencil=float(min(rp_list)),
                              min_root_formula_mp=float(min(rcm_list)), graded=bool(s >= 10 * mu)))
        if s == max(scales):
            c2_num = float(min(rp_list) / s ** 2)
    out["route_agreement_maxrel"] = agree; out["pencil_colinearity_max"] = colin_max
    out["roots_by_k"] = roots_min; out["c2_from_pencil_min_over_dirs"] = c2_num
    return out


def stage_point():
    dirs = fib_dirs(2000)
    res = {}
    for foot in FOOT:
        A0 = FOOT[foot]
        for muK, tag in ((MU_K, "P9"), (0.0, "mu0")):
            rows = []
            # B1 Minkowski and B2 FRW in LSB1 units (L*, gamma 1/2, rho in Z units, b = Z_b)
            Lpc = LSTAR_B45[foot]; Zb = 4 * math.pi * G_SI * rho_DE(A0) * Lpc * PC / A0
            mu = muK * Lpc * PC
            sc = [1e2, 1e4, 1e6] if muK == 0 else [10 * mu, 1e2 * mu, 1e4 * mu]
            rows.append(point_eval(0.0, float(theta_of_q(np.array([0.0]))[0]), 0.5, 1.0, 1.0, [0, 0, 1], mu, sc, dirs, "B1 Minkowski q=0"))
            rows.append(point_eval(2 * Zb, float(theta_of_q(np.array([2.0]))[0]), 0.5, 1.0, 1.0, [0, 0, 1], mu, sc, dirs, "B2 FRW q=2"))
            # B3: V3X nodes (every 6th radial, every 3rd angular, as V3X), rho lower bracket (rgal_lo)
            B = bg_B3(foot); b3 = b_B3(foot)
            mu3 = muK * float(B["rM"]); gam3 = float(B["Lam"]) ** 2 / 2
            r = B["r"]; dom = r <= float(B["Lam"]) * (1 + 1e-12)
            for i in range(0, len(r), 6):
                if not dom[i]: continue
                for j in range(0, len(B["th"]), 3):
                    rho_ij = float(B["rho"][i, j] + B["rgal_lo"]); qv = rho_ij / b3
                    pv = float(B["vm"][i, j]); st, ct = float(B["st"][j]), float(B["ct"][j])
                    ph = (float(B["vr"][i, j]) * np.array([st, 0, ct]) + float(B["vt"][i, j]) * np.array([ct, 0, -st]))
                    s0 = 1.0 / float(r[i])
                    scl = [s0 * 1e2, s0 * 1e4, s0 * 1e6] if muK == 0 else [max(10 * mu3, s0 * 1e2), max(1e2 * mu3, s0 * 1e4), max(1e4 * mu3, s0 * 1e6)]
                    e = point_eval(rho_ij, float(theta_of_q(np.array([qv]))[0]), gam3, 1 + pv, (1 + pv) ** 2, ph, mu3, scl,
                                   dirs[::10], f"B3 r={r[i]:.3e} th={float(B['th'][j]):.3f}")
                    e["q"] = qv; e["r"] = float(r[i]); rows.append(e)
            # B4 / B5: LSB1 nodes on the graded domain, every k-th cell
            for which, (slo, shi), npd in (("B4", (1e-2, 1e4), 1000), ("B5", (1.0, 1e6), 1000)):
                S = bg_lsb1(foot, which, npd)
                sm = S["smid"]; Zm = S["Zm"]; Ym = 0.5 * (S["Y"][1:] + S["Y"][:-1]); Zb_ = float(S["Zb"])
                idx = np.where((sm >= slo) & (sm <= shi))[0][::25]
                for i in idx:
                    qv = Zm[i] / Zb_; Yv = abs(Ym[i])
                    s0 = 1.0 / sm[i]
                    scl = [s0 * 1e2, s0 * 1e4, s0 * 1e6] if muK == 0 else [max(10 * mu, s0 * 1e2), max(1e2 * mu, s0 * 1e4), max(1e4 * mu, s0 * 1e6)]
                    e = point_eval(float(Zm[i]), float(theta_of_q(np.array([qv]))[0]), 0.5, 1 / (1 - Yv), 1 / (1 - Yv) ** 2, [0, 0, 1],
                                   mu, scl, dirs, f"{which} s={sm[i]:.3e}")
                    e["q"] = float(qv); e["s"] = float(sm[i]); rows.append(e)
            res[f"{foot}|{tag}"] = rows
            print(foot, tag, len(rows), "points", flush=True)
    jsave(os.path.join(CK, "point_raw.json"), res)
    grade_point(res)


def grade_point(res):
    summ = {}
    for key, rows in res.items():
        g = dict(n_points=len(rows))
        graded = [e for e in rows if e["theta"] > 0 and not e["label"].startswith("B1")]
        degen = [e for e in rows if e["theta"] <= 0]
        g["n_graded"] = len(graded); g["n_degenerate"] = len(degen)
        g["G1_min_theta_all"] = min(e["theta"] for e in rows)
        g["G2_min_lambda_SP"] = min(e["G2_lambda_min_SP"] for e in rows)
        g["G3_min_sigmaXi"] = min(e["G3_min_sigmaXi_over_k2"] for e in rows)
        g["G4_min_rho_graded"] = min(e["rho"] for e in graded)
        wc = min(graded, key=lambda e: e["c2_formula"] / max(e["rho"] * e["G"] / max(e["theta"], 1e-300), 1e-300) if False else e["c2_formula"])
        g["G5_min_c2_formula"] = wc["c2_formula"]; g["G5_min_c2_at"] = wc["label"]; g["G5_worst_point"] = wc
        g["G5_min_c2_pencil"] = min(e["c2_from_pencil_min_over_dirs"] for e in graded)
        g["G5_min_full_root_graded_k"] = min(rk["min_root_pencil"] for e in graded for rk in e["roots_by_k"] if rk["graded"])
        g["route_agreement_maxrel"] = max(e["route_agreement_maxrel"] for e in rows)
        g["pencil_colinearity_max"] = max(e["pencil_colinearity_max"] for e in rows)
        g["degenerate_points"] = [dict(label=e["label"], rho=e["rho"], theta=e["theta"],
                                       order0_root_min=min(rk["min_root_formula"] for rk in e["roots_by_k"])) for e in degen][:5]
        g["layer_points"] = sum(1 for e in rows if 0 < e.get("q", 2.0) < 1)
        g["min_q_by_bg"] = {b: min((e.get("q", np.inf) for e in rows if e["label"].startswith(b)), default=None) for b in ("B3", "B4", "B5")}
        g["G_ok"] = dict(G1=g["G1_min_theta_all"] >= 0, G2=g["G2_min_lambda_SP"] > 0, G3=g["G3_min_sigmaXi"] > 0,
                         G4=g["G4_min_rho_graded"] > 0, G5=(g["G5_min_c2_formula"] > 0 and g["G5_min_c2_pencil"] > 0
                                                            and g["G5_min_full_root_graded_k"] > 0),
                         routes=g["route_agreement_maxrel"] <= 1e-6)
        summ[key] = g
        print(key, json.dumps({k: v for k, v in g.items() if k not in ("G5_worst_point", "degenerate_points")}), flush=True)
    jsave(os.path.join(HERE, "h2n1_point.json"), summ)


# ============================================================================================= per-l spectra route (ii)(b)
def mpf_list(a): return [mp.mpf(float(v)) for v in a]


def tridiag(rf, rc, af, ac, l, inner):
    """V3X tridiag() (v3x_w4c_health.py lines 368-380, ee4210e959), copied unchanged."""
    n = len(rc)
    d = [mp.mpf(0)] * n; e = [mp.mpf(0)] * (n - 1)
    for k in range(1, n):
        c = af[k] * rf[k] ** 2 / (rc[k] - rc[k - 1])
        d[k - 1] += c; d[k] += c; e[k - 1] -= c
    d[n - 1] += af[n] * rf[n] ** 2 / (rf[n] - rc[n - 1])
    if inner == "dirichlet":
        d[0] += af[0] * rf[0] ** 2 / (rc[0] - rf[0])
    for i in range(n):
        d[i] += ac[i] * l * (l + 1) * (rf[i + 1] - rf[i])
    return d, e


def tri_inv(d, e):
    """V3X tri_inv() (lines 383-401), copied unchanged."""
    n = len(d)
    Minv = mp.matrix(n, n)
    for j in range(n):
        cp = [mp.mpf(0)] * n; dp = [mp.mpf(0)] * n
        for i in range(n):
            a_ = e[i - 1] if i > 0 else 0
            den = d[i] - (a_ * cp[i - 1] if i > 0 else 0)
            cp[i] = (e[i] / den) if i < n - 1 else 0
            rhs = (1 if i == j else 0) - (a_ * dp[i - 1] if i > 0 else 0)
            dp[i] = rhs / den
        xs = [mp.mpf(0)] * n
        xs[n - 1] = dp[n - 1]
        for i in range(n - 2, -1, -1):
            xs[i] = dp[i] - cp[i] * xs[i + 1]
        for i in range(n):
            Minv[i, j] = xs[i]
    return Minv


def grid_r(r_in, r_out, nd):
    """V3X grid_r() (lines 486-489), copied unchanged."""
    nc = int(round(math.log10(r_out / r_in) * nd))
    xf = np.linspace(math.log(r_in), math.log(r_out), nc + 1)
    return np.exp(xf), np.exp(0.5 * (xf[1:] + xf[:-1]))


def interp_rho(rn, prof, rq):
    """V3X interp_rho() (lines 492-495), copied unchanged."""
    if np.all(prof > 0):
        return np.exp(np.interp(np.log(rq), np.log(rn), np.log(prof)))
    return np.interp(np.log(rq), np.log(rn), prof)


def spectrum_theta(rho_f, rho_c, rf, rc, l, gcell, M, inner, dps, mu2=0.0, nlow=5, p9=True):
    """H2N1: V3X spectrum() generalised to a per-cell stiffness gcell_i = gamma Theta_i, and the P9 operator.
    Returns lambda_min(A-hat), lambda_min(V) (mu = 0), omega^2 (mu = 0, lowest nlow), and at P9 the spectrum summary."""
    with mp.workdps(dps):
        rf = mpf_list(rf); rc = mpf_list(rc); af = mpf_list(rho_f); ac = mpf_list(rho_c); gc = mpf_list(gcell)
        n = len(rc)
        Vol = [(rf[i + 1] ** 3 - rf[i] ** 3) / 3 for i in range(n)]
        sq = [mp.sqrt(v) for v in Vol]
        dA, eA = tridiag(rf, rc, af, ac, l, inner)
        dL, eL = tridiag(rf, rc, [mp.mpf(1)] * (n + 1), [mp.mpf(1)] * n, l, inner)
        dA = [dA[i] / Vol[i] for i in range(n)]; eA = [eA[i] / (sq[i] * sq[i + 1]) for i in range(n - 1)]
        dL = [dL[i] / Vol[i] for i in range(n)]; eL = [eL[i] / (sq[i] * sq[i + 1]) for i in range(n - 1)]
        M = mp.mpf(M)
        Ad = mp.matrix(n, n)
        for i in range(n):
            Ad[i, i] = dA[i]
            if i < n - 1: Ad[i, i + 1] = eA[i]; Ad[i + 1, i] = eA[i]
        evA = sorted(mp.eigsy(Ad, eigvals_only=True))
        Linv = tri_inv(dL, eL); Linv = (Linv + Linv.T) / 2
        V = Linv * (M - 1)
        for i in range(n):
            V[i, i] += gc[i]
        V = (V + V.T) / 2
        evV = sorted(mp.eigsy(V, eigvals_only=True))
        out = dict(n=n, A_min=mp.nstr(evA[0], 20), A_pd=bool(evA[0] > 0), V_min=mp.nstr(evV[0], 20), V_max=mp.nstr(evV[-1], 12),
                   V_pd=bool(evV[0] > 0), gmin=mp.nstr(min(gc), 12),
                   V_ge_gmin=bool(evV[0] >= min(gc) * (1 - mp.mpf(10) ** -12)))

        def omega2(Vm):
            if evA[0] > 0:
                l0 = [mp.mpf(0)] * n; l1 = [mp.mpf(0)] * (n - 1)
                for i in range(n):
                    v = dA[i] - (l1[i - 1] ** 2 if i > 0 else 0)
                    l0[i] = mp.sqrt(v)
                    if i < n - 1:
                        l1[i] = eA[i] / l0[i]
                Lm = mp.matrix(n, n)
                for i in range(n):
                    Lm[i, i] = l0[i]
                    if i < n - 1: Lm[i + 1, i] = l1[i]
                C = Lm.T * Vm * Lm
                C = (C + C.T) / 2
                return sorted(mp.eigsy(C, eigvals_only=True)), "cholesky"
            # inertia route (V3X): V^1/2 A V^1/2, V positive definite
            Ev, Q = mp.eigsy(Vm)
            if min(Ev) <= 0:
                return None, "none"
            Sh = Q * mp.diag([mp.sqrt(v) for v in Ev]) * Q.T
            return sorted(mp.eigsy(Sh * Ad * Sh, eigvals_only=True)), "inertia"

        w0, route = omega2(V)
        if w0 is not None:
            out["omega2_low"] = [mp.nstr(v, 20) for v in w0[:nlow]]
            out["_w0_full"] = [mp.nstr(v, dps) for v in w0[:nlow]]   # H2N1 D3: full precision for K3
            out["omega2_min"] = mp.nstr(w0[0], 20); out["omega2_max"] = mp.nstr(w0[-1], 12)
            out["all_positive"] = bool(w0[0] > 0); out["n_negative"] = int(sum(1 for v in w0 if v < 0)); out["route"] = route
        else:
            out["all_positive"] = False; out["route"] = route
        if p9 and mu2 > 0:
            mu2m = mp.mpf(mu2)
            Yinv = Linv * M
            for i in range(n):
                Yinv[i, i] += gc[i]
            Ym = mp.inverse(Yinv)
            for i in range(n):
                Ym[i, i] += mu2m
            V9 = mp.inverse(Ym) - Linv
            V9 = (V9 + V9.T) / 2
            ev9 = sorted(mp.eigsy(V9, eigvals_only=True))
            w9, route9 = omega2(V9) if evA[0] > 0 else (None, "none")
            out["P9"] = dict(V_min=mp.nstr(ev9[0], 15), V_n_negative=int(sum(1 for v in ev9 if v < 0)))
            if w9 is not None:
                out["P9"].update(omega2_min=mp.nstr(w9[0], 15), omega2_max=mp.nstr(w9[-1], 12),
                                 n_negative=int(sum(1 for v in w9 if v < 0)), n=n,
                                 upper_half_min=mp.nstr(w9[n // 2], 12),
                                 omega2_low=[mp.nstr(v, 12) for v in w9[:nlow]])
        return out


def domain_profiles(foot, bgname, nd, bracket, noscreen=False, theta_sign=1.0):
    """rho at faces / centres, per-cell gamma Theta, M for one case. Returns rf, rc, rho_f, rho_c, gcell, M, mu2."""
    if bgname == "B3":
        B = bg_B3(foot, noscreen=noscreen); Bs = bg_B3(foot)
        Lam = float(Bs["Lam"]); r = B["r"]; dom = r <= Lam * (1 + 1e-12)
        rho, vm = B["rho"], B["vm"]
        rho_lo = rho[dom].min(axis=1) + float(B["rgal_lo"]); rho_hi = rho[dom].max(axis=1) + float(B["rgal_hi"])
        Mlo = float(1 + vm[dom].min()); Mhi = float((1 + vm[dom].max()) ** 2)
        rf, rc = grid_r(1e-4, Lam, nd)
        prof = rho_lo if bracket == "lo" else rho_hi
        rho_f, rho_c = interp_rho(r[dom], prof, rf), interp_rho(r[dom], prof, rc)
        gam = 0.0 if noscreen else Lam ** 2 / 2
        b = b_B3(foot)
        th_c = theta_of_q(rho_c / b) if not noscreen else np.ones_like(rho_c)
        gcell = theta_sign * gam * th_c
        mu2 = (MU_K * float(Bs["rM"])) ** 2
        return rf, rc, rho_f, rho_c, gcell, (Mlo if bracket == "lo" else Mhi), mu2, dict(qmin=float((rho_c / b).min()))
    which = bgname
    S = bg_lsb1(foot, which, 1000)
    slo, shi = (1e-2, 1e4) if which == "B4" else (1.0, 1e6)
    sm, Zm = S["smid"], S["Zm"]; Ym = np.abs(0.5 * (S["Y"][1:] + S["Y"][:-1])); Zb = float(S["Zb"])
    rf, rc = grid_r(slo, shi, nd)
    sel = (sm >= slo / 2) & (sm <= shi * 2)
    rho_f, rho_c = interp_rho(sm[sel], Zm[sel], rf), interp_rho(sm[sel], Zm[sel], rc)
    Yc = np.interp(np.log(rc), np.log(sm[sel]), Ym[sel])
    dsel = (sm >= slo) & (sm <= shi)
    Mlo = float((1 / (1 - Ym[dsel])).min()); Mhi = float((1 / (1 - Ym[dsel]) ** 2).max())
    gcell = theta_sign * 0.5 * theta_of_q(rho_c / Zb)
    mu2 = (MU_K * float(S["Lpc"]) * PC) ** 2
    return rf, rc, rho_f, rho_c, gcell, (Mlo if bracket == "lo" else Mhi), mu2, dict(qmin=float((rho_c / Zb).min()),
                                                                                      qmax=float((rho_c / Zb).max()))


def run_case(foot, bgname, nd, l, bracket, dps=30, noscreen=False, theta_sign=1.0, p9=True, tag=""):
    key = f"{foot}|{bgname}|nd{nd}|l{l}|{bracket}|dps{dps}{'|noscreen' if noscreen else ''}{'|negtheta' if theta_sign < 0 else ''}{tag}"
    p = os.path.join(CK, "spec_" + key.replace("|", "_") + ".json")
    if os.path.exists(p):
        return jload(p)
    t1 = time.time()
    rf, rc, rho_f, rho_c, gcell, M, mu2, info = domain_profiles(foot, bgname, nd, bracket, noscreen, theta_sign)
    o = spectrum_theta(rho_f, rho_c, rf, rc, l, gcell, M, "neumann", dps, mu2=mu2, p9=p9)
    o.update(key=key, M=M, mu2=mu2, seconds=round(time.time() - t1, 1), **info)
    jsave(p, o)
    print(key, f"{o['seconds']} s", "A_min", o["A_min"][:10], "V_min", o["V_min"][:10], "w2min", o.get("omega2_min", "-")[:12],
          "P9 neg", o.get("P9", {}).get("n_negative"), flush=True)
    return o


K3_ONLY = False


def stage_spec(foot):
    # K3 first (uniform ball through the per-cell path)
    k3 = []
    for nd in (8, 12, 16):
        rf, rc = grid_r(1e-6, 1.0, nd)
        for l in (0, 1):
            o = spectrum_theta(np.ones(len(rf)), np.ones(len(rc)), rf, rc, l, 0.5 * np.ones(len(rc)), 2.0, "neumann", 40, p9=False, nlow=5)
            with mp.workdps(40):
                n = len(rc); rfm, rcm = mpf_list(rf), mpf_list(rc)
                Vol = [(rfm[i + 1] ** 3 - rfm[i] ** 3) / 3 for i in range(n)]
                dL, eL = tridiag(rfm, rcm, [mp.mpf(1)] * (n + 1), [mp.mpf(1)] * n, l, "neumann")
                sq = [mp.sqrt(v) for v in Vol]
                Lh = mp.matrix(n, n)
                for i in range(n):
                    Lh[i, i] = dL[i] / Vol[i]
                    if i < n - 1: Lh[i, i + 1] = Lh[i + 1, i] = eL[i] / (sq[i] * sq[i + 1])
                lam = sorted(mp.eigsy(Lh, eigvals_only=True))
                pred = [1 + 0.5 * v for v in lam[:5]]
                dev = max(abs(mp.mpf(a_) / b_ - 1) for a_, b_ in zip(o["_w0_full"], pred))
            k3.append(dict(nd=nd, l=l, max_rel_dev=mp.nstr(dev, 3)))
    jsave(os.path.join(CK, f"K3_{foot}.json"), k3)
    print("K3", foot, k3, flush=True)
    if K3_ONLY: return
    for bgname, brs in (("B3", ("lo", "hi")), ("B4", ("lo", "hi")), ("B5", ("lo", "hi"))):
        for nd in (16, 20, 24):
            for l in range(9):
                for br in brs:
                    if STOP["flag"]: sys.exit(3)
                    run_case(foot, bgname, nd, l, br)


def stage_twins(foot):
    for nd in (16, 20, 24):
        for l in range(5):
            for br in ("lo", "hi"):
                if STOP["flag"]: sys.exit(3)
                run_case(foot, "B3", nd, l, br, noscreen=True, p9=False)
    for nd in (16, 20, 24):
        for l in range(1, 9):
            if STOP["flag"]: sys.exit(3)
            run_case(foot, "B4", nd, l, "lo", theta_sign=-1.0, p9=False)


def stage_prec(foot):
    for bgname in ("B3", "B4", "B5"):
        for l in (1, 8):
            for dps in (30, 40):
                run_case(foot, bgname, 16, l, "lo", dps=dps)


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "bg": stage_bg()
    elif st == "point": stage_point()
    elif st == "spec": stage_spec(sys.argv[2])
    elif st == "k3": K3_ONLY = True; stage_spec(sys.argv[2])
    elif st == "twins": stage_twins(sys.argv[2])
    elif st == "prec": stage_prec(sys.argv[2])
    elif st == "time":
        foot = sys.argv[2]; bgname = sys.argv[3]; nd = int(sys.argv[4])
        t1 = time.time(); o = run_case(foot, bgname, nd, 1, "lo", tag="|timing"); print(time.time() - t1)
    else:
        sys.exit("stage?")
