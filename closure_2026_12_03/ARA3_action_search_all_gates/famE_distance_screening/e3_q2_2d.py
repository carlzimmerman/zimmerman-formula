#!/usr/bin/env python3
"""famE / e3_q2_2d.py -- G1, first calculation: the Sun in the Galactic field, solved in 2-D with the anomaly carried by a
second field whose operator is stiffened by a family-E screen. Built from ARA2's q2_aqual_new.py (copied, not edited there):
same finite volumes on (s = ln r, theta), same outer boundary (the point mass's linear external-field response), same
Legendre machinery; new: the unknown is the anomaly field phi = Phi - Phi_N with Phi_N = -1/r - y_N,e z analytic, the
equation is
    div[ (mu(|grad Phi|) 1 + Z_s) grad phi ] = div[ (1 - mu(|grad Phi|)) grad Phi_N ],
i.e. div[mu grad Phi + Z_s grad phi] = 4 pi G rho (Z_s = 0 is one-field AQUAL with Arm A's kernel exactly), Z_s = Z - 1 the
member's diagonal screening tensor around the Sun (e_screens.py), and the inner boundary is moved to 2e-4 r_M (1.5-1.6 AU)
with a Dirichlet-to-Neumann map taken from each Legendre mode's regular solution of the member's own 1-D operator.
Units G M = a0 = 1. Q2 at Saturn: the l = 2 part phi_2(r) of the anomaly, q_force = phi_2'(r)/r, q_pot = 2 phi_2/r^2 (both
equal q_zz = 2 c2 for a harmonic tide), |Q2| = (3/2) max(|q|) a0^(3/2)/sqrt(G M_sun).

This (*)-form is the operator the lead asked for. Its status as a theory is graded in RESULT.md (G0): with the screen it has
no action with universal coupling; for the Galileon and k-mouflage members the tensor is the exact linearisation of their
own actions about the Sun's background, so the Saturn tide computed here is theirs when the screen sits inside 0.3 r_M.

Checks:
 C1  Newton (mu = 1): q = 0.
 C2  screen off, canonical, eta = 1.8995: |q_zz| = ARA2's 0.2705 within 3 %; alt eta = 1.5718: 0.2289 within 3 %.
 C3  screen off at half resolution: within 2 %.
 C4  screened runs: the 2-D Saturn transfer agrees with the 1-D transfer (e2) within 15 % when r_s <= 0.04 r_M.
Twin (--twin): the screen's transverse stiffness is dropped on the theta faces (Z_perp - 1 -> 0); C4 must fail. (A first
twin, the unscreened exponents l in the inner Dirichlet-to-Neumann map, did NOT bite: an inner-boundary error excites only the
singular inner solution, which dies before Saturn; recorded in RESULT.md.)
"""
import json
import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spl
from numpy.polynomial import legendre as npleg

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import e_screens as S  # noqa: E402

TWIN = "--twin" in sys.argv
QUICK = "--quick" in sys.argv
G_SI, M_SUN = 6.67430e-11, 1.98892e30
GM_SUN = G_SI * M_SUN
AU = 1.495978707e11
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
GEXT = 1.778e-10
PARK = 5.2e-27
R_SAT = 9.58
ARA2Q = {"canonical": 0.2705, "alt": 0.22886}
CHECKS = []


def check(label, ok, detail=""):
    CHECKS.append((label, bool(ok), detail))
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}  {detail}", flush=True)


# ------------------------------------------------------------------ kernel (ARA2's closed form, vectorised bisection)
def mu_of_x(x):
    x = np.asarray(x, float)
    out = np.ones_like(x)
    small = x < 1e-12
    out[small] = x[small]
    big = x > 4.0e3
    m = ~(small | big)
    xm = x[m]
    lo = np.zeros_like(xm) + 1e-300
    hi = np.ones_like(xm) * (1 - 1e-16)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        f = np.log1p(-mid) ** 2 / mid - xm
        lo = np.where(f < 0, mid, lo)
        hi = np.where(f >= 0, mid, hi)
    out[m] = 0.5 * (lo + hi)
    return out


def mu_newton(x):
    return np.ones_like(np.asarray(x, float))


def nu(y):
    return 1.0 / (-np.expm1(-np.sqrt(y)))


def y_N_of_eta(eta):
    lo, hi = 1e-9, eta
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid * nu(mid) < eta:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def dlnmu_dlnx(mufun, x, h=1e-5):
    a = float(mufun(np.array([x * (1 + h)]))[0])
    b = float(mufun(np.array([x * (1 - h)]))[0])
    return (math.log(a) - math.log(b)) / (math.log(1 + h) - math.log(1 - h))


# ------------------------------------------------------------------ grid
class Grid:
    def __init__(self, rin=2e-4, rout=1000.0, ns=400, nt=64, lmax=20):
        self.sf = np.linspace(math.log(rin), math.log(rout), ns + 1)
        self.s = 0.5 * (self.sf[1:] + self.sf[:-1])
        self.ds = self.sf[1] - self.sf[0]
        self.r, self.rf = np.exp(self.s), np.exp(self.sf)
        self.tf = np.linspace(0, math.pi, nt + 1)
        self.cf = np.cos(self.tf)
        self.t = 0.5 * (self.tf[1:] + self.tf[:-1])
        self.c = np.cos(self.t)
        self.vol_c = self.cf[:-1] - self.cf[1:]
        self.ns, self.nt, self.lmax = ns, nt, lmax
        self.P = np.array([npleg.legval(self.c, [0] * l + [1]) for l in range(lmax + 1)])
        w = self.vol_c
        Pt = []
        for l in range(lmax + 1):
            v = self.P[l].copy()
            for q in Pt:
                v -= (np.sum(w * v * q) / np.sum(w * q * q)) * q
            v *= math.sqrt((2.0 / (2 * l + 1)) / np.sum(w * v * v))
            Pt.append(v)
        self.Pt = np.array(Pt)


def gradPhiN(r, c, yNe):
    """components (d/dr, (1/r) d/dtheta) of Phi_N = -1/r - yNe r cos(theta)."""
    s_ = np.sqrt(np.maximum(1 - c * c, 0))
    return 1.0 / r ** 2 - yNe * c, yNe * s_


def face_fields(Gd, phi, yNe):
    """|grad Phi| at radial faces (interior) and theta faces, and grad Phi_N there."""
    r, c = Gd.r[:, None], Gd.c[None, :]
    # radial faces
    rf = Gd.rf[1:-1][:, None]
    dphi_ds = (phi[1:, :] - phi[:-1, :]) / Gd.ds
    dphi_dt = np.gradient(phi, Gd.t, axis=1)
    dphi_dt_f = 0.5 * (dphi_dt[1:, :] + dphi_dt[:-1, :])
    gNr, gNt = gradPhiN(rf, c, yNe)
    Gr = gNr + dphi_ds / rf
    Gt = gNt + dphi_dt_f / rf
    gr_mag = np.hypot(Gr, Gt)
    # theta faces
    tf_ = Gd.tf[1:-1][None, :]
    cf_ = np.cos(tf_)
    dphi_dth = (phi[:, 1:] - phi[:, :-1]) / (Gd.t[1] - Gd.t[0])
    dphi_dsc = np.gradient(phi, Gd.s, axis=0)
    dphi_ds_t = 0.5 * (dphi_dsc[:, 1:] + dphi_dsc[:, :-1])
    gNr2, gNt2 = gradPhiN(r, cf_, yNe)
    Gr2 = gNr2 + dphi_ds_t / r
    Gt2 = gNt2 + dphi_dth / r
    gt_mag = np.hypot(Gr2, Gt2)
    return gr_mag, gt_mag, (gNr, gNt2)


def outer_phi(Gd, eta, yNe, mufun):
    mu_e = float(mufun(np.array([eta]))[0])
    L_e = dlnmu_dlnx(mufun, eta)
    R = Gd.rf[-1]
    c = Gd.c
    rho2, z2 = R * R * (1 - c * c), (R * c) ** 2
    phi1 = -1.0 / (mu_e * math.sqrt(1 + L_e) * np.sqrt(rho2 + z2 / (1 + L_e)))
    Phi_out = -eta * R * c + phi1
    PhiN_out = -1.0 / R - yNe * R * c
    return Phi_out - PhiN_out, mu_e


def dtn_matrix(Gd, kappa):
    w = Gd.vol_c
    proj = np.array([(2 * l + 1) / 2.0 * Gd.Pt[l] * w for l in range(Gd.lmax + 1)])
    return sum(kappa[l] * np.outer(Gd.Pt[l], proj[l]) for l in range(Gd.lmax + 1))


def inner_kappa(Gd, Zf_scaled, rs, twin=False):
    """d ln f_l / d ln r at r_in from the member's regular mode solution (screen radius rs in r_M units)."""
    kap = []
    for l in range(Gd.lmax + 1):
        if Zf_scaled is None or twin or l == 0:
            kap.append(float(l))
            continue
        x_in = Gd.rf[0] / rs
        r_, f_, fp_, _, _ = S.mode_solution(Zf_scaled, l, rmin=min(1e-6, 1e-3 * x_in), rmax=max(10.0, 10 * x_in))
        fi = np.interp(math.log(x_in), np.log(r_), f_)
        fpi = np.interp(math.log(x_in), np.log(r_), fp_)
        kap.append(float(x_in * fpi / fi))
    return np.array(kap)


def assemble(Gd, mur, mut, Zr_f, Zt_f, Zr_in, phi_out, mu_out, Kmat, gN, yNe_g=(0.0,)):
    ns, nt = Gd.ns, Gd.nt
    N = ns * nt
    idx = np.arange(N).reshape(ns, nt)
    vc = Gd.vol_c[None, :]
    gNr_f, gNt_f = gN
    # radial interior faces between i and i+1
    Ar = Gd.rf[1:-1][:, None] * (mur + Zr_f[:, None]) * vc / Gd.ds
    # known source flux through radial faces: (1 - mu) dPhi_N/dr * r^2 dc  (per unit d(phi angle))
    Sr = (1 - mur) * gNr_f * Gd.rf[1:-1][:, None] ** 2 * vc
    # theta faces between j and j+1 (flux oriented +c): F = -(mu+Z) (1-c^2) d/dc ... r ds ; use dphi/dc via centres
    sinf = np.sin(Gd.tf[1:-1])
    dc = Gd.c[1:] - Gd.c[:-1]
    Bt = Gd.r[:, None] * (sinf ** 2)[None, :] * (mut + Zt_f[:, None]) * Gd.ds / dc[None, :]
    # source flux through theta faces, oriented +c: (1-mu) * (dPhi_N . e_c-direction); e_c = -e_theta / sin
    St = (1 - mut) * (-gNt_f / sinf[None, :]) * (sinf ** 2)[None, :] * Gd.r[:, None] ** 2 * Gd.ds
    rows, cols, vals = [], [], []
    rhs = np.zeros((ns, nt))
    diag = np.zeros((ns, nt))
    # radial couplings
    a = Ar
    rows.append(idx[:-1].ravel()); cols.append(idx[1:].ravel()); vals.append(a.ravel())
    rows.append(idx[1:].ravel()); cols.append(idx[:-1].ravel()); vals.append(a.ravel())
    diag[:-1] -= a
    diag[1:] -= a
    rhs[:-1] += Sr          # outward flux of V = (1 - mu) grad Phi_N through each cell's faces (equation: out-flux balance)
    rhs[1:] -= Sr
    # theta couplings: cell j gets +F(face j-1/2 side of higher c) ... flux balance in c
    b = -Bt
    rows.append(idx[:, 1:].ravel()); cols.append(idx[:, :-1].ravel()); vals.append(b.ravel())
    rows.append(idx[:, :-1].ravel()); cols.append(idx[:, 1:].ravel()); vals.append(b.ravel())
    diag[:, 1:] -= b
    diag[:, :-1] -= b
    # source through theta faces: face between j and j+1 is the lower-c side of j, upper-c side of j+1
    rhs[:, :-1] -= St       # face j+1/2 is the lower-c face of cell j (outward = -c) and the upper-c face of cell j+1
    rhs[:, 1:] += St
    # outer Dirichlet (half cell)
    ao = Gd.rf[-1] * mu_out * Gd.vol_c / (0.5 * Gd.ds)
    diag[-1] -= ao
    rhs[-1] -= ao * phi_out
    R = Gd.rf[-1]
    rhs[-1] += (1 - mu_out) * (1.0 / R ** 2 - yNe_g[0] * Gd.c) * R ** 2 * Gd.vol_c
    rows.append(idx.ravel()); cols.append(idx.ravel()); vals.append(diag.ravel())
    A = sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    # inner face: flux into cell 0 from below = r_in (1 + Z) (dphi/ds)_face area, (dphi/ds)_face = Kmat phi_0
    rin = Gd.rf[0]
    Ain = -(rin * Zr_in * Gd.vol_c)[:, None] * Kmat
    A = A + sps.csr_matrix((Ain.ravel(), (np.repeat(idx[0], nt), np.tile(idx[0], nt))), shape=(N, N))
    return A, rhs.ravel()


def solve(Gd, mufun, eta, Zf=None, rs=1.0, tol=1e-10, itmax=300, relax=0.7, twin=False):
    yNe = y_N_of_eta(eta) if mufun is mu_of_x else eta
    phi_out, mu_e = outer_phi(Gd, eta, yNe, mufun)
    if Zf is None:
        Zr_f = np.zeros(Gd.ns - 1)
        Zt_f = np.zeros(Gd.ns)
        Zr_in = 1.0
    else:
        zr, _ = Zf(Gd.rf[1:-1] / rs)
        _, zt = Zf(Gd.r / rs)
        Zr_f, Zt_f = zr - 1, (0 * zt if twin else zt - 1)
        Zr_in = float(Zf(np.array([Gd.rf[0] / rs]))[0][0])
    kap = inner_kappa(Gd, Zf, rs, False)
    M = dtn_matrix(Gd, kap)
    Kmat = M @ np.linalg.inv(np.eye(Gd.nt) + 0.5 * Gd.ds * M)
    r, c = Gd.r[:, None], Gd.c[None, :]
    phi = -(eta - yNe) * r * c
    du = 1.0
    for it in range(itmax):
        gr_mag, gt_mag, gN = face_fields(Gd, phi, yNe)
        mur, mut = mufun(np.maximum(gr_mag, 1e-300)), mufun(np.maximum(gt_mag, 1e-300))
        A, rhs = assemble(Gd, mur, mut, Zr_f, Zt_f, Zr_in, phi_out, mu_e, Kmat, gN, (yNe,))
        new = spl.spsolve(A.tocsc(), rhs).reshape(Gd.ns, Gd.nt)
        du = np.max(np.abs(new - phi)) / max(1.0, np.max(np.abs(new)))
        phi = (1 - relax) * phi + relax * new
        if du < tol:
            break
    return phi, it, du, yNe


def l2_profile(Gd, phi):
    return 2.5 * (phi * Gd.Pt[2][None, :] * Gd.vol_c[None, :]).sum(1)


def q_at(Gd, phi, r_eval):
    a2 = l2_profile(Gd, phi)
    s = Gd.s
    se = math.log(r_eval)
    da = np.gradient(a2, s)
    a = float(np.interp(se, s, a2))
    dads = float(np.interp(se, s, da))
    q_force = dads / r_eval ** 2          # (1/r) d a2/dr = (1/r^2) d a2/ds
    q_pot = 2 * a / r_eval ** 2
    return q_force, q_pot


def q_unscreened(Gd, phi, rfit=(1e-3, 0.05)):
    a2 = l2_profile(Gd, phi)
    sel = (Gd.r > rfit[0]) & (Gd.r < rfit[1])
    c2, icpt = np.polyfit(Gd.r[sel] ** 2, a2[sel], 1)
    return 2 * c2


def Q2_SI(q, a0):
    return 1.5 * abs(q) * a0 ** 1.5 / math.sqrt(GM_SUN)


def main():
    t0 = time.time()
    print("e3_q2_2d.py -- 2-D Sun-in-Galactic-field solve with a family-E screen on the anomaly field" + (" [TWIN]" if TWIN else ""))
    out = {"twin": TWIN, "controls": {}, "runs": []}
    Gd = Grid()
    # C1 Newton
    phi, it, du, _ = solve(Gd, mu_newton, 2.0)
    qN = q_unscreened(Gd, phi)
    check("C1 Newton (mu = 1): q = 0", abs(qN) < 1e-6, f"q = {qN:.2e}")
    base = {}
    for foot, a0 in A0.items():
        eta = GEXT / a0
        phi, it, du, yNe = solve(Gd, mu_of_x, eta)
        q0 = q_unscreened(Gd, phi)
        qf, qp = q_at(Gd, phi, R_SAT * AU / math.sqrt(GM_SUN / a0))
        base[foot] = (q0, qf, qp)
        rel = abs(abs(q0) / ARA2Q[foot] - 1)
        check(f"C2 screen off, {foot} eta = {eta:.4f}: |q_zz| = ARA2 {ARA2Q[foot]} within 3 %", rel < 0.03,
              f"{abs(q0):.4f} ({100*rel:.2f} %), {it} it, change {du:.0e}; at Saturn force/pot {qf:.4f}/{qp:.4f}")
        out["controls"][foot] = {"q_zz_unscreened": q0, "q_force_Saturn": qf, "q_pot_Saturn": qp, "y_N_e": yNe}
    Gh = Grid(ns=200, nt=32, lmax=12)
    phih, _, _, _ = solve(Gh, mu_of_x, GEXT / A0["canonical"])
    qh = q_unscreened(Gh, phih)
    relh = abs(qh / base["canonical"][0] - 1)
    check("C3 screen off at half resolution within 2 %", relh < 0.02, f"{abs(qh):.4f} vs {abs(base['canonical'][0]):.4f} ({100*relh:.2f} %)")
    out["controls"]["half_res_qzz"] = qh

    members = {
        "E1c cubic Galileon": (S.Z_galileon, [30.0, 100.0, 300.0, 1000.0, 3000.0]),
        "E2 k-mouflage m=1": (lambda x: S.Z_kmouflage(x, 1.0), [10.0, 30.0, 100.0, 1000.0]),
        "E3 isotropic n=3/2": (lambda x: S.Z_isotropic(x, 1.5), [30.0, 100.0, 300.0, 1000.0, 3000.0]),
        "E3 isotropic n=2": (lambda x: S.Z_isotropic(x, 2.0), [30.0, 100.0, 300.0, 1000.0]),
    }
    if QUICK:
        members = {k: (v[0], v[1][:2]) for k, v in members.items()}
    print()
    print(f"  {'member':22s} {'foot':9s} {'r_s AU':>7s} {'r_s/r_M':>8s} {'T2 2-D':>8s} {'T2 1-D':>8s} {'|Q2| s^-2':>10s} {'/Park':>7s}")
    c4 = []
    for name, (Zf, rlist) in members.items():
        for foot, a0 in A0.items():
            rM_AU = math.sqrt(GM_SUN / a0) / AU
            eta = GEXT / a0
            rsat = R_SAT / rM_AU
            q0 = base[foot][0]
            for rs_AU in rlist:
                rs = rs_AU / rM_AU
                if float(Zf(np.array([Gd.rf[0] / rs]))[0][0]) > 1e11:
                    continue
                phi, it, du, _ = solve(Gd, mu_of_x, eta, Zf=Zf, rs=rs, twin=TWIN)
                qf, qp = q_at(Gd, phi, rsat)
                qg = max(abs(qf), abs(qp))
                T2_2d = qg / abs(q0)
                tf, tp, _, _ = S.transfer(Zf, 2, np.array([rsat / rs]))
                T2_1d = max(abs(tf[0]), abs(tp[0]))
                Q2 = Q2_SI(qg, a0)
                row = {"member": name, "footing": foot, "r_s_AU": rs_AU, "r_s_over_rM": rs, "T2_2d": T2_2d, "T2_1d": T2_1d,
                       "q_force": qf, "q_pot": qp, "Q2_abs": Q2, "over_Park": Q2 / PARK, "iterations": it, "last_change": du}
                out["runs"].append(row)
                if rs <= 0.04:
                    c4.append(abs(T2_2d / T2_1d - 1))
                print(f"  {name:22s} {foot:9s} {rs_AU:7.0f} {rs:8.4f} {T2_2d:8.4f} {T2_1d:8.4f} {Q2:10.3e} {Q2/PARK:7.3f}"
                      f"   ({it} it, change {du:.0e})", flush=True)
    check("C4 screened 2-D Saturn transfer agrees with the 1-D transfer within 15 % (r_s <= 0.04 r_M)",
          len(c4) > 0 and max(c4) < 0.15, f"worst relative difference {max(c4) if c4 else float('nan'):.3f} over {len(c4)} runs")
    nf = sum(1 for _, ok, _ in CHECKS if not ok)
    out["checks"] = [{"label": l_, "pass": o_, "detail": d_} for l_, o_, d_ in CHECKS]
    out["runtime_s"] = time.time() - t0
    json.dump(out, open(os.path.join(HERE, "e3_q2_2d_TWIN.json" if TWIN else "e3_q2_2d.json"), "w"), indent=1, default=float)
    print(f"\ne3_q2_2d: {len(CHECKS)-nf}/{len(CHECKS)} checks pass; runtime {time.time()-t0:.0f} s")
    return 1 if nf else 0


if __name__ == "__main__":
    sys.exit(main())
