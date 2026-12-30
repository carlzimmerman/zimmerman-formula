#!/usr/bin/env python3
"""D11: the projected convergence of the D03 edge, its ring amplitude, and the two falsifiers.

WHAT THIS COMPUTES (all from the exact static solution of FROZEN_CRITERIA.md section 1)
---------------------------------------------------------------------------------------
* the cold halo of the free boundary:  M_c(<r) = M g_c/g_N, truncated at r_edge, and its
  volume density rho_c = (1/4piG)(2 g_c/r + dg_c/dr);
* the projected convergence  Sigma(R) = Sigma_b (exponential disc) + Sigma_c (line of sight
  through rho_c) + Sigma_ring (R2's sharp delta-shell, carried as a testable ALTERNATIVE);
* kappa(R), DeltaSigma(R), the break radius, and the ring amplitude in M_sun/pc^2;
* the mass fraction in the outermost 1% / 10% of r_edge (A_ring: R2's ring would need ~1);
* the two observational grades, computed in the record's OWN machinery:
    - WLS1's far/near light ratio Q (45-300 kpc near, 300-1000 kpc far) and EVP1 part 6's
      grade p6 = |zs|/2, using closure_2026_12_28/EVP1's response matrices;
    - EVP1 part 7's chi-square L.krr(m) against the line 73.68;
  for five models, both footings separately, never pooled.

Usage:  python3 -B -W ignore w1_d11_light_and_ring.py
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
from common_w1 import (A0, D0, D_of_g, EPS, FOOTINGS, G_SI, GK, H0, KPC, MPC,
                       OMEGA_L, OMEGA_M, C, E_of_D, disc_gN_exact, g_from_gN,
                       gN_of_D, header, write_json)

EVP1 = os.path.join(REPO, "closure_2026_12_28", "EVP1_every_part_at_once")

MSUN = 1.98847e30
PC = 3.0856775814913673e16
MASSES = (1e9, 1e10, 1e11)
RD_FID = lambda Mb: 3.0 * (Mb / 1e10) ** 0.3


# ------------------------------------------------------------------ cosmology
def E_z(z):
    return math.sqrt(OMEGA_M * (1 + z) ** 3 + OMEGA_L)


def comoving_Mpc(z, n=400):
    """Flat LCDM comoving distance in Mpc (H0 = 67.4 km/s/Mpc)."""
    zs = np.linspace(0.0, z, n + 1)
    f = 1.0 / np.array([E_z(x) for x in zs])
    val = np.trapz(f, zs)
    return (C / 1e3 / 67.4) * val          # c/H0 in Mpc times the dimensionless integral


def sigma_crit_Msun_pc2(zl=0.2, zs=1.0):
    Dl = comoving_Mpc(zl)
    Ds = comoving_Mpc(zs)
    Dls = Ds - Dl
    sc_si = C * C / (4.0 * math.pi * G_SI) * (Ds * MPC) / ((Dl * MPC) * (Dls * MPC))
    return sc_si / (MSUN / PC ** 2)


# ------------------------------------------------------------------ the cold halo
def Mc_of_r(r, Mb, a0, eps=0.0):
    """Enclosed cold mass of the exact static solution (spherical, point-mass baryons)."""
    gN = GK * Mb / r ** 2
    g = g_from_gN(gN, a0, eps)
    gc = g - gN
    return r * r * gc / GK


def halo(Mb, a0, eps=0.0):
    gNe = gN_of_D(D0, a0, eps)
    Re = math.sqrt(GK * Mb / gNe)
    return dict(Mb=Mb, a0=a0, eps=eps, r_edge_kpc=Re,
                Mc_tot=Mc_of_r(Re, Mb, a0, eps),
                f_c=Mc_of_r(Re, Mb, a0, eps) / Mb)


def rho_c(r, Mb, a0, eps=0.0):
    """rho_c = (1/4 pi G)(1/r^2) d(r^2 g_c)/dr = (dM_c/dr)/(4 pi r^2)  [Msun/kpc^3]."""
    h = r * 1e-5
    dM = (Mc_of_r(r + h, Mb, a0, eps) - Mc_of_r(r - h, Mb, a0, eps)) / (2 * h)
    return dM / (4.0 * math.pi * r * r)


def Sigma_c(R, halo_, n=400):
    """Projected surface density of the (spherical) cold halo at impact parameter R."""
    Re = halo_["r_edge_kpc"]
    if R >= Re:
        return 0.0
    smax = math.sqrt(Re * Re - R * R)
    s = (np.arange(n) + 0.5) / n * smax
    r = np.sqrt(R * R + s * s)
    vals = np.array([rho_c(float(x), halo_["Mb"], halo_["a0"], halo_["eps"]) for x in r])
    return float(2.0 * np.sum(vals) * (smax / n))


def Sigma_ring(R, Mb, Re, f_shell):
    """R2's sharp-shell model: M_shell/(2 pi sqrt(Re^2 - R^2))."""
    t = Re * Re - R * R
    if t <= 0:
        return 0.0
    return f_shell * Mb / (2.0 * math.pi * math.sqrt(t))


def Sigma_b(R, Mb, Rd):
    return Mb / (2.0 * math.pi * Rd * Rd) * math.exp(-R / Rd)


def profile(Mb, a0, eps):
    h = halo(Mb, a0, eps)
    Rd = RD_FID(Mb)
    Re = h["r_edge_kpc"]
    Rs = np.geomspace(0.5, 3.0 * Re, 300)
    Sig_b = np.array([Sigma_b(R, Mb, Rd) for R in Rs])
    Sig_c = np.array([Sigma_c(R, h) for R in Rs])
    f_r2 = (1.0 - D0) / D0 * (1.0 - (1.0 + Re / Rd) * math.exp(-Re / Rd))
    Sig_r = np.array([Sigma_ring(R, Mb, Re, f_r2) for R in Rs])
    Sig_ex = Sig_b + Sig_c

    def dsigma(sig):
        """DeltaSigma(R) = M(<R)/(pi R^2) - Sigma(R), component by component."""
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (sig[1:] * Rs[1:] + sig[:-1] * Rs[:-1]) *
                                              np.diff(Rs))]) * 2.0 * math.pi
        return cum / (math.pi * Rs * Rs) - sig

    DS_ex = dsigma(Sig_ex)
    DS_r = dsigma(Sig_r)
    ipeak = int(np.argmax(DS_ex))
    # the break AT r_edge: log slope of DeltaSigma just inside and just outside
    def slope(R):
        i = int(np.argmin(abs(Rs - R)))
        i0, i1 = max(0, i - 2), min(len(Rs) - 2, i + 2)
        return float((math.log(DS_ex[i1]) - math.log(DS_ex[i0])) /
                     (math.log(Rs[i1]) - math.log(Rs[i0]))) if DS_ex[i0] > 0 else float("nan")
    DS_at_Re = float(DS_ex[np.argmin(abs(Rs - Re))])
    # DeltaSigma at exactly 2 r_edge from the same cumulative sum (only baryons remain there)
    cum = np.concatenate([[0.0], np.cumsum(2 * math.pi * 0.5 * (Sig_ex[1:] * Rs[1:] + Sig_ex[:-1] * Rs[:-1]) *
                                         np.diff(Rs))])
    DS_at_2Re = float(np.interp(2 * Re, Rs, cum) / (math.pi * (2 * Re) ** 2))
    # mass fractions in the outer shells of the cold halo
    rgrid = np.geomspace(1e-4 * Re, Re, 3000)
    mc = np.array([Mc_of_r(float(x), Mb, a0, eps) for x in rgrid])
    Mc_tot = mc[-1]
    A_ring = float((Mc_tot - np.interp(0.99 * Re, rgrid, mc)) / Mc_tot)
    A10 = float((Mc_tot - np.interp(0.90 * Re, rgrid, mc)) / Mc_tot)
    to_pc2 = 1e-6
    return dict(Mb=Mb, a0=a0, eps=eps, Rd_kpc=Rd, r_edge_kpc=Re, f_c=h["f_c"],
                Mc_tot=h["Mc_tot"], f_ring_R2=f_r2,
                r_break_kpc=float(Rs[ipeak]),
                DeltaSigma_peak_Msun_pc2=float(DS_ex[ipeak]) * to_pc2,
                DeltaSigma_ring_peak_Msun_pc2=float(DS_r[ipeak]) * to_pc2,
                Sigma_b_0p99_Msun_pc2=float(Sig_b[np.argmin(abs(Rs - 0.99 * Re))]) * to_pc2,
                Sigma_c_0p99_Msun_pc2=float(Sigma_c(0.99 * Re, h)) * to_pc2,
                Sigma_ring_0p99_Msun_pc2=float(Sigma_ring(0.99 * Re, Mb, Re, f_r2)) * to_pc2,
                Sigma_ring_0p9_Msun_pc2=float(Sigma_ring(0.9 * Re, Mb, Re, f_r2)) * to_pc2,
                A_ring_outer1pct=A_ring, A_outer10pct=A10,
                DeltaSigma_at_Re_Msun_pc2=DS_at_Re * to_pc2,
                DeltaSigma_at_2Re_Msun_pc2=DS_at_2Re * to_pc2,
                break_ratio_2Re_over_Re=(DS_at_2Re / DS_at_Re) if DS_at_Re else float("nan"),
                dlogDS_dlogR_inside=slope(0.9 * Re), dlogDS_dlogR_outside=slope(1.05 * Re),
                sample=[(float(Rs[i]), float(Sig_ex[i]) * to_pc2, float(DS_ex[i]) * to_pc2)
                        for i in range(0, len(Rs), 20)])


# ------------------------------------------------------------------ EVP1 / WLS1 machinery
def load_evp1():
    sys.path.insert(0, EVP1)
    import contextlib
    import io
    with contextlib.redirect_stdout(io.StringIO()):
        import evp1_lib as E
        import nwt33_lib as L
    return E, L


def model_adds(E, L, foot, eps):
    """Enclosed extra mass M_c(<r) on EVP1's own radial grids, per mass node."""
    RL = np.maximum(L.RG, 1e-9) * 1e3                       # kpc, 3000 nodes
    LI = json.load(open(os.path.join(EVP1, "evp1_light.json")))
    NODE = 10.0 ** np.array(LI["LGM"])
    EDGE = np.array(LI["EDGE"])
    a0 = A0[foot]
    def add_for(M, r, eps_):
        gNe = gN_of_D(D0, a0, eps_)
        Re = np.sqrt(GK * M / gNe)
        gN = GK * M / np.maximum(r, 1e-12) ** 2
        A_ = 1.0 - eps_
        B_ = -(eps_ * a0 + gN)
        C_ = -a0 * gN
        g = (-B_ + np.sqrt(np.maximum(B_ * B_ - 4.0 * A_ * C_, 0.0))) / (2.0 * A_)
        ratio = np.maximum((g - gN) / gN, 0.0)
        return np.where(r < Re, M * ratio, M * (D0 / (gNe / a0)))
    adds = {}
    adds["M1_law"] = E.extra(L.LMB[:, None], RL[None], dict(E.base), foot, 0.3)
    adds["M2_baryons_only"] = 0.0 * adds["M1_law"]
    for tag, e_ in (("M3_edge_eps0", 0.0), ("M4_edge_eps3", EPS)):
        A = np.zeros((len(L.LMB), len(RL)))
        for i, M in enumerate(L.LMB):
            A[i] = add_for(M, RL, e_)
        adds[tag] = A
    # R2's sharp delta-shell: zero inside, f^R2 * M outside (R2 used eps = 0 -> r_edge = 50.11 kpc)
    A5 = np.zeros((len(L.LMB), len(RL)))
    gNe0 = gN_of_D(D0, a0, 0.0)
    for i, M in enumerate(L.LMB):
        Re = math.sqrt(GK * M / gNe0)
        A5[i] = np.where(RL < Re, 0.0, (1.0 - D0) / D0 * M)
    adds["M5_R2_delta_shell"] = A5
    # coarse (7 x 23) versions for the WLS1 far/near ratio
    adds_lone = {}
    for k, A in adds.items():
        B = np.zeros((len(NODE), len(EDGE)))
        for i, M in enumerate(NODE):
            if k == "M1_law":
                v = np.atleast_1d(E.extra(np.array([M]), EDGE, dict(E.base), foot, 0.03))
                B[i] = v.reshape(-1)
            elif k == "M2_baryons_only":
                B[i] = 0.0
            elif k == "M5_R2_delta_shell":
                B[i] = np.where(EDGE < math.sqrt(GK * M / gNe0), 0.0, (1.0 - D0) / D0 * M)
            else:
                e_ = 0.0 if k == "M3_edge_eps0" else EPS
                B[i] = add_for(M, EDGE, e_)
        adds_lone[k] = B
    return adds, adds_lone, NODE, EDGE


def add_truncated(M, r, a0, eps, kscale):
    """Enclosed cold mass with the free boundary moved to kscale x r_edge."""
    gNe = gN_of_D(D0, a0, eps)

    def ratio_at(rr):
        gN = GK * M / np.maximum(rr, 1e-12) ** 2
        A_ = 1.0 - eps
        B_ = -(eps * a0 + gN)
        C_ = -a0 * gN
        g = (-B_ + np.sqrt(np.maximum(B_ * B_ - 4.0 * A_ * C_, 0.0))) / (2.0 * A_)
        return np.maximum((g - gN) / gN, 0.0)

    Re = kscale * np.sqrt(GK * M / gNe)
    return np.where(np.asarray(r) < Re, M * ratio_at(r), M * float(np.asarray(ratio_at(np.array([Re])))[0]))


def truncation_scan(E, L, foot, ks=(0.3, 1.0, 2.0, 3.0, 5.0, 10.0, 30.0)):
    """How EVP1 parts 6 and 7 respond as the free boundary is moved by a factor k."""
    a0 = A0[foot]
    eps = EPS
    RL = np.maximum(L.RG, 1e-9) * 1e3
    LI = json.load(open(os.path.join(EVP1, "evp1_light.json")))
    NODE = 10.0 ** np.array(LI["LGM"])
    EDGE = np.array(LI["EDGE"])
    RE = {k: np.array(v) for k, v in LI["feet"][foot]["resp"].items()}
    o = dict(near=LI["feet"][foot]["near"], far=LI["feet"][foot]["far"],
             cov=np.array(LI["feet"][foot]["cov"]))
    out = []
    for k in ks:
        A = np.zeros((len(L.LMB), len(RL)))
        B = np.zeros((len(NODE), len(EDGE)))
        for i, M in enumerate(L.LMB):
            A[i] = add_truncated(M, RL, a0, eps, k)
        for i, M in enumerate(NODE):
            B[i] = add_truncated(M, EDGE, a0, eps, k)
        m = L.RESP[foot + "0"][False] + np.einsum("aik,ak->i", L.RESP[foot], np.diff(A, prepend=0., axis=1))
        chi2 = float(L.krr(m))
        e = B / NODE[:, None]
        e = np.c_[1.0 + e[:, 0], np.diff(e, axis=1)]
        near = float((RE["near0"] * e).sum()); far = float((RE["far0"] * e).sum())
        Q = far / near
        c = o["cov"]
        zs = (o["far"] - Q * o["near"]) / math.hypot(math.sqrt(c[1, 1] - 2 * Q * c[0, 1] + Q * Q * c[0, 0]),
                                                     LI["SYS"])
        out.append(dict(k=k, part7_chi2=chi2, Q=Q, p6=abs(zs) / 2.0))
    return out


def grade_light(E, L, adds, adds_lone, NODE, EDGE, foot):
    LI = json.load(open(os.path.join(EVP1, "evp1_light.json")))
    RE = {k: np.array(v) for k, v in LI["feet"][foot]["resp"].items()}
    o = dict(near=LI["feet"][foot]["near"], far=LI["feet"][foot]["far"],
             cov=np.array(LI["feet"][foot]["cov"]), h=LI["feet"][foot]["height"],
             eh=LI["feet"][foot]["eheight"])
    out = {}
    for k, A in adds.items():
        m = L.RESP[foot + "0"][False] + np.einsum("aik,ak->i", L.RESP[foot],
                                                 np.diff(A, prepend=0., axis=1))
        chi2 = float(L.krr(m))
        e = adds_lone[k] / NODE[:, None]
        e = np.c_[1.0 + e[:, 0], np.diff(e, axis=1)]
        near = float((RE["near0"] * e).sum())
        far = float((RE["far0"] * e).sum())
        Q = far / near
        c = o["cov"]
        zs = (o["far"] - Q * o["near"]) / math.hypot(math.sqrt(c[1, 1] - 2 * Q * c[0, 1] + Q * Q * c[0, 0]),
                                                     LI["SYS"])
        out[k] = dict(part7_chi2=chi2, part7_over_line=chi2 / E.LINE["p7"],
                      Q_far_over_near=Q, near_height=near, zs=zs, p6=abs(zs) / 2.0)
    out["_measured"] = dict(Q=o["far"] / o["near"], far=o["far"], near=o["near"],
                            line_p7=E.LINE["p7"], SYS=LI["SYS"],
                            sigma_Q_WLS1=0.10, Q_WLS1=0.37)
    return out


# ------------------------------------------------------------------ main
def main():
    header("projected convergence, ring amplitude and the two falsifiers", "D11", True)
    payload = dict(door="D11", frozen="FROZEN_CRITERIA.md (30 Dec 2026)",
                   sigma_crit=sigma_crit_Msun_pc2(0.2, 1.0), profiles=[], light={}, kills={},
                   verdict=None)
    print(f"  Sigma_crit(z_l=0.2, z_s=1.0) = {payload['sigma_crit']:.1f} Msun/pc^2")

    for foot in FOOTINGS:
        a0 = A0[foot]
        print(f"\n  === {foot} (a0 = {a0:.3f}) ===")
        for Mb in MASSES:
            for eps in (0.0, EPS):
                p = profile(Mb, a0, eps)
                p["foot"] = foot
                payload["profiles"].append(p)
                kap = p["DeltaSigma_peak_Msun_pc2"] / payload["sigma_crit"]
                print(f"   M={Mb:.0e} eps={eps:<6}: r_edge={p['r_edge_kpc']:8.3f} kpc  "
                      f"f_c={p['f_c']:7.4f}  r_break={p['r_break_kpc']:8.3f} kpc  "
                      f"DS_peak={p['DeltaSigma_peak_Msun_pc2']:7.3f} Msun/pc^2 (kappa={kap:5.3f})  "
                      f"A_ring(1%)={p['A_ring_outer1pct']:.4f} A(10%)={p['A_outer10pct']:.4f}")
                print(f"        Sigma at 0.99 r_e: baryons {p['Sigma_b_0p99_Msun_pc2']:.3f}, "
                      f"cold {p['Sigma_c_0p99_Msun_pc2']:.4f} Msun/pc^2   |   R2 ring there "
                      f"{p['Sigma_ring_0p99_Msun_pc2']:.1f}, at 0.9 r_e "
                      f"{p['Sigma_ring_0p9_Msun_pc2']:.1f} Msun/pc^2  "
                      f"(DS peak {p['DeltaSigma_ring_peak_Msun_pc2']:.1f})")

    # break-radius exponent
    for foot in FOOTINGS:
        rows = [p for p in payload["profiles"] if p["foot"] == foot and abs(p["eps"] - EPS) < 1e-12]
        x = np.log10([p["Mb"] for p in rows]); y = np.log10([p["r_break_kpc"] for p in rows])
        payload.setdefault("break_exponent", {})[foot] = float(np.polyfit(x, y, 1)[0])
        x2 = np.log10([p["Mb"] for p in rows]); y2 = np.log10([p["r_edge_kpc"] for p in rows])
        payload.setdefault("edge_exponent", {})[foot] = float(np.polyfit(x2, y2, 1)[0])
    print(f"\n  fitted exponents (eps=0.003): r_edge ~ M^p  {payload['edge_exponent']};"
          f"  r_break ~ M^p  {payload['break_exponent']}")

    # EVP1 / WLS1
    E, L = load_evp1()
    for foot in FOOTINGS:
        adds, adds_lone, NODE, EDGE = model_adds(E, L, foot, EPS)
        payload["light"][foot] = grade_light(E, L, adds, adds_lone, NODE, EDGE, foot)
        print(f"\n  light grades [{foot}]   (measured Q = "
              f"{payload['light'][foot]['_measured']['Q']:.3f}, line p7 = 73.68)")
        for k in ("M1_law", "M2_baryons_only", "M3_edge_eps0", "M4_edge_eps3", "M5_R2_delta_shell"):
            g = payload["light"][foot][k]
            print(f"    {k:20s} Q={g['Q_far_over_near']:.4f}  p6={g['p6']:.2f}  "
                  f"zs={g['zs']:+.2f}  part7 chi2={g['part7_chi2']:.2f} "
                  f"({g['part7_over_line']:.2f} x line)")

    # the response of parts 6 and 7 to moving the free boundary by a factor k
    print("\n  free-boundary scale scan (k x r_edge): part 6 wants a small halo, part 7 a large one")
    for foot in FOOTINGS:
        rows = truncation_scan(E, L, foot)
        payload.setdefault("truncation_scan", {})[foot] = rows
        print(f"   [{foot}] " + "  ".join(f"k={r['k']:g}: Q={r['Q']:.3f} p6={r['p6']:.2f} "
                                          f"p7={r['part7_chi2']:.0f}" for r in rows))

    # kill tests 5, 7, 8, 9
    K = payload["kills"]
    A1 = [p["A_ring_outer1pct"] for p in payload["profiles"] if abs(p["eps"] - EPS) < 1e-12]
    K["K5_ring"] = bool(min(A1) >= 0.30)
    K["K5_A_ring"] = A1
    ok7, ok8, ok9 = [], [], []
    for foot in FOOTINGS:
        g = payload["light"][foot]
        ok7.append(abs(g["M4_edge_eps3"]["Q_far_over_near"] - 0.37) <= 2 * 0.10 and
                   g["M4_edge_eps3"]["p6"] <= 1.0)
        ok8.append(g["M4_edge_eps3"]["part7_chi2"] <= 73.68)
        ok9.append(g["M4_edge_eps3"]["part7_chi2"] < g["M5_R2_delta_shell"]["part7_chi2"] and
                   abs(g["M4_edge_eps3"]["Q_far_over_near"] - 0.37) <=
                   abs(g["M5_R2_delta_shell"]["Q_far_over_near"] - 0.37))
    K["K7_WLS1"] = all(ok7); K["K7_by_footing"] = ok7
    K["K8_part7"] = all(ok8); K["K8_by_footing"] = ok8
    K["K9_exact_beats_shell"] = all(ok9); K["K9_by_footing"] = ok9
    print("\n  KILL TESTS 5, 7, 8, 9:")
    for k in ("K5_ring", "K7_WLS1", "K8_part7", "K9_exact_beats_shell"):
        print(f"    {k:22s} {'PASS' if K[k] else 'FAIL'}")
    print(f"    A_ring(outer 1% of r_edge) per profile: " +
          ", ".join(f"{v:.4f}" for v in A1))

    p = write_json("w1_d11_light_and_ring", payload)
    print("\n  wrote", p)
    return 0


if __name__ == "__main__":
    sys.exit(main())
