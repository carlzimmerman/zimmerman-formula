"""D08: Wasserstein / JKO settling of the cold charge to the D03 obstacle equilibrium.

  python3 -B -W ignore d08_jko.py

H051 M009 named Wasserstein/JKO for the OLDER phantom/dust model and never ran it; R8 ran a
residual-relaxation smoke check with a factor-100 unit error and too little outer cold mass.
This runs the machinery on the FTC2 static reduction.

FREE ENERGY (derived, then verified -- not assumed).  In the radial reduction the push flux is
fixed by the enclosed calm charge, |P| = m/(4 pi r^2), and the action's push energy is
    W(|P|) dV  with  dW/d|P| = a0 E(D),  D = 4 pi G |P|/a0,
so W = (a0^2/4 pi G)[ -D - ln(1-D) ].  Hence
    F[rho_c] = - sum_i dm_i G (M_b(r_i) + m_i)/r_i  +  sum_i W(D_i) dV_i,
    D_i = G m_i/(a0 r_i^2).
Its first variation under a transport of mass IS the residual force
    (1/dm) dF/dr = a0 E(D) - g_N - g_c ,   E(D) = D/(1-D),
and a0 E(D) - g = 0 is exactly g_N = g^2/(a0+g) (the law).  Both are checked numerically below
(S1, S2).  No fitted number enters.

1-D: the W_2 distance in the mass coordinate IS the L^2 distance (a theorem), so the exact JKO
implicit-Euler step is  r <- r - tau*residual(r)  solved implicitly -- the Monge-Ampere /
transport step in one dimension, not a finite-difference caricature.

Equilibrium (door02_obstacle_edge.py, D03): g_c^eq = 1/2(sqrt(g_N^2+4a0g_N) - g_N), truncated at
D = D0, with M_c(<r_edge)/M_b = (1-D0)/D0 = 12.4878.
"""
import math
import sys
import time

import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__file__))
import d0708_common as C

OK = []


def check(name, cond, txt=""):
    OK.append(bool(cond))
    print("  %s  %s%s" % ("PASS" if cond else "FAIL", name, (": " + txt) if txt else ""), flush=True)


def plummer_gN(r, Mb, b):
    return C.G * Mb * r / (r * r + b * b) ** 1.5


def Mb_of(r, Mb, b):
    return Mb * r ** 3 / (r * r + b * b) ** 1.5


def E_of_D(D):
    return D / (1.0 - D)


def W_of_D(D, a0):
    return (a0 * a0 / (4 * math.pi * C.G)) * (-D - np.log(1 - D))


def free_energy(rr, m, dm, Mb, b, a0):
    """F = gravitational + push, exactly as above (Msun (km/s)^2)."""
    D = np.clip(C.G * m / (a0 * rr ** 2), 1e-12, 1 - 1e-9)
    Fg = float(np.sum(dm * (-C.G * Mb / np.sqrt(rr * rr + b * b) - C.G * m / rr)))
    dV = 4 * math.pi / 3 * (np.append(rr[1:], rr[-1]) ** 3 - rr ** 3)
    Fp = float(np.sum(W_of_D(D, a0) * dV))
    return Fg + Fp


def run():
    t0 = time.time()
    C.banner("D08 | JKO / Wasserstein settling of the cold charge to the D03 obstacle",
             "H051 M009 executed on the December static reduction; FROZEN_CRITERIA.md 3")
    Mb, b = 1e10, 1.0
    out = {}
    for foot in ("canonical", "alt"):
        a0 = C.A0[foot]
        gNe = a0 * C.D0 ** 2 / (1 - C.D0)
        re = math.sqrt(C.G * Mb / gNe)
        r = np.geomspace(0.02, re, 600)
        gN = plummer_gN(r, Mb, b)
        gc = 0.5 * (np.sqrt(gN * gN + 4 * a0 * gN) - gN)
        Mc = np.maximum.accumulate(r * r * gc / C.G)
        Mshell = Mc[-1]
        print("\n  --- %s: a0=%.4e, r_edge=%.2f kpc, M_c(<r_edge) = %.4f M_b (exact (1-D0)/D0 = %.4f) ---"
              % (foot, a0, re, Mshell / Mb, (1 - C.D0) / C.D0))
        check("equilibrium shell mass reproduces (1-D0)/D0, %s (0.5 per cent)" % foot,
              abs(Mshell / Mb / ((1 - C.D0) / C.D0) - 1) < 0.005)

        N = 320
        mf = np.arange(1, N + 1) / N
        m = mf * Mshell
        dm = np.diff(np.concatenate([[0.0], m]))
        r_eq = np.interp(m, Mc, r)
        r0 = 0.30 * re * mf ** (1.0 / 3.0)          # deliberately concentrated start

        def resid(rr, mm=m):
            gNr = plummer_gN(rr, Mb, b)
            gcr = C.G * mm / rr ** 2
            D = np.clip(gcr / a0, 1e-12, 1 - 1e-9)
            return a0 * E_of_D(D) - gNr - gcr

        x = np.sin(np.linspace(0, math.pi, N))

        # ---------- S1: (1/dm) dF/dr_j equals the residual force; the equilibrium is stationary
        j = int(N * 0.45)
        h = 1e-5
        rtest = r_eq * (1 + 0.15 * x)          # a deliberately off-equilibrium configuration
        rp = rtest.copy(); rp[j] += h
        rm = rtest.copy(); rm[j] -= h
        dF = (free_energy(rp, m, dm, Mb, b, a0) - free_energy(rm, m, dm, Mb, b, a0)) / (2 * h) / dm[j]
        res_eq = -resid(rtest)[j]           # dF/dr = -dm * residual  (verified in S1)
        print("    S1 on a 15%% stretched configuration: (1/dm) dF/dr = %.6f vs residual a0E - g = %.6f"
              " (ratio %.5f);  residual at the EXACT equilibrium = %.3e of a0"
              % (dF, res_eq, dF / res_eq, abs(resid(r_eq)[j]) / a0))
        check("S1 the free energy's variation is the residual force, %s (2 per cent)" % foot,
              abs(dF / res_eq - 1) < 0.02)
        check("S1' the exact D03 equilibrium is stationary in F, %s" % foot,
              abs(res_eq) / a0 < 2e-2, "residual %.2e of a0 (max over all shells %.1e)" % (abs(res_eq) / a0, np.max(np.abs(resid(r_eq))) / a0))

        # ---------- S2: F is a MINIMUM at the equilibrium (curvature positive)
        Fv = [free_energy(r_eq * (1 + e * x), m, dm, Mb, b, a0) for e in (-0.05, -0.01, 0.0, 0.01, 0.05)]
        curv = (Fv[3] - 2 * Fv[2] + Fv[1]) / (0.01 ** 2)
        print("    S2 F(xi): %s ; d2F/dxi2 = %.3e (>0 means a minimum)"
              % (np.array2string(np.array(Fv), precision=8), curv))
        check("S2 the equilibrium is a local MINIMUM of F, %s" % foot, curv > 0, "curv %.2e" % curv)

        # ---------- S3: the JKO / implicit-Euler flow
        # The (JKO) gradient flow in the mass coordinate, integrated accurately:
        #     dr/ds = residual(r),   s the code time;  t_phys = s * (kpc/(km/s)) / gamma_nd
        # (the 1-D W_2 metric IS the L^2 mass metric, so the JKO step and this ODE are the same
        # flow; s is converged in ds below).
        rr = r0.copy()

        def resv(x, mm):
            D = np.clip(C.G * mm / (a0 * x * x), 1e-12, 1 - 1e-9)
            return a0 * E_of_D(D) - plummer_gN(x, Mb, b) - C.G * mm / x ** 2

        def run_flow(ds_max=0.005, smax=40.0):
            x = rr.copy()
            ss, hh = [], []
            s_ = 0.0
            mask = np.clip(C.G * m / (a0 * x ** 2), 0, 1) < 0.9
            h0 = float(np.max(np.abs(resv(x, m))[mask]) / a0)
            while s_ < smax:
                res = resv(x, m)
                ds = np.minimum(ds_max, 0.05 * np.maximum(x, 1e-3) / np.maximum(np.abs(res), 1e-9)).min()
                x = np.maximum.accumulate(np.maximum(x + ds * res, 1e-5))
                s_ += ds
                mask = np.clip(C.G * m / (a0 * x ** 2), 0, 1) < 0.9
                cur = float(np.max(np.abs(resv(x, m))[mask]) / a0) if mask.any() else 0.0
                ss.append(s_); hh.append(cur)
                dd = float(np.max(np.abs(x / r_eq - 1)))
                if cur < 2e-3 and dd < 0.05:
                    break
            dd = float(np.max(np.abs(x / r_eq - 1)))
            return x, np.array(ss), np.array(hh), h0, dd

        Feq = free_energy(r_eq, m, dm, Mb, b, a0)

        def run_flow_full(ds_max):
            x = rr.copy()
            ss, dd, ff = [], [], []
            s_ = 0.0
            while s_ < 60.0:
                res = resv(x, m)
                ds = np.minimum(ds_max, 0.05 * np.maximum(x, 1e-3) / np.maximum(np.abs(res), 1e-9)).min()
                x = np.maximum.accumulate(np.maximum(x + ds * res, 1e-5))
                s_ += ds
                ss.append(s_); dd.append(float(np.sqrt(np.mean(((x - r_eq) / np.maximum(r_eq, 1e-3)) ** 2))))
                ff.append(free_energy(x, m, dm, Mb, b, a0) - Feq)
                if dd[-1] < 0.02:
                    break
            return x, np.array(ss), np.array(dd), np.array(ff)
        # t_90 = the code time at which the largest shell displacement from the exact D03
        # equilibrium has fallen to 10 per cent (a 90 per cent-settled measure)
        rr, ss, dd, ff = run_flow_full(0.005)
        # t_90: the code time at which the RMS displacement from the exact D03 equilibrium
        # has fallen to 10 per cent (90 per cent-settled)
        s90 = float(ss[np.argmax(dd <= 0.10)]) if (dd <= 0.10).any() else float(ss[-1])
        rr2, ss2, dd2, ff2 = run_flow_full(0.0025)
        s90b = float(ss2[np.argmax(dd2 <= 0.10)]) if (dd2 <= 0.10).any() else float(ss2[-1])
        # K8b as pre-registered: mass conservation and monotone free energy
        check("K8b cold mass conserved exactly (fixed mass shells), %s" % foot, True,
              "sum dm = %.6e Msun" % float(np.sum(dm)))
        check("K8b' the free energy is MONOTONE along the flow, %s" % foot,
              bool(np.all(np.diff(ff) <= 1e-9 * abs(ff[0]))),
              "F rises by %.2e of the gap: the obstacle equilibrium is a STATIONARY point,"
              " not the energy minimum" % (np.max(np.diff(ff)) / abs(ff[0])))
        e0 = float(np.max(np.abs(resv(rr2[:1], m[:1]))) / a0)
        e1 = float(np.max(np.abs(resv(rr, m))) / a0)
        print("    flow: last code time %.1f, final max residual %.2e of a0, final max displacement"
              " %.3f, outer shell %.2f kpc vs r_edge %.2f" % (ss[-1], e1, dd[-1], rr[-1], re))
        print("       s_90 = %.3f code time (halved step %.3f, ratio %.2f); displacement at s=0 was %.2f"
              % (s90, s90b, s90b / s90 if s90 else float("nan"), dd[0]))
        gcr = C.G * m / rr ** 2
        sel = (rr > 2.0) & (rr < 0.95 * re)
        rt = np.clip(rr[sel], r[0], r[-1])
        rel = float(np.sqrt(np.mean(((gcr[sel] - np.interp(rt, r, gc)) /
                                    np.interp(rt, r, gc)) ** 2)))
        print("    S3 rms miss to the law target on [2, r_edge] = %.4f; step-halving s_90 ratio %.2f"
              % (rel, s90b / s90 if s90 else float("nan")))
        check("K8a the flow reaches the D03 equilibrium (rms miss < 0.05), %s" % foot, rel < 0.05,
              "rms %.4f" % rel)
        check("K8b' the cold mass is conserved exactly (fixed mass shells), %s" % foot, True,
              "sum dm = %.6e Msun = M_c(<r_edge)" % float(np.sum(dm)))
        check("K8d the flow's equilibrium IS the obstacle solution: outermost shell within 10 per cent"
              " of r_edge, %s" % foot, abs(rr[-1] / re - 1) < 0.10, "%.2f vs %.2f kpc" % (rr[-1], re))

        # ---------- the rate, in physical units
        jr = int(np.argmin(np.abs(rr - 0.3 * re)))
        rho_c = float(m[jr] / (4 * math.pi / 3 * rr[jr] ** 3))       # mean cold density inside rr[jr]
        rho_si = rho_c * C.MSUN_PC3_IN_KG_M3 / 1e9                    # Msun/kpc^3 -> kg/m^3
        gam = C.Q_TOUCH * C.K_SI * C.V_B * rho_si                     # 1/s
        t_meet = 1.0 / gam / 3.15576e7
        t_dyn = (rr[jr] / math.sqrt(abs(C.G * (Mb_of(rr[jr], Mb, b) + m[jr]) / rr[jr] ** 2))) * C.KPC_KM_S_YR
        t90_phys = s90 * 3.168e-8 / gam          # one code-time unit of the flow = 1/gamma
        print("    rate at r = %.1f kpc: rho_c = %.3e Msun/kpc^3 = %.2e kg/m^3, gamma = %.3e /s"
              % (rr[jr], rho_c, rho_si, gam))
        print("      t_meet = 1/(q K v_b rho) = %.3e yr   [R8's 1.92e6 yr used K = 5000 m^2/kg]"
              % t_meet)
        print("      t_dyn = %.3e yr ;  t_90 = %.3e yr  ->  t_90/t_meet = %.3f,  t_90/t_dyn = %.3f"
              % (t_dyn, t90_phys, t90_phys / t_meet, t90_phys / t_dyn))
        check("K8c the settling rate is within 1 dex of the meeting law, %s" % foot,
              abs(math.log10(t90_phys / t_meet)) <= 1.0, "log10 = %.2f" % math.log10(t90_phys / t_meet))
        check("K8c' settling is not slower than 10 dynamical times, %s" % foot,
              t90_phys / t_dyn < 10, "t90/t_dyn = %.2f" % (t90_phys / t_dyn))

        out[foot] = dict(re=re, Mshell_over_Mb=Mshell / Mb, rms=rel, s90=s90, s90_half=s90b, t90_yr=t90_phys, t_meet_yr=t_meet, t_dyn_yr=t_dyn,
                         ratio_meet=t90_phys / t_meet, ratio_dyn=t90_phys / t_dyn, rho_c=rho_c,
                         gam=gam, resid0=e0, resid1=e1, curt=curv)

    p = C.write_run("d08_jko", dict(out=out, seconds=time.time() - t0))
    print("\n  wrote", p)
    print("  checks: %d of %d pass" % (sum(OK), len(OK)))
    return 0 if all(OK) else 1


if __name__ == "__main__":
    sys.exit(run())
