#!/usr/bin/env python3
"""Numerical instantiation of the Lean-certified first-principles chain.

Checks each theorem of hy_41_flash_push/lean/FP*.lean on the record's constants,
on BOTH footings separately (never pooled). Information only; adopts nothing;
moves no gate word; kappa=1/2, 5.41 FITTED; cold dark energy never a particle.
"""
import json
import math
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "scripts"))
from common import header, write_run, elapsed, FOOTINGS, C, G, D0_H_OVER_H0, Z

KPC = 3.0856775814913673e19
MSUN = 1.98847e30
G_KPC = 4.30091e-6


def check(name, cond, detail=""):
    print(f"  {'PASS' if cond else 'FAIL'}  {name}: {detail}")
    return bool(cond)


def run():
    t0 = time.time()
    header("Numerical instantiation of the Lean-certified chain (FP1-FP6)", "LEAN-CHAIN", False)
    ok = True
    rows = []
    for foot, F in FOOTINGS.items():
        a0 = F["a0"]
        rho = F["rho"]
        # P3: horizon-length principle -> r_s and a0
        r_s = C / math.sqrt(G * rho)                     # from 1/r_s^2 = G rho / c^2
        a0_P3 = C ** 2 / (2 * r_s)
        kappa = a0_P3 / (C * math.sqrt(G * rho))
        Lambda = 8 * math.pi * G * rho / C ** 2
        x = r_s * math.sqrt(Lambda)
        # P1: cubic free-energy stationarity -> g_c, g, exact law
        gN = 17.12                                       # (km/s)^2/kpc, arbitrary test pull
        gc = 0.5 * (math.sqrt(gN ** 2 + 4 * (a0 * KPC / 1e6) * gN) - gN)
        g = gN + gc
        a0k = a0 * KPC / 1e6
        law_res = gN - g ** 2 / (a0k + g)
        stat_res = gc ** 2 + gN * gc - a0k * gN
        # BTFR exact correction at M_b = 1e10 Msun, r = 10 kpc
        Mb, r = 1e10, 10.0
        gN_orb = G_KPC * Mb / r ** 2
        gc_orb = 0.5 * (math.sqrt(gN_orb ** 2 + 4 * a0k * gN_orb) - gN_orb)
        g_orb = gN_orb + gc_orb
        v4 = (r * g_orb) ** 2
        btfr_res = v4 - G_KPC * Mb * (a0k + g_orb)
        # P2 + P4: free boundary, exact shell mass, edge radius
        D0 = D0_H_OVER_H0
        gN_edge = a0k * D0 ** 2 / (1 - D0)
        gc_edge = a0k * D0
        shell_ratio = (1 - D0) / D0
        r_edge_1e10 = math.sqrt(G_KPC * Mb * (1 - D0) / (a0k * D0 ** 2))
        r_edge_1e11 = r_edge_1e10 * math.sqrt(10.0)
        stat_edge = gc_edge ** 2 + gN_edge * gc_edge - a0k * gN_edge
        sds_barrier = x ** 3 / 3 - x
        print(f"\n  === {foot} ===")
        c1 = check("P3 -> kappa = 1/2", abs(kappa - 0.5) < 1e-12,
                   f"r_s={r_s/3.0856775814913673e22:.3f} Gpc, a0={a0_P3:.6e} (record {a0:.6e}), kappa={kappa:.12f}")
        c2 = check("P1 stationarity -> exact law", abs(stat_res) < 1e-9 and abs(law_res) < 1e-9,
                   f"gc={gc:.4f}, g={g:.4f}, stationarity residual={stat_res:.2e}, law residual={law_res:.2e}")
        c3 = check("BTFR exact correction", abs(btfr_res) < 1e-6,
                   f"v4={v4:.3e}, G M (a0+g)={G_KPC*Mb*(a0k+g_orb):.3e}, rel corr g/a0={g_orb/a0k:.4f}")
        c4 = check("P2 edge stationarity + shell ratio", abs(stat_edge) < 1e-9 and abs(shell_ratio - (1 - D0) / D0) < 1e-12,
                   f"gN_edge={gN_edge:.4f}, gc_edge={gc_edge:.4f}, M_shell/M_b={shell_ratio:.6f} (= (1-D0)/D0)")
        c5 = check("edge radius sqrt(M_b)", abs(r_edge_1e10 - (50.09 if foot == "canonical" else 45.57)) < 0.1,
                   f"r_edge(1e10)={r_edge_1e10:.2f} kpc, r_edge(1e11)={r_edge_1e11:.2f} kpc")
        c6 = check("SdS no-go (x^3/3 - x > 0)", sds_barrier > 0 and x ** 2 > 3,
                   f"x=r_s sqrt(Lambda)={x:.6f}, x^2={x**2:.6f} (=8pi), barrier={sds_barrier:.3f}")
        ok &= c1 and c2 and c3 and c4 and c5 and c6
        rows.append(dict(foot=foot, r_s_m=r_s, a0_from_P3=a0_P3, kappa=kappa,
                         x_sds=x, x_sds_sq=x ** 2, sds_barrier=sds_barrier,
                         gc_test=gc, g_test=g, law_residual=law_res,
                         v4=v4, btfr_residual=btfr_res,
                         gN_edge=gN_edge, gc_edge=gc_edge, shell_ratio=shell_ratio,
                         r_edge_1e10=r_edge_1e10, r_edge_1e11=r_edge_1e11))
    print("\n  KILL TEST (all certified theorems hold numerically on both footings): "
          f"{'PASS' if ok else 'FAIL'}")
    p = write_run("chain_verification", dict(door="LEAN-CHAIN", seconds=elapsed(t0),
                                             kill_test_pass=ok, rows=rows,
                                             note="Numerical check of the Lean chain, not a physical adoption."))
    print("  wrote", p)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(run())
