"""TTA1 Amendment A1 (POST HOC, written after K3 failed): is K3's uniform-field self-force a grid artefact?
K3 rerun unchanged in form at Nt 16 / 32 / 64 and nper 17 / 34 (U, canonical, primary Galaxy, r_t 10 and 100 pc).
Also: the change in A_U - A_N when the self-force subtracted is F_r - F_u instead of F_r (bound on the words). Adopts nothing."""
import sys, os, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
P5 = os.path.join(ROOT, "closure_2026_12_05", "P5T1_pal5_tail_asymmetry_forecast", "p5t1.py")
src = open(P5).read(); NS = {"__file__": P5, "__name__": "p5t1_defs"}
exec(compile(src[:src.index("# ------------------------------------------------------------------ run")], P5, "exec"), NS)
S = NS["S"]; G, Msun, kpc, PC = NS["G"], NS["Msun"], NS["kpc"], NS["PC"]
a0 = NS["A0"]["canonical"]; Mb = NS["EBR"]["canonical"]["E_hi"]; g_mw = NS["g_mw"]; R0 = 8.2
gR = g_mw(R0, Mb, a0); Om2 = gR / (R0 * kpc); dg = (g_mw(R0 * 1.0001, Mb, a0) - g_mw(R0 * 0.9999, Mb, a0)) / (0.0002 * R0 * kpc)
OUT = []
def P(s): print(s, flush=True); OUT.append(s)
for rt in (10, 100):
    M = rt ** 3 * PC ** 3 * (Om2 - dg) / G / Msun; a_pc = rt / 4; y = G * M * Msun / ((a_pc * PC) ** 2 * a0)
    NS["RGC"] = R0; NS["A_PC"] = a_pc; NS["A_M"] = a_pc * PC; DN = R0 * kpc / (a_pc * PC); NS["DN"] = DN
    rout = min(200.0, DN / 4); xe = gR / a0
    vfun = lambda sd: np.array([g_mw(x * a_pc / 1e3, Mb, a0) / a0 for x in np.atleast_1d(sd)]).reshape(np.shape(sd))
    gal, _, _ = NS["galactic_axis"](Mb, a0)
    for nper, Nt in ((17, 16), (17, 32), (17, 64), (34, 32)):
        g = S.Grid2D(rin=1e-3, rout=rout, nper=nper, Nt=Nt)
        su = NS["RadialSolver"](g, y, 0.0, lambda sd: np.full(np.shape(sd), xe), -1e7); su.solve(tol=1e-11)
        sr = NS["RadialSolver"](g, y, 0.0, vfun, -DN); sr.solve(tol=1e-11)
        Fu, Fr = NS["self_force"](su), NS["self_force"](sr)
        # A_U - A_N with F_r and with F_r - F_u subtracted
        rc, pp, pm, mono = NS["axis_psi"](sr); N = NS["newton_case"](y, gal)
        def Aw(F):
            php = S.plummer_phi(rc, y) + pp - F * rc; phm = S.plummer_phi(rc, y) + pm + F * rc
            return NS["Aof"](NS["saddles"](rc, php, phm, -y + mono[0], gal)["Delta"], 0.1) - NS["Aof"](N["Delta"], 0.1)
        P(f"  r_t {rt} pc nper {nper} Nt {Nt}: F_u {Fu:+.3e}  F_r {Fr:+.3e}  |F_u/F_r| {abs(Fu / Fr):.4f} ({'PASS' if abs(Fu) < 0.05 * abs(Fr) else 'FAIL'} at 0.05);"
          f"  A_U-A_N {Aw(Fr):+.5f}, with F_r-F_u {Aw(Fr - Fu):+.5f}  (res {sr.res:.1e}/{su.res:.1e})")
open(os.path.join(HERE, "tta1_a1.out"), "w").write("\n".join(OUT) + "\n")
