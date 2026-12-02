"""Recompute Arm A's static Solar System quadrupole independently of f24's solver.

Run with python3 -B check_arm_a_solar.py. Requires NumPy and SciPy. Writes only
standard output. This is a post hoc diagnostic, independent of the ARA2 lane.
"""
import ast
import hashlib
import math
from pathlib import Path

import numpy as np
import scipy
import scipy.sparse as sps
import scipy.sparse.linalg as spl
from numpy.polynomial.legendre import legder, leggauss, legval


ROOT = Path(__file__).resolve().parents[2]
G01 = ROOT / "qwen_claude_field_theory/closure_2026/g01_strict_aqual.py"
G01_HASH = "8b34fcf3bd71e7e4db1f1decf37ba0b20996d267b59d8c208ec18f405d42abd5"
GM_SUN = 1.32712440018e20  # G01, m^3/s^2
CEILING = 5.2e-27  # Park et al. Phys. Rev. D 114, 024066, positive 2-sigma limit
# wide_binary_pipeline.py lines 90-92. Both calibrations use the same primary
# physical field. The release runbook line 86 gives a second field scenario.
A0 = {"canonical": 9.36e-11, "alternate": 1.13e-10}
FIELDS = {"primary": 1.9 * A0["canonical"], "sensitivity": 2.078e-10,
          "f24": 2.32e-10}
GRIDS = {"coarse": (8, 450, 48), "fine": (10, 700, 64)}  # Lmax, N_r, N_theta
WINDOWS = [(0.002, 0.02), (0.003, 0.03), (0.005, 0.05)]  # radii in units of r_M


def load_g01_functions():
    # Importing this historical script runs its experiment and overwrites its
    # manifest. Extract just the two pinned, unmodified numerical functions.
    source = G01.read_bytes()
    if hashlib.sha256(source).hexdigest() != G01_HASH:
        raise ValueError("The source of the historical G01 solver changed.")
    tree = ast.parse(source)
    names = {"solve_aqual", "c2_fit"}
    funcs = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in names]
    ns = dict(math=math, np=np, sps=sps, spl=spl, legder=legder,
              leggauss=leggauss, legval=legval)
    exec(compile(ast.Module(body=funcs, type_ignores=[]), str(G01), "exec"), ns)
    return ns["solve_aqual"], ns["c2_fit"]


def main():
    solve, fit_c2 = load_g01_functions()
    # For t=sqrt(g_N/a0), the registered nu(t^2) gives mu=1-exp(-t) and
    # x=g/a0=t^2/mu. Tabulate mu(x) directly without an iterative inversion.
    t = np.geomspace(1e-15, 1e5, 65001)
    mu = -np.expm1(-t)
    log_x = np.log(t**2 / mu)
    log_mu = np.log(mu)

    def arm_a_mu(x):
        return np.exp(np.interp(np.log(x), log_x, log_mu))

    def quadrupole(kernel, a0, gext, grid):
        lmax, nr, ntheta = grid
        phi, r, _, residual = solve(kernel, gext / a0, L=lmax, NS=nr, NT=ntheta,
                                    tol=1e-11, itmax=400)
        if residual >= 1e-11:
            raise RuntimeError(f"Nonconvergence for a0={a0}, gext={gext} on {grid}")
        fits = np.array([fit_c2(phi[2], r, win)[0] for win in WINDOWS])
        q = -3 * fits * a0**1.5 / math.sqrt(GM_SUN)  # signed Q2 in s^-2
        return float(np.median(q)), float(np.ptp(q))

    print("Post hoc static Arm A AQUAL quadrupole on a point Sun in a uniform field.")
    print(f"G01 source sha256 {G01_HASH}; NumPy {np.__version__}; SciPy {scipy.__version__}.")
    print(f"Spectral grids (Lmax, Nr, Ntheta): {GRIDS}. SI units throughout.")
    coarse = GRIDS["coarse"]
    null, _ = quadrupole(np.ones_like, A0["canonical"], FIELDS["primary"], coarse)
    # Published Blanchet–Novak mu_1 anchor as transcribed by G01 V2.
    anchor, _ = quadrupole(lambda x: x / (1+x), 1.2e-10, 1.9e-10, coarse)
    print(f"Newton Q2 {null:.4e} (abs <= 1e-30); Blanchet-Novak {anchor:.4e} (3.8e-26 ± 8%).")
    assert abs(null) <= 1e-30 and abs(anchor / 3.8e-26 - 1) < 0.08
    print("footing    field        a0       g_ext     Q2_coarse    Q2_fine     fine/Park  grid_change  window_span")
    for footing, a0 in A0.items():
        for name, gext in FIELDS.items():
            low, _ = quadrupole(arm_a_mu, a0, gext, coarse)
            high, span = quadrupole(arm_a_mu, a0, gext, GRIDS["fine"])
            change = abs(low / high - 1)
            print(f"{footing:10s} {name:11s} {a0:.3e} {gext:.5e} {low:+.6e} {high:+.6e}"
                  f" {high/CEILING:8.3f} {100*change:9.3f}% {100*span/abs(high):9.3f}%", flush=True)
            assert change < 0.02 and span / abs(high) < 0.01
            if name == "f24":
                # Independent finite-volume solver output, f24 .out lines 8, 11.
                reference = {"canonical": 4.006e-26, "alternate": 4.592e-26}
                assert abs(high / reference[footing] - 1) < 0.03
    print("Numerical checks passed. Ratios use the fixed Park upper line only.")


if __name__ == "__main__":
    main()
