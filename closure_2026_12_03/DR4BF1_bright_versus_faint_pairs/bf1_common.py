"""DR4BF1 shared helpers (POST HOC, information only; FROZEN_CRITERIA.md). Imports DR4UG1's loaders and DR4CS1's harness
and mocks read-only. kappa = 1/2 FITTED; footings never pooled; adopts nothing.
No line here says data confirm, support or rule out a theory."""
import sys
sys.dont_write_bytecode = True
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4UG1_combined_gamma_empirical_error"))
import ug1_common as U   # noqa: E402
H, Mk, wbp = U.H, U.Mk, U.wbp
FOOTS = ("canonical", "alt")
SAMPLES = ("250", "shell")
DWIN = U.DWIN
SEED0 = {"250": 20261209000, "shell": 20261209500}
FIT0 = 20261209900
G_FNT, G_MUT = 1.25, 1.40
GROUPS = ("A_0", "A_1", "A_2", "M_0", "M_1", "M_2")


def mags(star, c):
    gf = np.maximum(star["phot_g_mean_mag1"], star["phot_g_mean_mag2"])
    return gf, gf - 5 * np.log10(c["d_pc"] / 10.0)


def groups(star, c):
    """per-sample terciles of apparent (A) and absolute (M) magnitude of the fainter star (criteria section 1)."""
    gf, mg = mags(star, c)
    M, edges = {"full": np.ones(len(gf), bool)}, {}
    for F, x in (("A", gf), ("M", mg)):
        q = np.quantile(x, [1 / 3, 2 / 3]); t = np.digitize(x, q); edges[F] = [float(v) for v in q]
        for j in range(3):
            M[f"{F}_{j}"] = t == j
    return M, edges, gf, mg


def load(sample):
    c, star = U.load(sample)
    return c, star


def boost_bf1(hyp, c, pool, oi, _orig=Mk.boost_of):
    """extra planted hypotheses for the twins: FNT_<f> (1.25 on A_2 pairs only), MUT_<f> (1.40 on A_0 only)."""
    name, foot = hyp.split("_", 1) if "_" in hyp else (hyp, "")
    if name not in ("FNT", "MUT"):
        return _orig(hyp, c, pool, oi)
    a0 = H.FOOT[foot]
    Mt = (c["M1_msun"] + c["M2_msun"]) * H.MSUN
    y = H.G * Mt / Mk.r3d_of(c, pool, oi) ** 2 / a0
    g, on = (G_FNT, c["_A"] == 2) if name == "FNT" else (G_MUT, c["_A"] == 0)
    return np.where(on, wbp.gamma_of_y(y, g, wbp.y_extN(a0)), 1.0)


def gfit(gN, vt, f, rng, m):
    return U.gfit(gN, vt, f, rng, m)
