"""DR4NF1 shared helpers (POST HOC, information only; FROZEN_CRITERIA.md). Imports DR4CS1's harness and mocks read-only.
kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys
sys.dont_write_bytecode = True
import os, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4CS1_shell_250_500pc"))
import cs1_harness as H   # noqa: E402
import cs1_mocks as Mk    # noqa: E402
wbp = H.wbp
FOOTS = ("canonical", "alt")
WB = os.path.join(ROOT, "real_research/data/widebinaries")
SHELL_AUG = os.path.join(WB, "dr4cs1_post/aug/wide_binaries_cs1_shell_aug.csv")
SHELL_VEL = os.path.join(WB, "dr4cs1_shell/sealed/wide_binaries_cs1_shell_sealed_velocity.csv")
SHELL_EXT = os.path.join(WB, "dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")
EXT250 = os.path.join(WB, "dr4_extract")
SLICES = {"shell": [(250., 310.), (310., 375.), (375., 440.), (440., 500.01)],
          "250": [(0., 125.), (125., 190.), (190., 250.)]}
SCRATCH = os.environ.get("NF1_SCRATCH", "")


def rel(p):
    return os.path.relpath(p, ROOT)


def load(sample):
    """non-velocity columns + star error columns (+ G, RV from stage_A) for one sample."""
    if sample == "shell":
        c = Mk.read_cols(SHELL_AUG, Mk.NONVEL_COLS, ("in_C1", "ruwe_max"))
        ext = SHELL_EXT
    else:
        c = Mk.read_cols(H.CAT250, Mk.NONVEL_COLS)
        ext = EXT250
    star = Mk.load_star_errors(os.path.join(ext, "stage_A.npz"), os.path.join(ext, "stage_G_corr_primary.npz"),
                               c["source_id1"], c["source_id2"])
    return c, star, ext


def star_extra(ext, c, keys=("radial_velocity", "ruwe")):
    S = np.load(os.path.join(ext, "stage_A.npz"))
    sid = S["source_id"]; o = np.argsort(sid)
    out = {}
    for t in ("1", "2"):
        k = o[np.searchsorted(sid[o], c["source_id" + t])]
        for f in keys:
            out[f + t] = np.asarray(S[f][k], float)
    return out


def sig_v(c, star):
    """per-component velocity error of the pair's relative motion (km/s)."""
    return 4.74047 * c["d_pc"] / 1000 * np.sqrt((star["pmra_error1"] ** 2 + star["pmra_error2"] ** 2 +
                                                 star["pmdec_error1"] ** 2 + star["pmdec_error2"] ** 2) / 2)


def v_c(c):
    Mt = (c["M1_msun"] + c["M2_msun"]) * H.MSUN
    return np.sqrt(H.G * Mt / (c["sep_kAU"] * H.KAU)) / 1e3


def masks(sample, c, star):
    n = len(c["d_pc"]); d = c["d_pc"]
    M = {"R": np.ones(n, bool)}
    for a, b in SLICES[sample]:
        M[f"sl_{a:.0f}_{b:.0f}"] = (d >= a) & (d < b)
    if sample == "shell":
        near, far = d < 375.0, d >= 375.0
        M["near"], M["far"] = near, far
        M["C1_near"] = near & (c["in_C1"] > 0.5); M["C1_far"] = far & (c["in_C1"] > 0.5)
        q = v_c(c) / sig_v(c, star)
        th = 1000 * c["sep_kAU"] / d
        gf = np.maximum(star["phot_g_mean_mag1"], star["phot_g_mean_mag2"])
        mt = c["M1_msun"] + c["M2_msun"]
        for nm, x in (("q", q), ("theta", th), ("Gfaint", gf), ("Mtot", mt)):   # Mtot: DEPARTURES D-NF1-02
            M["farM_" + nm] = match_far(x, near, far)
    return M


def match_far(x, near, far):
    u = np.random.default_rng(20261204).uniform(0, 1, len(x))
    edges = np.quantile(x[near | far], np.linspace(0.1, 0.9, 9))
    b = np.digitize(x, edges)
    fn = np.bincount(b[near], minlength=10) / near.sum(); ff = np.bincount(b[far], minlength=10) / far.sum()
    w = np.where(ff > 0, fn / np.maximum(ff, 1e-12), 0.0)
    return far & (u < w[b] / w.max())


def degrade_plan(c, star, near, far):
    """extra per-component noise (vtilde units) for each near pair: the far half's sigma_vt at the same quantile."""
    sv = sig_v(c, star) / v_c(c)
    idx = np.flatnonzero(near)
    r = np.empty(len(idx)); r[np.argsort(sv[idx])] = (np.arange(len(idx)) + 0.5) / len(idx)
    target = np.quantile(sv[far], r)
    add = np.zeros(len(sv)); add[idx] = np.sqrt(np.maximum(0.0, target ** 2 - sv[idx] ** 2))
    return add


def degrade(vt, add, near, rng):
    out = vt.copy()
    n1 = rng.standard_normal(len(vt)) * add; n2 = rng.standard_normal(len(vt)) * add
    out[near] = np.hypot(vt[near] + n1[near], n2[near])
    return out


def gfit(gN, vt, f, rng, m):
    try:
        g, s, k, nb = H.gamma_fit(gN, vt, f, rng, m)
        return [g, s]
    except ValueError:
        return [float("nan"), float("nan")]
