"""DR4UG1 shared helpers (POST HOC, information only; FROZEN_CRITERIA.md). Imports DR4CS1's harness and mocks read-only.
Union order: the 7,416 registered 250 pc pairs first, then the 13,111 DR4CS1 shell pairs.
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
DSL = [(0., 125.), (125., 190.), (190., 250.), (250., 310.), (310., 375.), (375., 440.), (440., 500.01)]
SAMPLES = ("250", "shell")
DWIN = {"250": (0.0, 250.0), "shell": (250.0, 500.0)}
SEED0 = {"250": 20261205000, "shell": 20261205500}
FIT0 = 20261205900
TP6 = {"canonical": 1.0725, "alt": 1.0900}
G_SKY, G_MUT = 1.25, 1.40


def rel(p):
    return os.path.relpath(p, ROOT)


def load(sample):
    if sample == "shell":
        c = Mk.read_cols(SHELL_AUG, Mk.NONVEL_COLS)
        ext = SHELL_EXT
    else:
        c = Mk.read_cols(H.CAT250, Mk.NONVEL_COLS)
        ext = EXT250
    star = Mk.load_star_errors(os.path.join(ext, "stage_A.npz"), os.path.join(ext, "stage_G_corr_primary.npz"),
                               c["source_id1"], c["source_id2"])
    S = np.load(os.path.join(ext, "stage_A.npz"))
    sid = S["source_id"]; o = np.argsort(sid)
    ru = []
    for t in ("1", "2"):
        k = o[np.searchsorted(sid[o], c["source_id" + t])]
        assert np.all(sid[k] == c["source_id" + t])
        ru.append(np.asarray(S["ruwe"][k], float))
    c["ruwe_max"] = np.maximum(ru[0], ru[1])
    return c, star


def load_vel(sample, c):
    if sample == "shell":
        vm = {(r["source_id1"], r["source_id2"]): float(r["v_perp_kms"]) for r in csv.DictReader(open(SHELL_VEL))}
        rows = list(csv.DictReader(open(SHELL_AUG)))
        assert len(vm) == len(rows)
        return np.array([vm[(r["source_id1"], r["source_id2"])] for r in rows])
    return np.array([float(r["v_perp_kms"]) for r in csv.DictReader(open(H.CAT250))])


def union_cols(cs, stars):
    u = {}
    for k in ("sep_kAU", "d_pc", "l_gal", "b_gal", "M1_msun", "M2_msun", "ruwe_max"):
        u[k] = np.concatenate([cs[s][k] for s in SAMPLES])
    u["Gfaint"] = np.concatenate([np.maximum(stars[s]["phot_g_mean_mag1"], stars[s]["phot_g_mean_mag2"]) for s in SAMPLES])
    u["theta"] = 1000 * u["sep_kAU"] / u["d_pc"]
    u["in250"] = np.concatenate([np.ones(len(cs["250"]["d_pc"]), bool), np.zeros(len(cs["shell"]["d_pc"]), bool)])
    return u


def regions(u):
    """8 equal-count Galactic regions (criteria section 2)."""
    b, l = u["b_gal"], np.mod(u["l_gal"], 360.0)
    north = b >= np.median(b)
    reg = np.full(len(b), -1)
    for h, base in ((north, 0), (~north, 4)):
        q = np.quantile(l[h], [0.25, 0.5, 0.75])
        reg[h] = base + np.digitize(l[h], q)
    assert np.all(reg >= 0)
    return reg


def masks(u):
    n = len(u["d_pc"]); d = u["d_pc"]
    M = {"U": np.ones(n, bool), "S250": u["in250"], "Sshell": ~u["in250"]}
    fam = {"D": [], "S": [], "G": [], "W": [], "A": []}
    for a, b in DSL:
        k = f"D_{a:.0f}_{b:.0f}"; M[k] = (d >= a) & (d < b); fam["D"].append(k)
    reg = regions(u)
    for r in range(8):
        k = f"S_{r}"; M[k] = reg == r; fam["S"].append(k)
    for F, x in (("G", u["Gfaint"]), ("W", u["ruwe_max"]), ("A", u["theta"])):
        q = np.quantile(x, [1 / 3, 2 / 3]); t = np.digitize(x, q)
        for j in range(3):
            k = f"{F}_{j}"; M[k] = t == j; fam[F].append(k)
    for k in fam["D"]:
        M["Uminus_" + k] = ~M[k]
    for k in fam["S"]:
        assert M[k].sum() > 0
    return M, fam, reg


def gfit(gN, vt, f, rng, m):
    try:
        g, s, k, nb = H.gamma_fit(gN, vt, f, rng, m)
        return [g, s]
    except ValueError:
        return [float("nan"), float("nan")]


def boost_ug1(hyp, c, pool, oi, _orig=Mk.boost_of):
    """extra planted hypotheses for the twins: TP6_<f> (ceiling shape), SKY_<f> (1.25 in regions 0-3), MUT_<f> (1.40 in region 0)."""
    name, foot = hyp.split("_", 1) if "_" in hyp else (hyp, "")
    if name not in ("TP6", "SKY", "MUT"):
        return _orig(hyp, c, pool, oi)
    a0 = H.FOOT[foot]
    Mt = (c["M1_msun"] + c["M2_msun"]) * H.MSUN
    r3 = Mk.r3d_of(c, pool, oi)
    y = H.G * Mt / r3 ** 2 / a0
    if name == "TP6":
        return wbp.gamma_of_y(y, TP6[foot], wbp.y_extN(a0))
    g = G_SKY if name == "SKY" else G_MUT
    on = (c["_reg"] <= 3) if name == "SKY" else (c["_reg"] == 0)
    return np.where(on, wbp.gamma_of_y(y, g, wbp.y_extN(a0)), 1.0)
