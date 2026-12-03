"""DR4ML1 shared helpers (FROZEN_CRITERIA.md, committed alone first as 0635966d61). POST HOC, information only.

Imports read-only: DR4SR1's sr1_skies (which imports DR4SX1's sx1_run and DR4CS1's cs1_mocks: socket guard, pipeline and DP8
hash checks) and DR4EST1's est1_common (the frozen fit's maths with k free and k fixed). Nothing in another lane's folder is
edited. In memory only: sx1_run.mock_x is wrapped to keep its last output (for the mock gN), sx1_run.boost_add is wrapped
to add this lane's twin hypotheses, and for sample V sx1_run.cut_ok is replaced by DR4UX1's cut_ok_shell (copied below,
identical apart from the function name's scope).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
No line here says data confirm, support, rule out or close anything."""
import sys
sys.dont_write_bytecode = True
import csv, hashlib, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4SR1_slight_rise_templates"))
import sr1_skies as SK  # noqa: E402
sys.path.pop(0)
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4EST1_estimator_anatomy"))
import est1_common as E  # noqa: E402
sys.path.pop(0)
SR, CM, H, wbp, nz = SK.SR, SK.CM, SK.H, SK.wbp, SK.nz
G, MSUN = SR.G, SR.MSUN

HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."
FOOTS = ("canonical", "alt")
SHA = {"U": "d33195d271bf28f6f961354b84cd1ad9417072f034d06aba1b6818313d07a199",
       "V": "f1e214a6aaa8221a1621f4629e2184fb207a02c422473bdb0d4349fa330060a3"}
NPAIRS = {"U": 23524, "V": 27418}
EXTDIR = {"U": os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract"),
          "V": os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")}
DWIN = {"U": (0.0, 250.0), "V": (250.0, 500.0)}
SEED_MAIN = {"U": 20261261000, "V": 20261261500}
SEED_TW = {"U": 20261262000, "V": 20261262500}
SEED_BOOT, SEED_FDRAW, SEED_FIT_SKY, SEED_FIT_DATA = 20261263, 20261264, 20261265, 20261203
R_MAIN, N_TW, N_BOOT, N_FDRAW = 64, 20, 300, 20
RUWE_CLEAN, RUWE_TOP = 1.0127, 1.0386
A_EDGES = {"U": (14.828, 16.165), "V": (14.541, 15.916)}
CEIL = {"canonical": 0.0725, "alt": 0.0900}
REG250 = {"canonical": 0.1375, "alt": 0.1575}
BINS = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]
CAL, TEST, CAL01, CAL12 = (0.3, 2.0), (2.0, 30.0), (0.3, 1.0), (1.0, 2.0)
NCLS = 6
TWIN_HYPS = ["H0", "MERR", "TP6_canonical", "G125", "COMP", "MUTC3"]
VTCAP = wbp.VTCAP
MUT_F = 1.15


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def mass_class(m1, m2):
    """criteria section 2 (C1..C6)."""
    hi, lo = np.maximum(m1, m2), np.minimum(m1, m2)
    cls = np.select([lo >= 0.8, (hi >= 0.8) & (lo >= 0.5), (hi >= 0.8) & (lo < 0.5), (hi < 0.8) & (lo >= 0.5),
                     (hi < 0.8) & (hi >= 0.5) & (lo < 0.5), hi < 0.5], [1, 2, 3, 4, 5, 6], 0)
    assert np.all(cls > 0)
    return cls


def phi_merr(m):
    """TW-M's planted per-star true/pipeline mass factor."""
    return 1.0 + 0.30 * np.maximum(0.0, 0.9 - m)


def F_merr(m1, m2):
    return (phi_merr(m1) * m1 + phi_merr(m2) * m2) / (m1 + m2)


def cut_ok_shell(o, star):
    """DR4UX1's cut_ok_shell (ux1_run.py), copied: DR4SX1's cut_ok with the distance window 250 <= d < 500 pc."""
    p1, p2 = o["p1"], o["p2"]
    e1, e2 = star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
        ok = (p1 > 0) & (p2 > 0) & (o["dist"] >= 250.0) & (o["dist"] < 500.0) & (p1 / e1 >= 40) & (p2 / e2 >= 40)
        ok &= np.abs(1000 / p1 - 1000 / p2) < np.minimum(4 * sd, 8)
        ok &= (o["sep_au"] > 300) & (o["sep_au"] < 100000) & (o["Mt"] > 0.464) & (o["Mt"] < 4.31)
        th = o["th"]
        ok &= np.abs(p1 - p2) / np.hypot(e1, e2) < np.where(th < 4, 6.0, 3.0)
        dmu, sdmu = SR.B.delta_mu_and_sigma(o["dE"], o["dN"], 0.0, 0.0, star["pmra_error1"], star["pmdec_error1"],
                                            star["pmra_error2"], star["pmdec_error2"])
        ok &= dmu < 0.44428 * p1 ** 1.5 * th ** -0.5 + 2 * sdmu
    return ok


# ---------------------------------------------------------------- in-memory wrappers
LAST = {}
_orig_mock_x = SR.mock_x


def _mock_x_keep(*a, **k):
    o = _orig_mock_x(*a, **k)
    LAST["o"] = o
    return o


SR.mock_x = _mock_x_keep
_prev_boost_add = SR.boost_add          # DR4SR1's wrapper (TP6_canonical etc.) around DR4SX1's boost_add


def boost_add_ml1(h, c, pool, oi, cu, cx):
    if h == "MERR":
        return np.sqrt(F_merr(c["M1_msun"], c["M2_msun"])), None
    if h == "MUTC3":
        return np.where(mass_class(c["M1_msun"], c["M2_msun"]) == 3, np.sqrt(MUT_F), 1.0), None
    if h == "G125":
        a0 = H.FOOT["canonical"]
        Mt = (c["M1_msun"] + c["M2_msun"]) * MSUN
        r3 = CM.r3d_of(c, pool, oi)
        return wbp.gamma_of_y(G * Mt / r3 ** 2 / a0, 1.25, wbp.y_extN(a0)), None
    return _prev_boost_add(h, c, pool, oi, cu, cx)


SR.boost_add = boost_add_ml1


# ---------------------------------------------------------------- loading
def load(sample, cat):
    """catalogue columns, data (s, vtilde, gN) from the pipeline's ingest_csv, star columns for the mocks."""
    assert sha256(cat) == SHA[sample], f"sample {sample}: sha256 differs from the committed record"
    rows = list(csv.DictReader(open(cat)))
    n = len(rows)
    assert n == NPAIRS[sample]
    fcol = lambda k: np.array([float(r[k]) for r in rows])
    c = {k: fcol(k) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance")}
    lo, hi = DWIN[sample]
    assert np.all((c["d_pc"] >= lo) & (c["d_pc"] < hi))
    sid1 = np.array([int(r["source_id1"]) for r in rows]); sid2 = np.array([int(r["source_id2"]) for r in rows])
    extra = dict(ruwe_max=fcol("ruwe_max"), in_reg=fcol("in_registered") > 0.5)
    gN_d, vt_d, _ = wbp.ingest_csv(cat)
    Sz = np.load(os.path.join(EXTDIR[sample], "stage_A.npz"))
    sid = Sz["source_id"]; o_ = np.argsort(sid)
    cz = np.load(os.path.join(EXTDIR[sample], "stage_G_corr_primary.npz")); cs_ = cz["source_id"]; co = np.argsort(cs_)
    star = {}
    kk = {t: o_[np.searchsorted(sid[o_], x)] for t, x in (("1", sid1), ("2", sid2))}
    for t, x in (("1", sid1), ("2", sid2)):
        assert np.all(sid[kk[t]] == x)
    for f in ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "pmra", "pmdec",
              "radial_velocity"):
        col = Sz[f]
        for t in ("1", "2"):
            star[f + t] = np.asarray(col[kk[t]], float)
        del col
    for t, x in (("1", sid1), ("2", sid2)):
        j = co[np.clip(np.searchsorted(cs_[co], x), 0, len(cs_) - 1)]
        have = cs_[j] == x
        star["r_pa" + t] = np.where(have, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(have, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
    del Sz, sid, o_
    return c, star, extra, gN_d, vt_d


def setup_mocks(sample, c, star):
    GL = SR.GL
    n = len(c["sep_kAU"])
    r1, r2 = star["radial_velocity1"], star["radial_velocity2"]
    has_rv = np.isfinite(r1) | np.isfinite(r2)
    vr_meas = np.where(np.isfinite(r1) & np.isfinite(r2), 0.5 * (r1 + r2), np.where(np.isfinite(r1), r1, np.where(np.isfinite(r2), r2, 0.0)))
    GL.update(c=c, star=star, n=n, has_rv=has_rv, vr_meas=vr_meas, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"))
    GL["pool_thermal"] = nz.orbit_pool(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
    GL["pool_flat"] = SR.orbit_pool_x(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), ecc="flat")
    if sample == "V":
        SR.cut_ok = cut_ok_shell
    return GL


def one_sky(h, seed, vi, tag):
    """one conditioned sky of hypothesis h: per-pair (s, vtilde, gN) as float32."""
    base = SR.base_draws(seed)
    sk, vt, info = SR.conditioned_sky(h, base, np.random.default_rng([seed, tag, vi]))
    o = LAST["o"]
    assert np.array_equal(o["vt"], vt) and len(vt) == SR.GL["n"]
    return sk.astype(np.float32), vt.astype(np.float32), o["gN"].astype(np.float32), info
