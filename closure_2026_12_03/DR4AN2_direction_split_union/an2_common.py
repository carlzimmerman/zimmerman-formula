"""DR4AN2 shared helpers (POST HOC, information only; FROZEN_CRITERIA.md). Imports DR4UG1 / DR4CS1 / ARA5 code read-only.
kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys
sys.dont_write_bytecode = True
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4UG1_combined_gamma_empirical_error"))
import ug1_common as C   # noqa: E402  (read-only; brings DR4CS1's harness + mocks)
sys.path.pop(0)
H, Mk, wbp = C.H, C.Mk, C.wbp
FOOTS = ("canonical", "alt")
SAMPLES = ("250", "shell")
NCP_LB = (122.93192, 27.12825)
T_GC = np.array([1.0, 0.0, 0.0])
T_90 = np.array([0.0, 1.0, 0.0])          # (l, b) = (90, 0): the field direction rotated 90 deg about the Galactic pole
TP6 = {"canonical": 1.0725, "alt": 1.0900}
SEED_DATA_FIT, SEED_MOCK_FIT, SEED_PERM, SEED_RAND, SEED_MUT = 20261210, 20261211000, 20261212, 20261213, 20261214
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."


def unit_lb(l_deg, b_deg):
    l, b = np.radians(l_deg), np.radians(b_deg)
    return np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], axis=-1)


def local_frame(l_deg, b_deg, pole=None):
    """n (line of sight), E, N at each star; north defined by `pole` (default: the north celestial pole, frame of pa_deg)."""
    pole = unit_lb(*NCP_LB) if pole is None else pole
    n = unit_lb(l_deg, b_deg)
    E = np.cross(pole, n); E /= np.linalg.norm(E, axis=1)[:, None]
    N = np.cross(n, E)
    return n, E, N


def bearing(l_deg, b_deg, t, pole=None):
    n, E, N = local_frame(l_deg, b_deg, pole)
    t = np.asarray(t, float)
    return np.arctan2(np.einsum('ij,j->i', E, t), np.einsum('ij,j->i', N, t))


def psi_of(pa_deg, pa_ref):
    pa = np.radians(pa_deg)
    d = np.abs(np.arctan2(np.sin(pa - pa_ref), np.cos(pa - pa_ref)))
    return np.minimum(d, np.pi - d)


def classes(pa_deg, pa_ref):
    """DR4AN1's fold and threshold (the pipeline's anisotropy_split rule): PARALLEL if psi < 45 deg."""
    return psi_of(pa_deg, pa_ref) < np.pi / 4


def sep_dir_gal(l_deg, b_deg, pa_deg):
    """unit vector of the sky-projected separation (pa east of celestial north) in Galactic Cartesian, and the line of sight."""
    n, E, N = local_frame(l_deg, b_deg)
    pa = np.radians(pa_deg)[:, None]
    return np.sin(pa) * E + np.cos(pa) * N, n


def gfit(gN, vt, foot, rng, m):
    try:
        g, s, k, nb = H.gamma_fit(gN, vt, foot, rng, m)
        return float(g), float(s)
    except ValueError:
        return float("nan"), float("nan")


def split(gN, vt, par, foot, rng, base=None):
    """gamma_perp - gamma_par, PARALLEL fitted first then PERPENDICULAR from one generator."""
    base = np.ones(len(vt), bool) if base is None else base
    gp, sp = gfit(gN, vt, foot, rng, base & par)
    gq, sq = gfit(gN, vt, foot, rng, base & ~par)
    return dict(g_par=gp, s_par=sp, g_perp=gq, s_perp=sq, split=gq - gp, err=float(np.hypot(sp, sq)),
                n_par=int((base & par).sum()), n_perp=int((base & ~par).sum()))


def slope(gN, vt, c2, foot, rng, base=None):
    """four equal-count bins of cos^2 psi, gamma per bin, weighted LS slope of gamma on the bin's mean cos^2 psi."""
    base = np.ones(len(vt), bool) if base is None else base
    q = np.quantile(c2[base], [0.25, 0.5, 0.75]); b = np.digitize(c2, q)
    x, y, s = [], [], []
    for j in range(4):
        m = base & (b == j)
        g, sg = gfit(gN, vt, foot, rng, m)
        x.append(float(c2[m].mean())); y.append(g); s.append(sg)
    x, y, s = map(np.asarray, (x, y, s))
    ok = np.isfinite(y) & np.isfinite(s) & (s > 0)
    if ok.sum() < 3:
        return dict(slope=float("nan"), err=float("nan"), g=y.tolist(), x=x.tolist())
    w = 1 / s[ok] ** 2; X = x[ok]; Y = y[ok]
    xb = np.sum(w * X) / np.sum(w)
    Sxx = np.sum(w * (X - xb) ** 2)
    sl = float(np.sum(w * (X - xb) * Y) / Sxx)
    return dict(slope=sl, err=float(1 / np.sqrt(Sxx)), g=y.tolist(), s=s.tolist(), x=x.tolist())


def rb_split(sk, vt, par, base=None):
    base = np.ones(len(vt), bool) if base is None else base
    a = H.rb_stat(sk, vt, base & par); b = H.rb_stat(sk, vt, base & ~par)
    return dict(rb_par=a["wmean"], e_par=a["werr"], rb_perp=b["wmean"], e_perp=b["werr"], split=b["wmean"] - a["wmean"],
                err=float(np.hypot(a["werr"], b["werr"])))


def load_all():
    """per sample: c (non-velocity columns), star, v_perp (km/s), gN, vt, sk (the 250 pc order = the registered catalogue)."""
    out = {}
    for s in SAMPLES:
        c, star = C.load(s)
        v = C.load_vel(s, c)
        Mt = (c["M1_msun"] + c["M2_msun"]) * H.MSUN; sm = c["sep_kAU"] * H.KAU
        gN = H.G * Mt / sm ** 2; vt = v * 1e3 / np.sqrt(H.G * Mt / sm)
        out[s] = dict(c=c, star=star, v=v, gN=gN, vt=vt, sk=np.asarray(c["sep_kAU"], float))
    return out
