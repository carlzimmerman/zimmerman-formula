"""WBM17: the table of pairs and the reading. Made-up skies, shapes and the registered gamma are WBM8's (`wbm8.py`), unchanged; here only the pairs, the solved stars' mass and errors, and the hidden stars' share differ.
`python3 -B wbm17_lib.py table` writes the table; real motions go into a separate locked file that only `wbm17_read.py` opens. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
np.seterr(all="ignore")
REPO = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(REPO / "closure_2026_12_24" / "WBM8_blind_rebuild"))
import wbm8 as W, wbm8_data as B
P = B.P; OUT = REPO / "_external_data" / "wbm17"; OLD = REPO / "_external_data" / "wbm8"
INNER = 1.35                                                           # both stars of a solved orbit against the star the light alone tells of; only a scale, held by the strong pairs
SHAPE, SHCOV, SIZE = None, None, (1.48, 1.83, 1.99)                     # WBM8's own measurements on ordinary pairs


def bias(T):
    """Gaia's parallax offset, star by star, as in WBM8: the list of PZA1, else the mean of the 8 most alike stars on it"""
    tab = np.genfromtxt(REPO / "closure_2026_12_22/PZA1_star_by_star_parallax/pza1_bias.csv", delimiter=",", skip_header=1, dtype=[("i", "i8"), ("p", "f8"), ("z", "f8")]); tab = tab[np.isfinite(tab["z"])]; tab = tab[np.argsort(tab["i"])]
    A = np.load(B.SIDE / "stage_A.npz"); ids = A["source_id"]; o = np.argsort(ids); at = o[np.minimum(np.searchsorted(ids, tab["i"], sorter=o), len(o) - 1)]; q = ids[at] == tab["i"]; at, z = at[q], tab["z"][q]
    e = np.radians(23.4392911); X = lambda G, c, r, d: np.stack([G, np.where(np.isfinite(c), c, 1.5), np.sin(np.radians(d)) * np.cos(e) - np.cos(np.radians(d)) * np.sin(e) * np.sin(np.radians(r))], 1).astype(float)
    x = X(A["phot_g_mean_mag"][at], A["bp_rp"][at], A["ra"][at], A["dec"][at]); sd = x.std(0); _, nn = cKDTree(x / sd).query(X(T["phot_g_mean_mag"], T["bp_rp"], T["ra"], T["dec"]) / sd, 8); print("offset from", len(z), "stars, middle %.4f mas" % np.median(z)); return z[nn].mean(1)


def mass(MG):
    """the pipeline's mass, carried on below its last star (M_G 11.1): usual masses of red dwarfs, joined there"""
    x = np.array([11.1, 12., 13., 14., 15., 16.]); y = np.array([.29, .22, .16, .125, .103, .092]); return np.where(MG <= 11.1, P.mass_of_MG(MG), P.mass_of_MG(11.1) * np.interp(MG, x, y / y[0]))


def table():
    T = dict(np.load(OUT / "stars.npz")); C = dict(np.load(OUT / "cand.npz")); T["bias"] = bias(T); a = np.r_[C["Ua"], C["Ra"]]; b = np.r_[C["Ub"], C["Rb"]]; far = np.r_[np.zeros(len(C["Ua"]), bool), np.ones(len(C["Ra"]), bool)]
    D = B.build(T, a, b, np.full(len(a), np.nan)); sa, sb = np.isfinite(T["per"][a]), np.isfinite(T["per"][b])
    g = lambda k: T["phot_g_mean_mag"][k] - 5 * np.log10(D["d"] / 10); D["M1"], D["M2"] = mass(g(a)) * np.where(sa, INNER, 1), mass(g(b)) * np.where(sb, INNER, 1); M = D["M1"] + D["M2"]; D["vc0"] = D["vc0"] * np.sqrt(M / D["M"]); D["vt0"] = D["vt0"] * np.sqrt(D["M"] / M); D["M"] = M
    D.update(far=far, sa=sa, sb=sb, ka=T["kind"][a], kb=T["kind"][b], G2=T["phot_g_mean_mag"][b], zplx=(D["p1"] - T["parallax"][b]) / np.hypot(T["parallax_error"][a], T["parallax_error"][b]), per=np.fmax(T["per"][a], T["per"][b]), mpa=T["ipd_frac_multi_peak"][a], G1=T["phot_g_mean_mag"][a], ea2=np.stack([T["pmra_error"][a], T["pmdec_error"][a]], 1).astype(float) ** 2, eb2=np.stack([T["pmra_error"][b], T["pmdec_error"][b]], 1).astype(float) ** 2)
    D["err"] = 4.74047e-3 * D["d"] * np.sqrt(.5 * (D["ca"] + D["cd"])) / B.vc_kms(D["M"], D["s"])       # error of one part of the motion over the circular speed
    np.savez(OUT / "locked_motion.npz", id1=D["id1"], id2=D["id2"], dv=D.pop("dv"), raw=D.pop("raw"), vt0=D.pop("vt0")); np.savez(OUT / "table.npz", **D); print("pairs", len(a), "far", int(far.sum()))


def dress(D):
    """the few extra columns the made-up skies need (as wbm8.load)"""
    D = dict(D); D["wide"] = False; D["uo"] = np.stack([-D["u"][:, 1], D["u"][:, 0]], 1); D["kd"] = W.K * D["d"] / 1e3; D["fin"] = .44428 * D["p1"] ** 1.5 * D["th"] ** -.5; D["vc"] = B.vc_kms(D["M"], D["s"]); D["gN"] = P.G * D["M"] * P.MSUN / (D["s"] * P.KAU) ** 2
    L11 = np.sqrt(D["ca"]); L21 = D["cx"] / L11; D["L"] = (L11, L21, np.sqrt(np.maximum(D["cd"] - L21 ** 2, 0))); return D


def cut(D, q): return {k: (v[q] if isinstance(v, np.ndarray) and len(v) == len(q) else v) for k, v in D.items()}


def pairs(smin=2., errmax=.10, pmax=1500., extra=None):
    D = dict(np.load(OUT / "table.npz")); q = (D["s"] > smin) & (D["s"] < 30) & (D["err"] < errmax) & (D["per"] < pmax)
    if extra is not None: q &= extra(D)
    return dress(cut(D, q))


def corners(n, seed=3, name="main"):
    """n draws of WBM8's measured orbit shapes, with their errors"""
    import json; j = json.loads((OLD / "wbm8_fit.json").read_text())[name]; return W.draw_corners(np.array(j["c"]), np.array(j["V"]), n, seed)


MOD = None


def made(D, al, seed, grav=None, f=.09, scatter=.12, scale=1., size=SIZE, eh=1., eall=1., **kw):
    """one made-up sky on the pairs of D: motions (km/s). f = share of pairs with a star not solved; scatter, scale = true mass of solved stars; eh, eall = true errors of the solved stars' and of all motions over the stated ones"""
    g = np.random.default_rng([17, seed]); n = len(D["s"]); E = dict(D); fa = np.where(D["sa"], scale * np.exp(scatter * g.standard_normal(n)), 1); fb = np.where(D["sb"], scale * np.exp(scatter * g.standard_normal(n)), 1); E["M"] = D["M1"] * fa + D["M2"] * fb; E["M2"] = D["M2"] * fb
    if eh != 1 or eall != 1:
        ka, kb = np.where(D["sa"], eh, 1) ** 2 * eall ** 2, np.where(D["sb"], eh, 1) ** 2 * eall ** 2; E["ca"] = D["ea2"][:, 0] * ka + D["eb2"][:, 0] * kb; E["cd"] = D["ea2"][:, 1] * ka + D["eb2"][:, 1] * kb; r = np.sqrt(E["ca"] * E["cd"] / (D["ca"] * D["cd"])); E["cx"] = D["cx"] * r; L11 = np.sqrt(E["ca"]); L21 = E["cx"] / L11; E["L"] = (L11, L21, np.sqrt(np.maximum(E["cd"] - L21 ** 2, 0)))
    return W.sky(E, al, W.Size(size), g, grav, f=f, **kw)


def readings(D, v):
    """gamma of the registered fit on both footings, and the plain ratio: ln of middle speed below a0 over above 4 a0"""
    global MOD
    if MOD is None: MOD = W.model_medians()
    x = np.hypot(v[:, 0], v[:, 1]) / D["vc"]; o = {}
    for ft in ("can", "alt"):
        y = D["gN"] / W.A0[ft]; o[ft] = W.gamma(D["gN"], x, ft, MOD, range(900, 904))[0]; o["q" + ft] = np.log(np.nanmedian(x[y < 1]) / np.nanmedian(x[y > 4]))
    return o


if __name__ == "__main__" and sys.argv[1:] == ["table"]: table()
