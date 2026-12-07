"""MWC1 shared pieces (MWC1_CRITERIA.md): the stellar-density hook and the census table, exposing the interface of MWS1's
mws1_common so MWS1's committed drivers (mws1_tab.py, mws1_rows.py) run unchanged on it. Generalises MWS2's hook
(closure_2026_12_07/MWS2_lian_profile_milky_way/run/mws2_common.py) from two shapes to composite censuses.

Hook (as MWS2): text-mode reads of CFG532's `b_st = Base("B1_stars", rho_stars)` line and CFG553's `rho_b1` line are each
asserted to occur once and routed through hook(...). hook returns, for the current tag's shape,
  'mcmillan'  McMillan 2017's own function (controls),
  'lian'      MWS2's Lian+2025 density (lian_profile.py, imported read-only from MWS2's run folder),
  'comp'      a composite census density: disc (shape X / F / L normalised to Sigma_sun at R0 = 8.122) + bulge (record's
              Binney & McMillan shape at mass Mb),
in each case rescaled on the SAME grid to McMillan's grid stellar mass, so that s = M / 5.43e10 keeps MWS1's meaning.
Gas is McMillan's HI + H2 throughout (unchanged). Nothing on disk is edited; binary reads are untouched.
"""
import builtins, io, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MWS1 = os.path.join(ROOT, "closure_2026_12_07", "MWS1_milky_way_stellar_mass_census", "run")
MWS2 = os.path.join(ROOT, "closure_2026_12_07", "MWS2_lian_profile_milky_way", "run")
MCM, MCM_ERR = 5.43e10, 0.57e10
MUT = "0"                     # MWS1's own switch stays off; MWC1's twin is the tag C_MUTATE (hook skipped)
OLD_SLIST = "S_LIST = [1 - DS, 1 - DS / 2, 1.0, 1 + DS / 2, 1 + DS]"
sys.path.insert(0, MWS2)
import lian_profile as LP     # noqa: E402  (read-only import of MWS2's density)

_INP = os.path.join(HERE, "mwc1_inputs.json")
_IN = json.load(open(_INP)) if os.path.exists(_INP) else {"census": {}}
CENSUS = {k: (v["M"], v["err"]) for k, v in _IN["census"].items()}
SPEC = {k: v["spec"] for k, v in _IN["census"].items()}
TAG = None
HERE_RUN = HERE


def set_tag(tag):
    global TAG
    assert tag in CENSUS, tag
    TAG = tag


def s_list(tag):
    mc, me = CENSUS[tag]
    return [(mc + k * me) / MCM for k in (-1.0, -0.5, 0.0, 0.5, 1.0)]


def new_slist(tag):
    mc, me = CENSUS[tag]
    return f"S_LIST = [({mc!r} + _k * {me!r}) / {MCM!r} for _k in (-1.0, -0.5, 0.0, 0.5, 1.0)]  # MWC1 census {tag}"


def sub(src, pairs, mutate_skip=()):
    for a, b, n in pairs:
        assert src.count(a) == n, (a, src.count(a), n)
        src = src.replace(a, b)
    return src


def outdir(tag):
    d = os.path.join(HERE_RUN, "out", tag)
    os.makedirs(d, exist_ok=True)
    return d


# ------------------------------------------------------------------ the composite census density (criteria section 2)
PC2 = 1e6
R0 = 8.122
# McMillan 2017 Table 3 discs, as CFG514 (copied; K0 checks the copy against cfg514's rho_stars_only)
S0_THIN, RD_THIN, ZD_THIN = 896.0 * PC2, 2.50, 0.300
S0_THICK, RD_THICK, ZD_THICK = 183.0 * PC2, 3.02, 0.900
RD_LN16 = 2.64                # Licquia & Newman 2016 disc scale length (F shape outer exponential)
R_FLAT_IN, R_FLAT_OUT = 3.5, 7.5


def _vert_lian(z):
    """Lian+2025 Table 1 thin + thick exponentials (unit surface density), as MWS2."""
    z = np.abs(z)
    return (1 - LP.F_THICK) / (2 * LP.H_THIN) * np.exp(-z / LP.H_THIN) + LP.F_THICK / (2 * LP.H_THICK) * np.exp(-z / LP.H_THICK)


def sigma_X(R):
    """inward exponential (McMillan's thin + thick), unit Sigma at R0."""
    s = lambda r: S0_THIN * np.exp(-r / RD_THIN) + S0_THICK * np.exp(-r / RD_THICK)
    return s(np.asarray(R, float)) / s(R0)


def rho_X_unit(R, z):
    z = np.abs(z); R = np.asarray(R, float)
    thin = (S0_THIN / (2 * ZD_THIN)) * np.exp(-z / ZD_THIN - R / RD_THIN)
    thick = (S0_THICK / (2 * ZD_THICK)) * np.exp(-z / ZD_THICK - R / RD_THICK)
    return (thin + thick) / (S0_THIN * math.exp(-R0 / RD_THIN) + S0_THICK * math.exp(-R0 / RD_THICK))


def sigma_F(R):
    """flat inner disc: zero inside 3.5 kpc, flat at Sigma(7.5) on 3.5-7.5, exponential R_d 2.64 outside; unit at R0."""
    R = np.asarray(R, float)
    ex = np.exp(-(R - R0) / RD_LN16)
    flat = math.exp(-(R_FLAT_OUT - R0) / RD_LN16)
    return np.where(R < R_FLAT_IN, 0.0, np.where(R < R_FLAT_OUT, flat, ex))


def sigma_L(R):
    """Lian+2025's measured disc shape (MWS2's sigma_disc), unit at R0."""
    return LP.sigma_disc(np.asarray(R, float)) / float(LP.sigma_disc(R0))


def bulge_unit(R, z):
    """record's bulge shape, unit mass (Msun^-1 kpc^-3 per Msun)."""
    return LP._bulge_shape(R, z) / LP._bulge_unit_mass()


def make_comp(disc, Sigma0, Mb):
    """absolute density (Msun/kpc^3): disc shape at Sigma_sun = Sigma0 (Msun/pc^2) at R0 + bulge of mass Mb."""
    S0 = Sigma0 * PC2
    if disc == "X":
        dfun = lambda R, z: S0 * rho_X_unit(R, z)
    elif disc == "F":
        dfun = lambda R, z: S0 * sigma_F(R) * _vert_lian(z)
    elif disc == "L":
        dfun = lambda R, z: S0 * sigma_L(R) * _vert_lian(z)
    else:
        raise ValueError(disc)
    return lambda R, z: dfun(R, z) + Mb * bulge_unit(R, z)


def disc_mass(disc, Sigma0, Rmax=60.0, n=600001):
    R = np.linspace(0.0, Rmax, n)
    sig = {"X": sigma_X, "F": sigma_F, "L": sigma_L}[disc](R)
    return float(2 * math.pi * np.trapz(sig * R, R) * Sigma0 * PC2)


def density_for(spec, rho_mcm_stars):
    k = spec["kind"]
    if k == "mcmillan":
        return rho_mcm_stars
    if k == "lian":
        return LP.rho_lian
    if k == "comp":
        return make_comp(spec["disc"], spec["Sigma0"], spec["Mb"])
    raise ValueError(k)


_CACHE = {}


def _grid_mass(fun, GR):
    return float(2 * np.sum(2 * math.pi * fun(GR.RR, GR.ZZ) * GR.VOL))


def hook(rho_mcm_stars, GR=None):
    spec = SPEC[TAG]
    if spec["kind"] == "mcmillan":
        return rho_mcm_stars
    f = density_for(spec, rho_mcm_stars)
    if "norm" not in _CACHE:
        assert GR is not None, "first hook call must carry the grid (CFG532's b_st line)"
        _CACHE["Mg_mcm"] = _grid_mass(rho_mcm_stars, GR)
        _CACHE["Mg_shape"] = _grid_mass(f, GR)
        _CACHE["norm"] = _CACHE["Mg_mcm"] / _CACHE["Mg_shape"]
    c = _CACHE["norm"]
    return lambda R, z: c * f(R, z)


PATCHES = {
    "cfg532_mw_curves.py": ('b_st = Base("B1_stars", rho_stars)',
                            'b_st = Base("B1_stars", __import__("mwc1_common").hook(rho_stars, GR))'),
    "cfg553_predict.py": ("return lambda R, z: s * rho_stars(R, z) + (rho_mcm(R, z) - rho_stars(R, z))",
                          "_hs = __import__(\"mwc1_common\").hook(rho_stars)\n    "
                          "return lambda R, z: s * _hs(R, z) + (rho_mcm(R, z) - rho_stars(R, z))"),
}
PATCH_LOG = []
_open = builtins.open


def _hooked_open(file, mode="r", *a, **k):
    if isinstance(file, (str, os.PathLike)) and "b" not in mode and "w" not in mode and "a" not in mode:
        base = os.path.basename(os.fspath(file))
        if base in PATCHES and os.path.dirname(os.path.abspath(os.fspath(file))).startswith(os.path.join(ROOT, "campaign_fresh_gravity")):
            txt = _open(file, mode, *a, **k).read()
            old, new = PATCHES[base]
            assert txt.count(old) == 1, (base, txt.count(old))
            if SPEC[TAG].get("mutate_skip_hook"):
                PATCH_LOG.append(base + " (SKIPPED: mutation)")
                return io.StringIO(txt)
            PATCH_LOG.append(base)
            return io.StringIO(txt.replace(old, new))
    return _open(file, mode, *a, **k)


def install():
    builtins.open = _hooked_open
