"""MWS2 shared pieces (MWS2_CRITERIA.md): the stellar SHAPE hook and the census table, exposing the same interface as
MWS1's mws1_common so MWS1's own drivers (mws1_tab.py, mws1_rows.py, mws1_kzd1.py) run unchanged on it.

The hook: every scorer (CFG553 tab -> LFL1 / MWB1, KDR4, KZD1, MWR1) builds its stellar component by reading CFG532's
source and executing the line `b_st = Base("B1_stars", rho_stars)`; CFG553 builds its P3 baryon density in `rho_b1`.
`install()` wraps builtins.open so that, for text reads of exactly those two files, that line (and that one) is replaced,
each asserted to occur exactly once, by a call through `hook(...)`:
  shape 'mcmillan' -> hook returns McMillan's function itself (controls: byte-identical to MWS1 by construction of path);
  shape 'lian'     -> hook returns the Lian+2025 stellar density, rescaled on the SAME grid to McMillan's grid stellar
                      mass, so that the census list s = M / 5.43e10 means exactly what it meant in MWS1.
Nothing on disk is edited; binary reads (sha checks) are untouched.
"""
import builtins, io, json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MWS1 = os.path.join(ROOT, "closure_2026_12_07", "MWS1_milky_way_stellar_mass_census", "run")
MCM, MCM_ERR = 5.43e10, 0.57e10
MUT = "0"                     # MWS1's own mutation switch stays off; MWS2's twin is the tag L*_MUTATE (hook skipped)
OLD_SLIST = "S_LIST = [1 - DS, 1 - DS / 2, 1.0, 1 + DS / 2, 1 + DS]"
_IN = json.load(open(os.path.join(HERE, "mws2_inputs.json")))
CENSUS = {k: (v["M"], v["err"]) for k, v in _IN["census"].items()}
SHAPE = {k: v["shape"] for k, v in _IN["census"].items()}
TAG = None


def set_tag(tag):
    global TAG
    assert tag in CENSUS, tag
    TAG = tag


def s_list(tag):
    mc, me = CENSUS[tag]
    return [(mc + k * me) / MCM for k in (-1.0, -0.5, 0.0, 0.5, 1.0)]


def new_slist(tag):
    mc, me = CENSUS[tag]
    return f"S_LIST = [({mc!r} + _k * {me!r}) / {MCM!r} for _k in (-1.0, -0.5, 0.0, 0.5, 1.0)]  # MWS2 census {tag}"


def sub(src, pairs, mutate_skip=()):
    for a, b, n in pairs:
        assert src.count(a) == n, (a, src.count(a), n)
        src = src.replace(a, b)
    return src


def outdir(tag):
    d = os.path.join(HERE, tag)
    os.makedirs(d, exist_ok=True)
    return d


# ------------------------------------------------------------------ Lian+2025 stellar density (frozen form, criteria section 2)
import lian_profile as LP     # noqa: E402  (the density function and its published parameters)

_CACHE = {}


def _grid_mass(fun, GR):
    return float(2 * np.sum(2 * math.pi * fun(GR.RR, GR.ZZ) * GR.VOL))


def hook(rho_mcm_stars, GR=None):
    """the stellar density every scorer will use for the current tag."""
    shape = SHAPE[TAG]
    if shape == "mcmillan":
        return rho_mcm_stars
    assert shape == "lian", shape
    key = id(GR) if GR is not None else "nogrid"
    if "norm" not in _CACHE:
        assert GR is not None, "first hook call must carry the grid (CFG532's b_st line)"
        _CACHE["norm"] = _grid_mass(rho_mcm_stars, GR) / _grid_mass(LP.rho_lian, GR)
        _CACHE["Mg_mcm"] = _grid_mass(rho_mcm_stars, GR)
    c = _CACHE["norm"]
    return lambda R, z: c * LP.rho_lian(R, z)


PATCHES = {
    "cfg532_mw_curves.py": ('b_st = Base("B1_stars", rho_stars)',
                            'b_st = Base("B1_stars", __import__("mws2_common").hook(rho_stars, GR))'),
    "cfg553_predict.py": ("return lambda R, z: s * rho_stars(R, z) + (rho_mcm(R, z) - rho_stars(R, z))",
                          "_hs = __import__(\"mws2_common\").hook(rho_stars)\n    "
                          "return lambda R, z: s * _hs(R, z) + (rho_mcm(R, z) - rho_stars(R, z))"),
}
PATCH_LOG = []
_open = builtins.open


class _Patched(io.StringIO):
    pass


def _hooked_open(file, mode="r", *a, **k):
    if isinstance(file, (str, os.PathLike)) and "b" not in mode and "w" not in mode and "a" not in mode:
        base = os.path.basename(os.fspath(file))
        if base in PATCHES and os.path.dirname(os.path.abspath(os.fspath(file))).startswith(os.path.join(ROOT, "campaign_fresh_gravity")):
            txt = _open(file, mode, *a, **k).read()
            old, new = PATCHES[base]
            assert txt.count(old) == 1, (base, txt.count(old))
            PATCH_LOG.append(base)
            return _Patched(txt.replace(old, new))
    return _open(file, mode, *a, **k)


def install():
    builtins.open = _hooked_open
