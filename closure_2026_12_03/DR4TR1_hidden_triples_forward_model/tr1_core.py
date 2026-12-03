"""DR4TR1 shared core (criteria FROZEN_CRITERIA.md, committed alone first as cc97183313).

The companion population (section 1; every number PROVISIONAL, from memory) and its Gaia response through DR4CS1's H4 detector
model (cs1_h4: relative_orbit_fit, mg_of_mass_ext, Model with the frozen calibration cs1_h4_calib.json; imported read-only).
POST HOC, information only. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CS1 = os.path.join(ROOT, "closure_2026_12_03/DR4CS1_shell_250_500pc")
sys.path.insert(0, CS1)
import cs1_h4 as H4  # noqa: E402  (read-only: detector model and calibration)
sys.path.pop(0)

# ---------------------------------------------------------------- population (criteria section 1)
CENTRAL = dict(sf=1.0, muP=5.03, sdP=2.28, gq=0.0, ecc="u09")
BRACKETS = {"F_lo": ("sf", 0.75), "F_hi": ("sf", 1.5), "P_lo": ("muP", 4.6), "P_hi": ("muP", 5.4),
            "Q_lo": ("gq", -0.5), "Q_hi": ("gq", 0.5), "E_lo": ("ecc", "u05"), "E_hi": ("ecc", "thermal")}
TWINS = {"TW0": ("sf", 0.0), "TW2": ("sf", 2.0)}
VID = {"C": 0, "F_lo": 1, "F_hi": 2, "P_lo": 3, "P_hi": 4, "Q_lo": 5, "Q_hi": 6, "E_lo": 7, "E_hi": 8, "HI": 9, "LO": 10,
       "TW0": 11, "TW2": 12}
Q_LO = 0.1
P_CIRC_D, STAB = 12.0, 1.0 / 3.0
RUWE_EDGES = (1.0127, 1.0386)
CORNERS_FILE = os.path.join(HERE, "tr1_corners.json")


def pop_of(name):
    p = dict(CENTRAL)
    if name in BRACKETS:
        k, v = BRACKETS[name]; p[k] = v
    elif name in TWINS:
        k, v = TWINS[name]; p[k] = v
    elif name in ("HI", "LO"):
        cj = json.load(open(CORNERS_FILE))
        for item, (k, v) in cj[name].items():
            p[k] = v
    elif name != "C":
        raise ValueError(name)
    return p


def frac(m, sf):
    return np.minimum(np.interp(m, [0.6, 0.8], [0.27, 0.46]) * sf, 1.0)


def draw_companions(Mv, s_au, rng, pop):
    """one draw per star; every star consumes the same number of random numbers (streams stay aligned)."""
    n = len(Mv)
    u = rng.random(n)
    logP = rng.normal(pop["muP"], pop["sdP"], n)
    uq = rng.random(n)
    g1 = pop["gq"] + 1.0
    q = (Q_LO ** g1 + uq * (1 - Q_LO ** g1)) ** (1 / g1)
    ue = rng.random(n)
    if pop["ecc"] == "u09":
        e = 0.9 * ue
    elif pop["ecc"] == "u05":
        e = 0.5 * ue
    else:
        e = 0.95 * np.sqrt(ue)
    ci = rng.uniform(-1, 1, n); Om = rng.uniform(0, 2 * np.pi, n); om = rng.uniform(0, 2 * np.pi, n); M0 = rng.uniform(0, 2 * np.pi, n)
    Pd = 10 ** logP
    e = np.where(Pd < P_CIRC_D, 0.0, e)
    Pyr = Pd / 365.25
    a = (Pyr ** 2 * Mv * (1 + q)) ** (1 / 3)
    has = (u < frac(Mv, pop["sf"])) & (a < STAB * s_au)
    return dict(has=has, q=q, Mc=q * Mv, Pyr=Pyr, a=a, e=e, ci=ci, Om=Om, om=om, M0=M0)


_MOD = {}


def model():
    if not _MOD:
        calib = json.load(open(H4.CALIB))
        _MOD["m"] = H4.Model(H4.TABLES250, calib)
    return _MOD["m"]


def star_response(Mv, Gv, dv, s_au, rng, pop):
    """H4's star_response (cs1_h4.py) with this lane's population draw and without the DR4CS1 Q screens. Per star: added proper
    motion (mas/yr, E and N: the photocentre motion the 4-parameter fit absorbs), companion mass in the wide orbit, blend Delta G,
    RUWE proxy, and the star-level removal flags (cut 7, 8, 13) and the astrometric detection flag (cut 12 stand-in)."""
    mod = model()
    n = len(Mv)
    C = draw_companions(Mv, s_au, rng, pop)
    zr = rng.standard_normal(n)
    idx = np.flatnonzero(C["has"])
    var_u, pm4_u, pm3_u, proj = H4.relative_orbit_fit(C, idx, rng)
    MGv = Gv - 5 * np.log10(dv / 10.0)
    Mc = C["Mc"][idx]
    MGc = H4.mg_of_mass_ext(Mc)
    lr = np.where(np.isfinite(MGc), 10 ** (-0.4 * (MGc - MGv[idx])), 0.0)
    beta = lr / (1 + lr)
    Bf = C["q"][idx] / (1 + C["q"][idx])
    G2 = np.where(np.isfinite(MGc), MGc + 5 * np.log10(dv[idx] / 10.0), np.inf)
    a_mas = C["a"][idx] * 1000.0 / dv[idx]
    rho = a_mas * proj / 1000.0
    resolved = rho >= H4.RHO_RES
    fac = np.where(resolved, -Bf, beta - Bf)
    dMG_c = np.where(resolved, 0.0, -2.5 * np.log10(1 + lr))
    ipd = (rho >= H4.RHO_IPD) & (rho < H4.RHO_RES) & (G2 - Gv[idx] < H4.DG_IPD)
    cut13 = resolved & (G2 < H4.G_TRIPLE)
    var = np.zeros(n); pm = np.zeros((n, 2)); dMG = np.zeros(n)
    var[idx] = var_u * (a_mas * fac) ** 2
    pm[idx] = pm4_u * (a_mas * fac)[:, None]
    dMG[idx] = dMG_c
    f8 = np.zeros(n, bool); f8[idx] = ipd
    f13 = np.zeros(n, bool); f13[idx] = cut13
    Gb = Gv + dMG
    exc = var / mod.sig_eff(Gb) ** 2
    ruwe = np.sqrt(mod.ruwe0(Gb, zr) ** 2 + exc)
    nss = exc > mod.D_N
    return dict(has=C["has"], pm=pm, Mc=np.where(C["has"], C["Mc"], 0.0), dMG=dMG, ruwe=ruwe, f7=ruwe >= 1.4, f8=f8, f13=f13, nss=nss)


def pair_state(M1, M2, G1, G2, d, s_au, rng, pop, cut12):
    """both stars of each pair (star 1 then star 2 from the same stream)."""
    r1 = star_response(M1, G1, d, s_au, rng, pop)
    r2 = star_response(M2, G2, d, s_au, rng, pop)
    fail = r1["f7"] | r2["f7"] | r1["f8"] | r2["f8"] | r1["f13"] | r2["f13"]
    if cut12:
        fail |= r1["nss"] | r2["nss"]
    return dict(pm1=r1["pm"], pm2=r2["pm"], Mc=r1["Mc"] + r2["Mc"], dG1=r1["dMG"], dG2=r2["dMG"], fail=fail,
                ruwe_max=np.fmax(r1["ruwe"], r2["ruwe"]), has1=r1["has"], has2=r2["has"])


def put(st, idx, new):
    for k, v in new.items():
        st[k][idx] = v


def empty_state(n):
    return dict(pm1=np.zeros((n, 2)), pm2=np.zeros((n, 2)), Mc=np.zeros(n), dG1=np.zeros(n), dG2=np.zeros(n), fail=np.zeros(n, bool),
                ruwe_max=np.zeros(n), has1=np.zeros(n, bool), has2=np.zeros(n, bool))


def full_state(c, G1, G2, idx, rng, pop, cut12):
    st = pair_state(c["M1_msun"][idx], c["M2_msun"][idx], G1[idx], G2[idx], c["d_pc"][idx], c["sep_kAU"][idx] * 1e3, rng, pop, cut12)
    return st
