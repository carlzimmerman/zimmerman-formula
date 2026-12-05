#!/usr/bin/env python3
"""AFS1 common pieces: constants, the law, the six leaves, the operators, the frozen filter points, targets and controls.
Criteria FROZEN_CRITERIA.md (6d1aa1590c). A hit is a description of data, not a theory; a null applies to this grammar,
these leaves and this run length only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import hashlib, os, sys
import numpy as np
sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
WORK = os.path.join(HERE, "work"); HELD = os.path.join(WORK, "heldout")
G = 6.674e-11; CL = 299792458.0; MS = 1.989e30; PC = 3.0857e16; KPC = 1e3 * PC; AU = 1.495978707e11
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); FEET = ("canonical", "alt")
VSTAR = dict(canonical=668.5e3, alt=807.9e3)          # v*(0), RTS1 section 5
LSTAR = 24.0 * PC                                       # the screen as the G1-G3 gate numbers were computed
CLASSES = ("SPARC", "XCOP", "LT", "DSPH", "KIDS", "HUD", "ELL")
LEAVES = ("ly", "lx", "lm", "lphi", "lrho", "le")
HEADER = ("A hit is a description of data, not a theory; a null applies to this grammar, these leaves and this run length only. "
          "G0, G1, G4, G5, G8, G9, G14 are NOT COMPUTABLE FROM A FORMULA; the owner's name for the theory needs every gate to pass "
          "with a certificate, which no regression delivers by itself. kappa = 1/2 and 5.41 FITTED. Footings never pooled. "
          "Rule 6 and P9 stay ADOPTED. The registered DR4 wide-binary label is UNDECIDED on both footings. Adopts nothing.")

def sha(path): return hashlib.sha256(open(path, "rb").read()).hexdigest()
def law(gN, a0):
    gN = np.asarray(gN, float); return 0.5 * gN + np.sqrt(0.25 * gN * gN + a0 * gN)

def leaves(gN, r, Msys, ge, a0, foot):
    """The six frozen leaves (section 2), log10, footing's own a0."""
    gN = np.asarray(gN, float); r = np.asarray(r, float); Msys = np.asarray(Msys, float); ge = np.asarray(ge, float)
    rM = np.sqrt(G * Msys / a0); rhoDE = 4 * a0 * a0 / (CL * CL * G); rhob = 3 * gN / (4 * np.pi * G * r)
    with np.errstate(all="ignore"):
        return dict(ly=np.log10(gN / a0), lx=np.log10(r / rM), lm=np.log10((G * Msys * a0) ** 0.25 / VSTAR[foot]),
                    lphi=np.log10(gN * r / CL ** 2), lrho=np.log10(rhob / rhoDE), le=np.log10(np.maximum(ge / a0, 1e-3)))

def sq(v): return v * v
def sw(v): return 1.0 / (1.0 + 10.0 ** (-np.clip(v, -300, 300)))
def sp(v): v = np.asarray(v, float); return np.maximum(v, 0) + np.log10(1 + 10.0 ** (-np.abs(v)))
OPS = dict(sq=sq, sw=sw, sp=sp, square=sq)
def eval_expr(expr, L):
    e = dict(OPS); e.update(L); e.update(one=1.0, two=2.0, half=0.5)
    with np.errstate(all="ignore"):
        v = eval(expr, {"__builtins__": {}}, e)
    n = len(next(iter(L.values())))
    return np.broadcast_to(np.asarray(v, float), (n,)).copy()

# ---------------- planted forms (section 5)
PLANT = dict(P1="sw(lm) * sp(lx)", P2="0.6 * sw(2.5 * lm) * sp(lx)")

# ---------------- frozen filter points (section 8): Solar System, outer globulars, wide binaries
GE_SUN = 1.778e-10; MSUN = MS
def filter_points(foot):
    """Leaves and g_N at Mars, Saturn (G3 S2), the three primary outer globulars (G6), 20 kAU wide binary (G2)."""
    import json
    a0 = A0[foot]; P = {}
    for nm, d_au in (("Mars", 1.524), ("Saturn", 9.537)):
        r = d_au * AU; gN = G * MSUN / r ** 2; P[nm] = dict(gN=gN, r=r, Msys=MSUN, ge=GE_SUN)
    gc = json.load(open(os.path.join(REPO, "campaign_fresh_gravity", "CFG332_globulars_three_routes", "cfg332_globulars_results.json")))["clusters"]
    for c in gc:
        if c["name"] in ("NGC 2419", "Pal 4", "Pal 14"):
            M = 1.67 * c["LV"] * MSUN; r = c["rhl"] * PC; Rg = c["RGC"] * KPC
            gmw = G * 6e10 * MSUN / (Rg + 3 * KPC) ** 2            # Hernquist, a = 3 kpc: g = GM/(r + a)^2
            P[c["name"]] = dict(gN=G * 0.5 * M / r ** 2, r=r, Msys=M, ge=gmw)
    s = 20e3 * AU; P["WB20kAU"] = dict(gN=G * 1.5 * MSUN / s ** 2, r=s, Msys=1.5 * MSUN, ge=GE_SUN)
    for k, p in P.items(): p["L"] = {q: np.atleast_1d(v) for q, v in leaves(p["gN"], p["r"], p["Msys"], p["ge"], a0, foot).items()}
    return P
S2_BOUND = dict(Mars=1.4e-15, Saturn=7.0e-15); WB_BAND = dict(canonical=(1.1614, 1.1814), alt=(1.1917, 1.2267))

def solar_gc_filter(Efun, foot, wrapper="W3", P=None):
    """True iff the expression passes G3's S2 line and G6's filter (|E| <= 0.01 dex at the outer globulars).
    W3: inside L* the law is screened; g = g_N 10^E + G M/L*^2. W0: g = g_N 10^F, no screen assumed."""
    P = P or filter_points(foot); a0 = A0[foot]
    for nm in ("Mars", "Saturn"):
        p = P[nm]; E = float(Efun(p["L"])[0])
        if not np.isfinite(E): return False
        anom = abs(p["gN"] * (10 ** min(E, 300) - 1)) + (G * p["Msys"] / LSTAR ** 2 if wrapper == "W3" else 0.0)
        if anom > S2_BOUND[nm]: return False
    for nm in ("NGC 2419", "Pal 4", "Pal 14"):
        E = float(Efun(P[nm]["L"])[0])
        if not np.isfinite(E) or abs(E) > 0.01: return False
    return True

def class_loss(res, cls, ncls=None):
    """Class-equal mean of class mean squared residual."""
    out = []
    for c in np.unique(cls): out.append(np.mean(res[cls == c] ** 2))
    return float(np.mean(out))

def load(foot, splits=(0, 1)):
    """Search (0) and validation (1) rows only. Held-out rows live in work/heldout and are never loaded here."""
    assert 2 not in splits, "held-out rows are read only by heldout_read.py"
    d = dict(np.load(os.path.join(WORK, f"data_{foot}.npz"), allow_pickle=True))
    m = np.isin(d["split"], splits); return {k: (v[m] if getattr(v, "shape", ()) and len(v) == len(m) else v) for k, v in d.items()}

def target(d, wrapper, foot, mode="real", tag=None):
    """W3: t = log10(g_obs/g_law); W0: t0 = log10(g_obs/g_N). Modes real / scrambled / planted (P1N0, P1N1, P2N0, P2N1)."""
    a0 = A0[foot]
    base = np.log10(d["gobs"] / law(d["gN"], a0)) if wrapper == "W3" else np.log10(d["gobs"] / d["gN"])
    if mode == "real": return base
    if mode == "scrambled":
        r = np.random.default_rng(20261205 + (0 if wrapper == "W3" else 1)); t = base.copy()
        for c in np.unique(d["cls"]):
            i = np.nonzero(d["cls"] == c)[0]; t[i] = t[i][r.permutation(len(i))]
        return t
    if mode == "planted":
        p, nn = tag.split("N"); L = {k: d[k] for k in LEAVES}; t = eval_expr(PLANT[p], L)
        if wrapper == "W0": t = t + np.log10(law(d["gN"], a0) / d["gN"])
        if nn == "1": t = t + d["err"] * np.random.default_rng(20261206).standard_normal(len(t))
        return t
    raise ValueError(mode)
