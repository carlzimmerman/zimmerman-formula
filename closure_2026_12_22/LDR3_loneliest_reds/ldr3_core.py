"""LDR3 core: need over held, q, of the loneliest red galaxies by star mass. Speed fit, Jeans step and weighing are LDR1's and LDR2's (imported, not changed). kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "cold" means cold dark energy, never a particle"""
import os, sys; sys.dont_write_bytecode = True; H3 = os.path.dirname(os.path.abspath(__file__)); Z3 = os.path.dirname(H3); sys.path[:0] = [os.path.join(Z3, "LDR1_weighed_ladder"), os.path.join(Z3, "LDR2_central_speed_fresh_sky"), os.path.join(Z3, "WFI2_same_average_company")]
from ldr2_core import *; import ldr1_core; from ldr1_fair import limits; ldr1_core.NS_ = np.exp(np.linspace(np.log(.04), np.log(40), 24)); H3 = os.path.dirname(os.path.abspath(__file__)); X3 = os.path.join(os.path.dirname(Z3), "_external_data", "ldr3"); T3 = os.path.join(H3, "tmp"); os.makedirs(X3, exist_ok=True); os.makedirs(T3, exist_ok=True)
EB = np.array([10.3, 10.6, 10.9, 11.1, 11.3, 11.8]); NE = 5; ISO = float(os.environ.get("LDR3_ISO", "1.0")); DRIFT = float(os.environ.get("LDR3_DRIFT", "0")); SUF = "_drift" if DRIFT else "" if ISO == 1. else f"_iso{ISO:g}"; DEEP = .4 * 1.73; AREA3 = "2650"; USE = dict(A=range(5), B=range(5), C=range(1, 5), D=range(5), E=range(5))      # C: too few pairs in its lightest bin
def real(nm, dv=False):
    """a real sample; speeds stay hidden unless asked for"""
    S = dict(np.load(os.path.join(X3, nm + SUF + ".npz"))); S["dv"] = S["dv"].astype(float) if dv else np.zeros(len(S["dv"])); S["R"] = S["R"].astype(float); return ready(S)
def ready(S): S["has"] = np.zeros(len(S["lm"]), bool); S["has"][S["i"]] = True; S["red"] = np.ones(len(S["lm"]), bool); return S
def ebins(S): return [S["has"] & S["ok"] & (S["lm"] >= a) & (S["lm"] < b) for a, b in zip(EB[:-1], EB[1:])]
_F = {}
def heldln(S, foot, g=.9, nb=100):
    """ln(weighed stars + 0.05 + g) per host, redraws in rows. Hosts without a central speed take the mean over the speeds of the loneliest hosts of sample A at their star mass"""
    f = _F.setdefault(foot, wfun(foot, NW)); lm = S["lm"]; s = S["S"]
    if np.isfinite(s).all(): W = [f(np.clip(s, np.log10(80), np.log10(400)), lm, b) for b in range(nb + 1)]
    else:
        A = dict(np.load(os.path.join(X3, "A" + SUF + ".npz"))); k = A["ok"] & np.isfinite(A["S"]); x = A["lm"][k] - 11.; p = np.polyfit(x, A["S"][k], 2); sd = np.std(A["S"][k] - np.polyval(p, x)); t = np.polyval(p, lm - 11.); W = [np.log(np.mean([np.exp(f(np.clip(t + u * sd, np.log10(80), np.log10(400)), lm, b)) for u in (-1.35, -.52, 0., .52, 1.35)], 0)) for b in range(nb + 1)]
    g = g[0] + g[1] * np.clip(lm - 11., -.6, .8) if isinstance(g, tuple) else g; return np.array([np.log(np.exp(w) + .05 + g) for w in W]).astype(np.float32)
def qs(S, LH, foot, use=range(5), nb=60, seed=11, **a):
    """ln q per bin: value and redraws (rows: bins)"""
    o = []; info = []
    for b in use: q, r = q_of(S, ebins(S)[b], LH, foot, nb=nb, seed=seed + b, **a); o.append(q); info.append((r["hosts"], r["pairs"], float(r["kms"][0]), float(S["lm"][r["H"]].mean())))
    return np.array(o), info
