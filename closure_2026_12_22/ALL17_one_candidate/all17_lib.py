#!/usr/bin/env python3
"""ALL17 library (FROZEN_CRITERIA.md, committed alone first): the hand-set cold share and puff, on NWT33's graders (read-only).
Set NWT33_DIR to a scratch mirror of closure_2026_12_21/NWT_new_ways_to_a_theory/NWT33_wanted_share if that folder must not be written to (its G13a harness writes temporary files).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__))
N33 = os.environ.get("NWT33_DIR") or os.path.join(HERE, "..", "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT33_wanted_share"); sys.path.insert(0, os.path.abspath(N33))
import numpy as np
import nwt33_lib as L
FEET = L.FEET; mn = L.mn; LINE = 73.68; GRP = {"0.08-0.13": (0.08, 0.13), "0.15-0.25": (0.15, 0.25), "0.28-0.45": (0.28, 0.45), "0.5-1.1": (0.50, 1.10), "1.3-2.7": (1.30, 2.70)}
REC = {f: json.load(open(os.path.join(N33, "nwt33_curve.json")))[f + "|law|v"]["b"]["0"]["rec"] for f in FEET}
V1, V2, VP = 1000.0, 1700.0, 500.0                              # km/s: galaxies below V1, groups and clusters above V2, pivot of the power laws
def high(f, v): b, x0, n = REC[f][2:5]; return b + (1 - b) / (1 + np.exp(np.clip(n * (x0 - np.log(v)), -80, 80)))       # NWT33's best curve
FORMS = {"F1": 1, "F2": 2, "F3": 2, "F4": 3, "F5": 4}           # numbers chosen in galaxies
def sp_gal(form, q, v):
    """kept share and puff of a galaxy's lump of escape speed v; q = (s0, ks, p0, kp)"""
    s0, ks, p0, kp = q; u = v / VP; return np.minimum(s0 * u ** -ks, 1.0) * np.ones_like(u), np.maximum(p0 * u ** -kp, 1.0) * np.ones_like(u)
def sp(f, q, v):
    v = np.asarray(v, float); t = np.clip(np.log(v / V1) / math.log(V2 / V1), 0, 1); s, p = sp_gal(None, q, np.minimum(v, V1)); return s + (high(f, v) - s) * t, p + (1 - p) * t
def keep_of(f, q):
    def keep(M200, r, kind):
        c, R = L.pars(M200, L.ZT[kind]); k = L.CUT.get(kind, 1.0); s, p = sp(f, q, L.vesc(M200, kind)); x = np.maximum(r, 1e-12) / R; return s * mn(np.minimum(x / p, k) * c) / mn(np.minimum(x, k) * c)
    return keep
def lens_model(f, keep): return L.lens_vec(L.ev(keep, L.LL[:, None], np.maximum(L.RG, 1e-9)[None] * 1e3, "lens") * L.COLDF * L.LUMPL, f)
IXG = {g: np.array([b * 15 + i for b in range(4) for i in np.where((L.RR >= a) & (L.RR <= c))[0]]) for g, (a, c) in GRP.items()}; PG = {g: np.linalg.inv(L.COV[np.ix_(i, i)]) for g, i in IXG.items()}
def group_amps(m, d=None):
    """the gate's own second condition: least-squares amplitude of data over model per radius group, with its error"""
    d = L.DK if d is None else d; o = {}
    for g, i in IXG.items(): w = PG[g] @ m[i]; n = float(m[i] @ w); o[g] = (float(w @ d[i]) / n, n ** -0.5)
    return o
def g11a(m, d=None): c = L.krr(m, d); a = group_amps(m, d); return dict(chi2=c, groups=a, worst=max(abs(x - 1) / e for x, e in a.values()), ok=c <= LINE and all(abs(x - 1) <= 2 * e for x, e in a.values()))
show_g = lambda a: " ".join(f"{x:.2f}+-{e:.2f}" for x, e in a.values())
def pick(f, name):
    """the curve a later step uses, from all17_fit2_<foot>.json: lens = meets G11a and G10a, or, where no form does, the least G11a; mw = the least G11a that keeps G12 off FAILS; law = no cold component"""
    if name == "law": return None, "law alone, s = 0", None
    F = json.load(open(os.path.join(HERE, f"all17_fit2_{f}.json"))); assert not F["mutate"]
    if name == "lens" and "lens" in F["chosen"]: c = F["chosen"]["lens"]; return c["form"], "meets G11a and G10a in the fit", c["q"]
    tag = "|mw" if name == "mw" else "|free"; k = min((k for k in F["forms"] if k.endswith(tag) and (name != "mw" or F["forms"][k]["MW"] != "FAILS")), key=lambda k: F["forms"][k]["G11a"]["chi2"])
    return k.split("|")[0], "least G11a" + (" that keeps G12 off FAILS" if name == "mw" else "; no form meets it"), F["forms"][k]["q"]
