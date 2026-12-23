"""XCP1: the sky's clusters and their simulated twins in the one form that xcp1_fit.py reads."""
import json; from xcp1_fit import *; W = os.path.join(X, "xcp1")
def bins(kids, z, src):
    """source bins used by a cluster: only those that hold no surplus of sources near clusters (counts, seen before the freeze)"""
    b = np.zeros((len(z), 6), bool); lo = z < .2
    if kids: b[:, 3:5] = True; b[lo, 2] = src == "far"
    else: b[:, 3] = True; b[lo, 2] = src == "far"
    if src == "all": b[:] = False; b[:, 1:5] = True
    return b
def sky(o=MAIN, part="both", tag=""):
    d = np.load(W + f"/clusters{tag}.npz"); n = len(d["z"]); z, M = d["z"], d["M"]; s = M / (r200(M, z) * 1e3) ** 2 / 1e6 / S0; C = dict(z=z, M=M, kids=d["kids"], vx=v200(M, z), win=WIN(d["type"]), I=d["I"], R=d["R"].astype(float), V=d["V"].astype(float), cp=F.complete(np.maximum(d["R"] * r200(M, z)[d["I"]] * 1e3, 30.), d["rc"])); [C.__setitem__(k, np.zeros((n, 10))) for k in ("T", "X", "D", "RT", "RD", "DQ", "VT")]
    for nm in ("kids", "decade"):
        if part not in ("both", nm): continue
        f = np.load(W + f"/shear_{nm}{tag}.npz"); i = f["idx"]; b = bins(nm == "kids", z[i], o["src"])[:, :, None]; O, Or = ((f[k] * b[:, :, None]).sum(1) for k in ("O", "Or")); v = (O[:, 1] ** 2).sum() / O[:, 2].sum(); t = s[i, None]; C["T"][i], C["X"][i], C["D"][i] = O[:, 0] * t / v, O[:, 1] * t / v, O[:, 2] * t ** 2 / v; C["RT"][i], C["RD"][i] = Or[:, 0] * t / v, Or[:, 2] * t ** 2 / v; C["DQ"][i] = O[:, 4] * t ** 3 / v
    C["VT"] = C["D"]; settle(C, o); C["w"] = weights(C, o); C["w"][C["D"].sum(1) <= 0] = 0; o_ = np.argsort(d["ra"]); C["grp"] = np.empty(n, int); C["grp"][o_] = np.arange(n) * 40 // n; C["sh"] = np.clip(np.searchsorted(F.SH, z, "right") - 1, 0, 4); return C
def box(nm, S, tag="0.1_40_0.12_1.0", o=MAIN, thin=None, sel=None, sky_=""):
    d = np.load(W + f"/twins{sky_}_{nm}_{tag}.npz"); src = d["src"]; n = len(src); MX = d["MX"]; vx = v200(MX, float(d["zb"])); g = np.random.default_rng(2).random(len(d["I"])); base = dict(z=S["z"][src], vx=vx, win=S["win"][src], sh=S["sh"][src]); vl = S["g"][src]; use = vl < 25; p = np.ones(5) if thin is None else thin
    def make(p):
        k = g < p[base["sh"][d["I"]]]; C = dict(base, I=d["I"][k], R=d["R"][k].astype(float), V=d["V"][k].astype(float)); C["cp"] = np.ones(k.sum()); return settle(C, o)
    for it in range(1 if thin is not None else 4):
        C = make(p)
        if thin is None: a = lambda c, q, u: c["n"][(c["sh"] == q) & u & (c["n"] >= o["nmin"])]; rt = np.array([a(S, q, S["g"] < 25).mean() / max(a(C, q, use).mean(), 1) if (S["sh"] == q).any() else 1. for q in range(5)]); p = np.clip(p * rt, .05, 1.)
    C["w"] = np.where((C["n"] >= o["nmin"]) & use, 1 / (np.minimum(vl, 25) + 3. / np.maximum(C["n"], 1) + .35 ** 2), 0.); C["g"] = np.ones(n); one = np.ones((n, 10)); C.update(T=d["Y"], X=0 * one, D=one, RT=0 * one, RD=one, DQ=0 * one, VT=one, grp=d["h"] % 40, thin=p, h=d["h"]); 
    if sel is not None: C["w"] = C["w"] * sel[src]
    return C
