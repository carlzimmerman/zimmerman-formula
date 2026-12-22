"""WFI6: the simulation (UniverseMachine, hosts and pairs as stored by WFI2 at 2720 square degrees; file named in WFI6_MOCK) in this lane's form; worlds with the law. kappa = 1/2, 5.41 and L* are FITTED."""
import wfi6_lib as L, numpy as np, os, pickle
WL = os.path.join(os.path.dirname(L.HERE), "WFI1_what_fell_in"); import sys; sys.path.insert(0, WL)
def remap(x, sc): p, t = sc; return np.where(x < p[0], t[0] + (x - p[0]), np.where(x > p[-1], t[-1] + (x - p[-1]), np.interp(x, p, t)))
CUT = dict(near=9.5, far=10., deep=10.3)
def load(o=L.BASE):
    """one entry per sample and line of sight; masses on DESI's scale"""
    MK, sc = pickle.load(open(os.environ["WFI6_MOCK"], "rb")); P = []
    for s in o["samples"]:
        for T in MK:
            lm, lmj = remap(T["lms"], sc[s]), remap(T["lmjs"], sc[s]); I = T["I"]; near = np.zeros(len(lm), bool); near[I[lmj - lm[I] > -o["margin"]]] = True; ok = ~near & (lm >= L.CL[0]) & (lm < L.CL[-1]); k = np.flatnonzero(ok[I] & (lmj > CUT[s]) & (T["R"] > 30) & (T["R"] < 1000) & (np.abs(T["dv"]) < o["W"]))
            P.append(dict(s=s, ok=ok, lm=lm, blue=np.zeros(len(lm), bool), hw=np.ones(len(lm)), I=I[k], R=T["R"][k], dv=T["dv"][k], w=np.ones(len(k)), lmj=lmj[k], T=T, k=k, lmjall=lmj, ss=T["ss"], Mv=T["Mv"], cen=T["cen"], ra=None, de=None))
    return P
def share(SK):
    """blue share of the sky's hosts by star mass (0.1 dex), per sample"""
    out = {}
    for p in SK: b = np.clip(((p["lm"] - 10.6) / .1).astype(int), 0, 10); w = p["ok"] * p["hw"]; out[p["s"]] = np.bincount(b, w * p["blue"], 11) / np.maximum(np.bincount(b, w, 11), 1e-9)
    return out
def colours(P, sh, m, seed):
    """blue = light halo at equal star mass with strength m (m None: the simulation's own star formation; m 'random'); hosts that sit inside a larger halo keep their own colour"""
    r = np.random.default_rng(seed); out = []
    for p in P:
        n = len(p["lm"]); u = p["ok"]; x, y = p["lm"] - 11, np.log10(p["Mv"]); c = u & p["cen"]; res = y - np.polyval(np.polyfit(x[c], y[c], 2), x); res /= res[c].std(); v = p["ss"].astype(float) if m is None else r.standard_normal(n) if m == "random" else np.where(p["cen"], -m * res + np.sqrt(1 - m * m) * r.standard_normal(n), np.where(p["ss"] > -11, 9., -9.) + 1e-3 * r.standard_normal(n)); b = np.clip((x + .4) / .1, 0, 10).astype(int); B = np.zeros(n, bool)
        for i in range(11):
            k = np.flatnonzero(u & (b == i))
            if len(k): B[k[v[k] > np.quantile(v[k], 1 - sh[p["s"]][i])]] = True
        out.append(B)
    return out
def world(P, foot, N, blue=None, Nb=None, sub=None):
    """companions bound to the host's halo moved with the law instead: speed times sqrt(M_law / M_halo) at their own distance. N star masses (Nb for blue hosts) as a point"""
    import wfi1_lib as A; Q = []
    for i, p in enumerate(P):
        T, k = p["T"], p["k"]; h = T["I"][k]; r = np.maximum(T["r3"][k], 30.); ms = 10. ** p["lm"]; Mh = A.nfw(r, T["Mv"][h], T["Rv"][h], T["Vm"][h]) + ms[h]; n = np.full(len(ms), float(N)) if blue is None else np.where(blue[i], Nb, N); f = np.sqrt(L.law(n[h] * ms[h], r, foot) * r * r / L.G / Mh); dv = np.where(T["same"][k], T["dzh"][k] + T["vr"][k] * f, p["dv"]); q = dict(p); u = np.abs(dv) < 1500; [q.__setitem__(z, v[u]) for z, v in (("I", p["I"]), ("R", p["R"]), ("dv", dv), ("w", p["w"]), ("lmj", p["lmj"]))]; Q.append(q)
    return Q
def truepull(P, ed):
    """mean halo-plus-star pull on RR for every bin, hosts weighted by their pairs"""
    import wfi1_lib as A; nb = len(ed) - 1; g, w = np.zeros((nb, len(L.RR))), np.zeros(nb)
    for p in P:
        n = np.bincount(p["I"][p["R"] < 300], minlength=len(p["lm"])); u = np.flatnonzero(p["ok"] & (n > 0) & p["cen"]); T = p["T"]; b = np.searchsorted(ed, p["lm"][u], "right") - 1
        for i in range(nb):
            v = u[b == i]; v = np.random.default_rng(3).choice(v, min(len(v), 1500), False); M = A.nfw(L.RR[None], T["Mv"][v][:, None], T["Rv"][v][:, None], T["Vm"][v][:, None]) + 10. ** p["lm"][v][:, None]; g[i] += (n[v][:, None] * L.G * M / L.RR ** 2).sum(0) * n[u[b == i]].sum() / n[v].sum(); w[i] += n[u[b == i]].sum()
    return g / w[:, None]
