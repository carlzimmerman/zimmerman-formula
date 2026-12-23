#!/usr/bin/env python3
"""LDR3 fits. python3 -W ignore -B ldr3_fit.py sim <A|B|C> <noise> [area] [cut] | mock <A|B|C> <bin> <seed> | moved -> tmp/*.json. Mocks use real hosts and places with invented speeds; no mode here reads a real speed but 'moved', whose partners are 6000 km/s off. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from ldr3_core import *; from ldr3_sim import simname; from ldr1_controls import plant; import ldr1_controls
def simset(nm, *a): D = [dict(np.load(simname("D" if nm == "E" else nm, x, *a))) for x in range(3)]; off = np.cumsum([0] + [len(d["lm"]) for d in D]); S = dict(i=np.concatenate([d["i"] + o for d, o in zip(D, off)]), **{k: np.concatenate([d[k] for d in D]) for k in ("lm", "ok", "hw", "R", "dv", "dl", "mv")}); return ready(S)
def binheld(R, LH, S, use):
    """the real hosts' mean held baryons per bin, given to simulated hosts (first row only: errors of the held mass are counted once, on the real side)"""
    L = np.zeros(len(S["lm"]), np.float32)
    for b in use: L[(S["lm"] >= EB[b]) & (S["lm"] < EB[b + 1])] = LH[0][ebins(R)[b]].mean()
    return L
if __name__ == "__main__":
    a = sys.argv[1]
    if a == "sim":
        nm, no = sys.argv[2], float(sys.argv[3]); ar = sys.argv[4] if len(sys.argv) > 4 else AREA3; cut = float(sys.argv[5]) if len(sys.argv) > 5 else -11.; R = real(nm); S = simset(nm, no, ar, cut); out = {}
        for f in FT: L = binheld(R, heldln(R, f, nb=0), S, USE[nm]); q, inf = qs(S, np.repeat(L[None], 61, 0), f, USE[nm], hw=S["hw"]); out[f] = dict(q=q.tolist(), info=inf, halo=[float(np.median(S["mv"][ebins(S)[b]])) for b in USE[nm]])
        json.dump(out, open(os.path.join(T3, f"q_sim_{nm}_{no:g}_{ar}_{cut:g}.json"), "w")); print(nm, no, ar, cut, "canonical q " + " ".join(f"{np.exp(x[0]):.2f} ({x[1:].std():.2f})" for x in np.array(out["canonical"]["q"])), "pairs", [i[1] for i in out["canonical"]["info"]], "halos", np.round(out["canonical"]["halo"], 2).tolist(), flush=True)
    if a == "mock":
        nm, b, sd = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); ldr1_controls.FLOOR = np.interp(ED[:-1], [30, 100, 200, 370], [.08, .3, .55, .7]); S = real(nm); LH = heldln(S, "canonical", nb=0); LH = np.repeat(LH, 41, 0); T = dict(S, lm=S["lm"] + LH[0] / LN10); sel = ebins(S)[b]; rng = np.random.default_rng(100 * sd + b); r = []
        for m in range(14): S["dv"] = plant(T, sel, .8, rng); q, _ = q_of(S, sel, LH, "canonical", nb=40, seed=m); r.append([float(q[0] - np.log(.8)), float(q[1:].std())])
        json.dump(r, open(os.path.join(T3, f"mock_{nm}_{b}_{sd}.json"), "w"))
    if a == "moved":
        S = real("B_moved", True)
        for b in range(NE):
            k = ebins(S)[b][S["i"]] & (S["R"] < 300); i = S["i"][k]; V = Vh(S["lm"][i], "canonical"); dv = S["dv"][k]; H, pos = np.unique(i, return_inverse=True); nh = np.bincount(pos); rng = np.random.default_rng(b); M = np.array([np.ones(len(H))] + [np.bincount(rng.integers(0, len(H), len(H)), minlength=len(H)) for _ in range(200)]); w = M[:, pos] / nh[pos]; g = ratios(dv / V, V, 2000., np.array([1.]))[:, 0] - 1; e = (w @ g) / (w @ (g * g)); print(f"partners 6000 km/s off, {EB[b]:.1f}-{EB[b + 1]:.1f}: pairs {k.sum()}, share of a companion-like Gaussian {e[0]:+.3f} +- {e[1:].std():.3f}: {'PASS' if abs(e[0]) < 3 * e[1:].std() else 'FAIL'}", flush=True)
