"""BRK1 blind, extra row, not in the criteria. Known answer 2b (run before the sky was read) showed that reweighting hosts inside one star mass makes companions fall about twice as fast with halo mass as
giving the same galaxies lighter halos does. This program was written after the first sky fit. Lighter halos are made here by FINDING THE LONE HOSTS AGAIN after every host's star mass is raised or lowered,
in place of reweighting the hosts inside one star mass. Same galaxy, lighter halo: companions then fall as halo mass to the power 0.8, not 1.7. Usage: bb_again.py [name of a row in bb_main.ROWS ...]"""
import json, time
from bb_main import *
UPS = (-.10, 0., .10, .20, .30, .42, .55)


def collect_up(S, up, area=2720., nd=2):
    """as bb_counts.collect with every host's star mass raised by up (companions unchanged)"""
    R = {}; W = world(); host = S["host"]; cen = S["cen"]; cat = np.concatenate
    for s in SM:
        ho, pa = [], []; n0 = 0
        for n in range(nd):
            lm, low = L.remap(S["lm"], S["V"], L.number(W, s, area)); ms = np.random.default_rng([5, n]).random(len(lm)) < L.MEAS; lh = lm[host] + up; use = (lh >= 10.6) & (lh < 11.7)
            for P in S["P"]:
                k = np.flatnonzero(use[P["I"]] & (np.abs(P["dv"]) < 1500)); I, J, R_ = P["I"][k], P["J"][k], P["R"][k]; dm = lm[J] - lh[I]; near = np.zeros(len(host), bool); near[I[(dm > -.15) & ms[J]]] = True; near[I[(dm > 0) & ~ms[J] & (R_ < 300)]] = True
                u = np.flatnonzero(use & ~near); g = host[u]; idx = np.full(len(host), -1); idx[u] = np.arange(len(u)) + n0; n0 += len(u); ho.append((lh[u], np.log10(S["Mv"][g]), cen[g], S["cell"][g]))
                q = (idx[I] >= 0) & ms[J] & (lm[J] >= max(L.LC[s], CB[0])) & (lm[J] < CB[-1]); q &= L.ringof(R_) >= 0; I, J, k = I[q], J[q], k[q]; hg = host[I]
                pa.append((idx[I], (np.digitize(lm[J], CB) - 1) * 6 + L.ringof(P["R"][k]), S["orph"][J], cen[hg] & (S["up"][J] == S["id"][hg]), np.log10(S["Mv"][J] / S["Mv"][hg]), P["r3"][k] / S["Rv"][hg]))
        R[s] = dict(zip(("lm", "M", "cen", "cell"), map(cat, zip(*ho)))); R[s].update(dict(zip(("i", "bin", "orph", "own", "lmu", "x"), map(cat, zip(*pa)))))
    return R


def table_again(A=A0, var="main"):
    """tables on the grid of halo factors HG, from the hosts found again; box parts kept only for f = 1, h = 0"""
    S = L.cached("um_all", lambda: L.um()); LW = lnw(var, A); f = RegularGridInterpolator((GRID_M, mc, xc), np.moveaxis(LW, 0, -1), bounds_error=False, fill_value=None); nW = len(LW); Yu, Mu = [], []
    for up in UPS:
        R = collect_up(S, up); T = np.zeros((nW, 2, 3, 3, 5, 6)); Dn = np.zeros((3, 3)); M = np.zeros((3, 3))
        for si, s in enumerate(SM):
            H = R[s]; mix = skymix(s); b = np.clip(np.digitize(H["lm"], SB) - 1, 0, len(SB) - 2); c = np.digitize(H["lm"], L.MB) - 1; w = mix[b] / np.maximum(np.bincount(b, minlength=len(mix)), 1)[b]; Dn[si] = np.bincount(c, w, 3); M[si] = np.bincount(c, w * H["M"], 3) / Dn[si]
            i = H["i"]; k = np.flatnonzero(H["own"]); p = np.c_[np.clip(H["M"][i[k]], GRID_M[0], GRID_M[-1]), np.clip(H["lmu"][k], mc[0], mc[-1]), np.clip(H["x"][k], xc[0], xc[-1])].astype(float); W = np.ones((nW, len(i))); W[:, k] = np.exp(f(p)).T; ix = np.ravel_multi_index((H["orph"].astype(int), c[i], H["bin"]), (2, 3, 30))
            for a in range(nW): T[a, :, si] = np.bincount(ix, w[i] * W[a], 180).reshape(2, 3, 5, 6) / L.MEAS
        N = T[..., :5] - T[..., 5:] * FAC; Yu.append(N / Dn[None, None, :, :, None, None]); Mu.append(M); print(f"  raised by {up}: halo mass moved by class " + " ".join(f"{x:+.2f}" for x in (M - (Mu[1] if len(Mu) > 1 else M)).mean(0)), flush=True)
    Yu, Mu = np.array(Yu), np.array(Mu); h = Mu - Mu[1]; Y = np.zeros((nW, len(HG)) + Yu.shape[2:])
    for si in range(3):
        for c in range(3): o = np.argsort(h[:, si, c]); Y[:, :, :, si, c] = np.moveaxis(PchipInterpolator(h[o, si, c], Yu[o][:, :, :, si, c], axis=0)(np.clip(HG, h[:, si, c].min(), h[:, si, c].max())), 0, 1)
    return Y, h


if __name__ == "__main__":
    JA = os.path.join(HERE, "bb_again.json"); R = json.load(open(JA)) if os.path.exists(JA) else {}; out = []
    for k in sys.argv[1:] or ["main"]:
        o = {**ROWS, **FREE}[k]; t = time.time(); Y, h = L.cached(f"again_{o.get('var', 'main')}_{o.get('A', A0):.3f}", lambda: table_again(o.get("A", A0), o.get("var", "main"))); d, C, X = skydata(); T, D = model({}); _, B = finish(T, D)
        F = Fit(d, C, Y, B, o.get("cut", lambda s, c, b, r: np.ones(len(s), bool)), o.get("common", .07)); R[k] = F.run(); json.dump(R, open(JA, "w"), indent=0); print(f"found again, {k}: {text(R[k])} [{time.time() - t:.0f} s]", flush=True)
    for v in R.values(): v["f"] = refine(v)
    out = [f"halo factors reached at each raise {UPS}: " + "; ".join(" ".join(f"{x:+.2f}" for x in v) for v in h.mean(1))] + [f"found again, {k}: {text(v)}" for k, v in R.items()]; open(os.path.join(HERE, "bb_again.out"), "w").write("\n".join(out) + "\n")
