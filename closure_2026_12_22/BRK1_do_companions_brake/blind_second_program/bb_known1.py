"""BRK1 blind, known answer 1: my falling-in companions at ordinary braking against UniverseMachine's own satellites. Sets the strength of tides and my constant A. No sky here.
First version (all mass ratios and masses down to 1e9): failed, because the public catalogue is empty below about 1e10.5 and because equal-mass mergers do not follow mean growth. Now: companions' peak halo above 1e11, mass ratio below 0.5."""
from bb_model import *
from multiprocessing import get_context
OUT = []; KC = np.array([0, .15, .25, .35, .5, .7, 1.0, 1.4, 2.0]); IK = 4
def say(s): print(s, flush=True); OUT.append(s)


def umsat():
    """UniverseMachine's own satellites per central, by host mass, mass ratio and true distance: [host mass, (tracked, orphans), mass ratio, distance], number of hosts, median mass left, star masses"""
    d = np.memmap(os.path.join(L.EXT, "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), L.DT, "r"); C, S = [], []
    for i in range(0, len(d), 2000000):
        x = d[i:i + 2000000]; x = x[(x["flags"] & 16) == 0]; c = x[(x["upid"] == -1) & (x["m"] > 10 ** 11.4 * .678)]; C.append(np.array(c)); S.append(np.array(x[(x["upid"] != -1) & (x["mp"] > 1e9)]))
    C, S = np.concatenate(C), np.concatenate(S); o = np.argsort(C["id"]); C = C[o]; j = np.searchsorted(C["id"], S["upid"]); j = np.minimum(j, len(C) - 1); k = C["id"][j] == S["upid"]; S, j = S[k], j[k]; box = 250.
    dd = S["pos"][:, :3] - C["pos"][j, :3]; dd -= box * np.round(dd / box); x = np.sqrt((dd ** 2).sum(1)) * 1e3 / C["r"][j]; lM = np.log10(C["m"] / .678); q = np.log10(S["mp"] / C["m"][j]); orp = (S["flags"] & 8) > 0; left = np.log10(np.maximum(S["m"], 1) / S["mp"])
    H, n, ml, ms = [], [], [], []
    for g in GRID_M:
        h = np.abs(lM - g) < .1; n.append(h.sum()); k = h[j]; H.append([np.histogram2d(q[k & (orp == b)], x[k & (orp == b)], [MUE, XE])[0] / h.sum() for b in (False, True)])
        ml.append([[np.median(left[k & ~orp & (q > a) & (q < b) & (x > .2)]) for a, b in ((-2, -1.5), (-1.5, -1), (-1, -.5))], [np.quantile(left[k & ~orp & (q > a) & (q < b) & (x > .2)], .1) for a, b in ((-2, -1.5), (-1.5, -1), (-1, -.5))]]); ms.append(np.log10(np.mean(C["sm"][h])))
    return np.array(H), np.array(n), np.array(ml), np.array(ms), float((x > 1).mean())


def one(g, N, al):
    A = arrive(g, 10 ** g, N); r = [run(A, 10 ** g, K, .65, alpha=al) for K in KC]; h = [hist(A, x[0], 10 ** g) for x in r]; rf, mf = r[IK][0], r[IK][1]; x = rf / rvir(10 ** g, ZE)
    lf = [[float(np.interp(p, np.cumsum(A["w"][k][np.argsort(mf[k])]) / A["w"][k].sum(), np.log10(np.sort(mf[k])))) for a, b in ((-2, -1.5), (-1.5, -1), (-1, -.5)) for k in [(x > .2) & (x < 1) & (A["lmu"] > a) & (A["lmu"] < b)]] for p in (.5, .1)]
    return [y[0] for y in h], [y[1] for y in h], lf


def make(al, N):
    lib()
    with get_context("fork").Pool(3) as p: r = p.starmap(one, [(g, N, al) for g in GRID_M], chunksize=1)
    return [np.array(x) for x in zip(*r)]


if __name__ == "__main__":
    H, n, ml, ms, out = L.cached("umsat", umsat); mc, xc = (MUE[1:] + MUE[:-1]) / 2, (XE[1:] + XE[:-1]) / 2; f2 = lambda v: " ".join(f"{x:+.2f}" for x in v)
    say(f"UniverseMachine: hosts per mass {n.tolist()}; mean log star mass {f2(ms)}, mine {f2(np.log10(mstar(10 ** GRID_M)))}")
    for al in [float(x) for x in sys.argv[1:]] or (.6, .9, 1.3):
        T, EM, lf = L.cached(f"known1_{al}", lambda: make(al, 16000)); lp = GRID_M[:, None] + mc[None]; ok = (lp > 11.0) & (mc[None] < -.3)
        k3 = GRID_M[:, None] + np.array([-1.75, -1.25, -.75]) > 11.0
        say(f"== tides {al}: log mass left, mine less UniverseMachine's, median {np.mean((lf[:, 0] - ml[:, 0])[k3]):+.3f}, lowest tenth {np.mean((lf[:, 1] - ml[:, 1])[k3]):+.3f} (mean over {k3.sum()} cells)")
        for orph, nm in ((0, "tracked only"), (1, "with all orphans")):
            U = H[:, 0] + orph * H[:, 1]; cnt = U * n[:, None, None]; sel = ok[:, :, None] & (cnt > 16) & (xc[None, None, :] > .12)
            for free in (0, 1):
                res = []
                for ik, K in enumerate(KC):
                    M = np.maximum(T[:, ik], 1e-7); d = np.log(np.maximum(U, 1e-9) / M); w = 1 / (1 / np.maximum(cnt, 1) + (EM[:, ik] / M) ** 2 + .15 ** 2); a = (w * d)[sel].sum() / w[sel].sum() if free else 0.; c = (w * (d - a) ** 2)[sel].sum(); res.append([c, a, np.sqrt(c / w[sel].sum())])
                res = np.array(res); kk = np.linspace(np.log(KC[1]), np.log(KC[-1]), 2000); b = kk[np.argmin(interp1d(np.log(KC[1:]), res[1:, 0], "cubic")(kk))]; sp, lv = [np.interp(b, np.log(KC[1:]), res[1:, i]) for i in (2, 1)]
                say(f" {nm:16s}, arrivals {'free        ' if free else 'as published'}: best K = {np.exp(b):.2f}, spread {sp:.2f} in ln, level {lv:+.2f}, {sel.sum()} cells; chi-square " + " ".join(f"{k:g}:{x:.0f}" for k, x in zip(KC, res[:, 0])))
        U = H[:, 0]; cnt = U * n[:, None, None]; sel = ok[:, :, None] & (cnt > 16); d = np.where(sel, np.log(np.maximum(U, 1e-9) / np.maximum(T[:, IK], 1e-7)), np.nan)
        say(f" ln UniverseMachine (tracked) / mine at K = {KC[IK]}: by distance {f2(np.nanmean(d, (0, 1)))}; by mass ratio {f2(np.nanmean(d[:, 2:-1, 1:], (0, 2)))} from {mc[2]:.2f}; by host {f2(np.nanmean(d[:, :, 1:], (1, 2)))}")
    open(os.path.join(HERE, "bb_known1.out"), "w").write("\n".join(OUT) + "\n")
