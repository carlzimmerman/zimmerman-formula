"""WBM26: do the stars' colours see the hidden stars that the speeds ask for (WBM21 A1)? See FROZEN_CRITERIA.md. No real speed is loaded.
argv: weights LIST TIGHT MODEL    f of every candidate class -> _external_data/wbm26/w_*.npz
      made                        made-up colours with known answers | read
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; from pathlib import Path; ARG = sys.argv[1:]; H26 = Path(__file__).resolve().parent; sys.path.insert(0, str(H26.parent / "WBM25_do_the_two_readings_agree"))
from wbm25_world import *
O26 = R_ / "_external_data" / "wbm26"; sys.path.insert(0, str(H26.parent / "WBM27_heavy_or_light_seen_apart")); LAWS = ("old", "zones", "heavy")


def zones():
    """WBM27's three zones as a variant of the population"""
    A = sys.argv; sys.argv = ["x", "none"]; import wbm27_sky as K27; sys.argv = A; K27.PP.O20 = O25; return K27


def model(name):
    sys.path.insert(0, str(R_ / "closure_2026_12_24" / "WBM13_without_the_double_looking_stars")); cwd = os.getcwd(); import wbm13_model as CM; os.chdir(cwd); return CM, CM.Model(os.path.join(CM.HERE, "wbm13_model_%s.npz" % name))


def densities(CM, q, x, M, BP, tight):
    """per star: density of its colour excess on the grid of the pair's shared excess, nothing hidden (tight ones mixed in) and for each class of mass ratio"""
    pk = np.diff(CM.QE) / .9; pk = np.where(CM.QC > .9, pk * 1.5, pk); pk /= pk.sum(); H = CM.hat(M); s = q.sig(H, BP)[:, None]; u = (x - H @ q.m)[:, None] - (H @ q.g)[:, None] * CM.TG; r = q.red(H)[:, 1:]; e = (H @ q.eps)[:, None]; g = lambda v: (1 - e) * .39894 / s * np.exp(-.5 * np.minimum((v / s) ** 2, 60)) + e * CM.ODD; dk = np.stack([g(u - r[:, i:i + 1]) for i in range(len(CM.QC))], 1); return (1 - tight) * g(u) + tight * np.einsum("i,nit->nt", pk, dk), dk


def weights(z, D, ok, tight, name, made=None):
    CM, q = model(name); tr = CM.track(); S = np.load(os.path.join(CM.EXT, "wbm11/stars.npz")); o = CM.stars(z, S, tr); x, M, BP = (o[a][ok].copy() for a in ("x", "M", "BP")); n = len(x); out = np.ones((n, 2, len(CM.QC)), np.float32)
    if made is not None: x = made(CM, q, x, M, BP)
    good = np.isfinite(x).all(1)
    for c in range(0, n, 2000):
        k = np.arange(c, min(c + 2000, n)); k = k[good[k]]; (a0, ak), (b0, bk) = (densities(CM, q, x[k, j], M[k, j], BP[k, j], tight) for j in (0, 1)); L0 = (a0 * b0 * q.pt).sum(1); out[k, 0] = np.einsum("nit,nt,t->ni", ak, b0, q.pt) / L0[:, None]; out[k, 1] = np.einsum("nit,nt,t->ni", bk, a0, q.pt) / L0[:, None]
    return (out[:, ::-1] if False else np.where(D["swap"][:, None, None], out[:, ::-1], out)), CM.QE


def chances(z, D, foot, law):
    """A1's chance S of each pair, and the candidates' weights by star and class of mass ratio"""
    row = "hidden stars heavy" if law == "heavy" else "main"
    if law == "zones": zones()
    lo, A, m, c = odds(z, D, foot, row); pop = Pop(D, z, {"old": "main", "zones": "zone", "heavy": "heavy"}[law]); F = np.clip(pop.F * np.exp(c * np.log(D["s"] / 2)), 0, .95); S = share(np.exp(np.clip(lo, -4, 4)), F); L = np.load(O25 / ("lib_%s_1.npz" % z)); CM, _ = model("1"); nq = len(CM.QC); R = L["q"].shape[1] // 2; cl = np.clip(np.digitize(L["q"], CM.QE) - 1, 0, nq - 1); n = len(S); P_ = np.zeros((n, 2, nq)); i = np.repeat(np.arange(n), R)
    for j in (0, 1): P_[:, j] = np.bincount(i * nq + cl[:, j * R:(j + 1) * R].ravel(), pop.h[:, j * R:(j + 1) * R].ravel(), n * nq).reshape(n, nq)
    return S, P_ / np.maximum(P_.sum((1, 2)), 1e-12)[:, None, None], ruwe(z, D)


GRID = np.exp(np.linspace(np.log(.02), np.log(8), 241))


def curve(S, f): return np.array([np.log1p(share(p, S) * (f - 1)).sum() for p in GRID])


def best(L):
    """best phi and its error (half the width where ln L has fallen by 1/2), from the curve"""
    i = L.argmax(); a = GRID[L > L[i] - .5]; return float(GRID[i]), float((a[-1] - a[0]) / 2)


if __name__ == "__main__":
    t0 = time.time()
    if ARG[0] == "weights": z, t, nm = ARG[1], float(ARG[2]), ARG[3]; D, ok = lists(z); w, _ = weights(z, D, ok, t, nm); np.savez(O26 / ("w_%s_%s_%s.npz" % (z, ARG[2], nm)), w=w); print("weights", *ARG[1:], "%.0f s" % (time.time() - t0), flush=True)
    if ARG[0] == "chances":
        z = ARG[1]; D, ok = lists(z)
        for law in LAWS:
            for foot in ("can", "alt"): S, P_, r = chances(z, D, foot, law); np.savez(O26 / ("s_%s_%s_%s.npz" % (z, law, foot)), S=S, P=P_.astype(np.float32), r=r, MG=bright(D)); print("chances", z, law, foot, "mean S %.3f" % S[r < 1.1].mean(), "share of them over half the star's mass %.2f" % P_[r < 1.1][:, :, 8:].sum((1, 2)).mean(), flush=True)
    if ARG[0] == "made":
        z = ARG[1]; D, ok = lists(z); c = np.load(O26 / ("s_%s_old_can.npz" % z)); S, P_, k = c["S"], c["P"], c["r"] < 1.1; R = {}
        for truth in (.5, 1., 2.):
            B_ = []
            for sd in range(3):
                def paint(CM, q, x, M, BP):
                    g = np.random.default_rng([26, sd, int(truth * 10)]); n = len(x); cum = np.cumsum(q.pt); t = CM.TG[np.searchsorted(cum, g.random(n) * cum[-1]).clip(0, len(CM.TG) - 1)]; P1 = np.where(D["swap"][:, None, None], P_[:, ::-1], P_).reshape(n, -1); C = np.cumsum(P1, 1); pick = (C < (g.random(n) * C[:, -1])[:, None]).sum(1).clip(0, C.shape[1] - 1); has = g.random(n) < share(truth, S); nq = P_.shape[2]; new = np.full(x.shape, np.nan); pk = np.diff(CM.QE) / .9; pk = np.where(CM.QC > .9, pk * 1.5, pk); pk /= pk.sum()
                    for j in (0, 1): H = CM.hat(M[:, j]); r = q.red(H)[:, 1:]; e = H @ q.eps; kl = pick % nq; hid = has & (pick // nq == j); ti = ~hid & (g.random(n) < .04); kt = g.choice(nq, n, p=pk); v = H @ q.m + (H @ q.g) * t + g.normal(size=n) * q.sig(H, BP[:, j]) + np.where(hid, r[np.arange(n), kl], 0) + np.where(ti, r[np.arange(n), kt], 0); new[:, j] = np.where(g.random(n) < e, g.uniform(-.5, 1.17, n), v)
                    return np.where(np.isfinite(x), new, np.nan)
                w, _ = weights(z, D, ok, .04, "1", paint); B_.append(best(curve(S[k], (w * P_).sum((1, 2))[k])))
            print("C1 list %s planted phi %.1f: comes back" % (z, truth), "  ".join("%.2f +- %.2f" % b for b in B_), "| %.0f s" % (time.time() - t0), flush=True)
    if ARG[0] == "read":
        W_ = lambda z, t="0.04", nm="1": np.load(O26 / ("w_%s_%s_%s.npz" % (z, t, nm)))["w"]; C_ = {(z, l, f): np.load(O26 / ("s_%s_%s_%s.npz" % (z, l, f))) for z in LISTS for l in LAWS for f in ("can", "alt")}; C_ = {k: {a: v[a] for a in v.files} for k, v in C_.items()}; main_w = {z: W_(z) for z in LISTS}; out = {}

        def L(law, foot, zs=LISTS, w=main_w, lo=0, hi=1.1):
            t = 0
            for z in zs: c = C_[z, law, foot]; k = (c["r"] >= lo) & (c["r"] < hi); t = t + curve(c["S"][k], (w[z] * c["P"]).sum((1, 2))[k])
            return t
        ALT = {"no companions too close to disturb": {z: W_(z, "0", "1") for z in LISTS}, "twice as many of them": {z: W_(z, "0.08", "1") for z in LISTS}, "colour model, other seed": {z: W_(z, "0.04", "2") for z in LISTS}, "colour model, more that do not show": {z: W_(z, "0.04", "HI1") for z in LISTS}, "colour model, fewer": {z: W_(z, "0.04", "LO1") for z in LISTS}}
        word = lambda p, e: "THE COLOURS SEE THEM" if abs(p - 1) < 2 * e and p >= 3 * e else ("THEY SEE FEWER" if p < 1 else "THEY SEE MORE") if abs(p - 1) >= 3 * e else "CANNOT TELL"
        for law in LAWS:
            for foot in ("can", "alt"):
                p, e = best(L(law, foot)); R = {n: best(L(law, foot, w=w)) for n, w in ALT.items()}; sy = (max([p] + [v[0] for v in R.values()]) - min([p] + [v[0] for v in R.values()])) / 2; E = float(np.hypot(e, sy)); more = {"RUWE under 1.02": best(L(law, foot, hi=1.02)), "RUWE 1.02 to 1.05": best(L(law, foot, lo=1.02, hi=1.05)), "RUWE 1.05 to 1.10": best(L(law, foot, lo=1.05)), **{"list %s alone" % z: best(L(law, foot, (z,))) for z in LISTS}}; q = [more["list %s alone" % z] for z in LISTS]; wt = np.array([1 / b ** 2 for a, b in q]); m = sum(w * a for w, (a, b) in zip(wt, q)) / wt.sum(); c3 = max(abs(a - b) / np.hypot(x, y) for i, (a, x) in enumerate(q) for b, y in q[i + 1:]); gain = L(law, foot).max()
                g = np.random.default_rng(7); sh = []
                for _ in range(20):
                    t = 0
                    for z in LISTS: c = C_[z, law, foot]; k = np.flatnonzero(c["r"] < 1.1); o = k[np.lexsort((g.random(len(k)), np.digitize(c["MG"][k], np.quantile(c["MG"][k], np.arange(.05, 1, .05)))))]; b = o.copy(); [g.shuffle(b[i:i + len(o) // 20 + 1]) for i in range(0, len(o), len(o) // 20 + 1)]; t = t + curve(c["S"][b], (main_w[z] * c["P"]).sum((1, 2))[o])
                    sh.append(t.max())
                w0 = word(p, E); rows = {n: (*v, word(v[0], np.hypot(v[1], sy))) for n, v in {**R, **more}.items()}; out["%s %s" % (law, foot)] = dict(phi=p, stat=e, err=E, rows=rows, c2=[float(gain - np.mean(sh)), float(np.std(sh))])
                print("%-5s %-3s phi %.2f +- %.2f (likelihood %.2f, rows %.2f) | none at all: ln L lower by %.0f | C2 true chances beat shuffled ones by ln L %.1f +- %.1f | C3 lists differ by %.1f errors at most | %s" % (law, foot, p, E, e, sy, gain, gain - np.mean(sh), np.std(sh), c3, w0 + (", FRAGILE" if any(v[2] != w0 for v in rows.values()) else "") if law == "old" else "no word"), flush=True)
                if foot == "can": [print("      %-40s %.2f +- %.2f  %s" % (n, *v)) for n, v in rows.items()]
        (H26 / "wbm26.json").write_text(json.dumps(out, indent=1))
