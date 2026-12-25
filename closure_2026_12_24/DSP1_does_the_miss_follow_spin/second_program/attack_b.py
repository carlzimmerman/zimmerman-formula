"""DSP1, second program: attacks on its own answer, made AFTER the one reading. No vote.
python3 -W ignore -B attack_b.py PART      PART = subsets, blur, robust, noise, pull, skysplit, reach, skyreach
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, dsp1b as B
B.sealed(); D = B.store(True); L10 = np.log10; ok = B.good(D); n = len(ok); e = D["lastring"]; mb = D["mb"]; q, fb = D["q"], D["fb"]; src = D["src"]; NB = 200
im = np.isfinite(D["Rdi"]) & np.array([np.isfinite(D["sti"][D["id"] == j]).all() for j in range(n)]); Ri = np.where(im, D["Rdi"], D["Rd"]); sti = np.where(np.isfinite(D["sti"]), D["sti"], D["st"]); bl = np.minimum(D["beam"] / D["last"], 1.5); same = im & (np.abs(L10(Ri / D["Rd"])) < 1e-6)
def var(f): ef = np.clip(D["eV"][e] / np.sqrt(B.law(np.maximum(D["st"][e] + D["gs"][e], 1), D["r"][e], B.A0[f])), .01, .3); return .06 ** 2 + .1886 * (ef ** 2 + (np.radians(D["ei"]) / np.tan(np.radians(np.clip(D["inc"], 5, 88)))) ** 2 + .25 * D["eD"] ** 2)
def run(tag, f, keep=None, R=None, st=None, blur=0., extra=(), h=None, how="biweight", s=None, show=True):
    k = ok if keep is None else ok & keep; R = D["Rd"] if R is None else R; h = D["h"] if h is None else h; st = D["st"] if st is None else st; y = L10(D["V"][e]) - L10(1 - blur * bl) - .5 * L10(B.law(np.maximum(st + D["gs"], 1)[e], D["r"][e], B.A0[f]))
    s = B.spin(D["ms"], D["mg"], R, h, q, fb, B.A0[f]) if s is None else s; rng = np.random.default_rng(8); m = int(k.sum()); w = np.zeros((NB + 1, n)); w[0, k] = 1; w[1:, k] = rng.multinomial(m, np.ones(m) / m, NB); u = np.maximum(w, 1e-9); T = lambda a: np.broadcast_to(a, w.shape)
    z, x = B.usual(T(s), T(mb), u), B.usual(T(D["mg"] - D["ms"]), T(mb), u); lev = [T((src == j).astype(float)) for j in range(3) if (k & (src == j)).sum() > 3]; X = np.stack(lev + [T(mb - 10), T((mb - 10) ** 2)] + [T(a) for a in extra] + [x, z], -1); g = (lambda X, y, v, w: B.solve(np.where(w[..., None] > 0, X, 0), np.where(w > 0, y, 0), w / v)) if how == "plain" else B.fit
    b = g(X, T(y), T(var(f)), w); a = np.concatenate([b[:1, -2:], b[1:, -2:].std(0)[None]]); ex = "".join(f"; {b[0, -3 - i]:+.3f} +- {b[1:, -3 - i].std():.3f}" for i in range(len(extra)))
    if show: print(f"{f[:5]:5s} {tag:58s} n {m:3d} | cj {a[0, 1]:+.3f} +- {a[1, 1]:.3f} | gas share beside {a[0, 0]:+.3f} +- {a[1, 0]:.3f}{ex}", flush=True)
    return b, (y, s, z[0], x[0], k)
def subsets(f):
    run("all, listed star sizes", f); run("no star disc from an image", f, ~im); run("with an image, LISTED star sizes", f, im); run("with an image, IMAGE sizes in the spin only", f, im, R=Ri); run("with an image, image sizes and pull", f, im, R=Ri, st=sti)
    for j, w in enumerate(("SPARC", "Apertif", "WALLABY")): run(w + ", all", f, src == j); run(w + ", with an image, listed sizes", f, (src == j) & im); run(w + ", with an image, image sizes", f, (src == j) & im, R=Ri, st=sti)
def blur(f):
    for k in (0, .1, .2, .3, .5): run(f"speeds put back for blur of {k:.1f} x beam / last radius", f, blur=k)
    fr = src > 0; run("fresh, beam under half the last radius", f, fr & (bl < .5)); run("fresh, beam over half the last radius", f, fr & (bl >= .5)); run("fresh, beam / last radius beside it (its slope last)", f, fr, extra=(bl,)); run("all, log last radius beside it (its slope last)", f, extra=(L10(D["last"]),))
def robust(f):
    run("plain least squares", f, how="plain"); b, (y, s, z, x, k) = run("biweight", f); P = np.stack([(src == j) * 1. for j in range(3)] + [mb - 10, (mb - 10) ** 2, x, z], -1); res = y - P @ b[0]; cut = k & (np.abs(res) < .15); run("only discs within 0.15 dex of the fit", f, cut); print("      discs further than 0.15 dex from the fit:", int((k & ~cut).sum()), "of", int(k.sum()))
    run("below 10^10 suns", f, mb < 10); run("above 10^10 suns", f, mb >= 10); run("tilt 30 to 45", f, D["inc"] < 45); run("tilt from 45", f, D["inc"] >= 45); run("spin with one flat speed for each disc", f, s=L10((10 ** D["ms"] * (1 - fb) * 2 * D["Rd"] + 10 ** D["mg"] * 2 * D["h"] * (1 - q * B.U ** 3) / (1 - q * B.U ** 2)) / 10 ** mb)); run("the lane's own gas rings", f, h=D["amean"] * D["last"] / 2 * (1 - q * B.U ** 2) / (1 - q * B.U ** 3))
def noise(f):
    a0 = B.A0[f]; mode = lambda v, k: v[k] - np.polyval(np.polyfit(mb[k], v[k], 2), mb[k])
    for j, w in ((1, "Apertif"), (2, "WALLABY")):
        k = ok & im & (src == j) & ~same; d = L10(D["Rd"] / Ri)[k]; a, b_ = mode(L10(D["Rd"]), k), mode(L10(Ri), k); s1, s2 = (mode(B.spin(D["ms"], D["mg"], R, D["h"], q, fb, a0), k) for R in (D["Rd"], Ri)); print(f"{f[:5]} {w}: {int(k.sum())} discs with two lengths; listed over image {np.median(d):+.3f} dex, spread {d.std():.3f} (middle two thirds {np.subtract(*np.percentile(d, (84, 16))) / 2:.3f}); size at one mass: spread {a.std():.3f}, shared {np.mean(a * b_) / a.var():.2f}; spin at one mass: spread {s1.std():.3f}, shared {np.mean(s1 * s2) / s1.var():.2f}")
    print("SPARC with an image: same length in both columns for", int((ok & (src == 0) & same).sum()), "of", int((ok & (src == 0) & im).sum()))
    for eh in (0, .1, .15, .2):
        o = []
        for r in range(12 if eh else 1): rng = np.random.default_rng(r); o.append(run("", f, h=D["h"] * 10 ** (eh * rng.normal(size=n)), show=False)[0][0, -2:])
        print(f"{f[:5]} gas extent made wrong by a further {eh:.2f} dex: cj {np.mean(o, 0)[1]:+.3f}, gas share {np.mean(o, 0)[0]:+.3f}", flush=True)
def pull(f):
    """which discs carry the slope: each disc left out in turn (one fit, fixed weights), then the far ends of spin cut off, then old and new, with and without an image"""
    b, (y, s, z, x, k) = run("all", f); P = np.stack([(src == j) * 1. for j in range(3)] + [mb - 10, (mb - 10) ** 2, x, z], -1); v = var(f); r = (y - P @ b[0]) / np.sqrt(v); sc = 1.4826 * np.median(np.abs(r[k])); w = np.where(k, np.clip(1 - (r / sc / 4.685) ** 2, 0, None) ** 2 / v, 0)
    C = np.linalg.inv(P.T @ (P * w[:, None])); d = (C @ (P * (w * (y - P @ b[0]))[:, None]).T)[-1] / (1 - w * np.einsum("ij,jk,ik->i", P, C, P)); o = np.argsort(-np.abs(d))[:12]          # d = share of cj that this disc adds
    print("discs that add most to cj: survey, image, new, log mass, gas share and spin at that mass, miss, last / disc length, tilt, adds")
    for j in o: print("  ", str(D["name"][j]), src[j], int(im[j]), int(D["new"][j]), f"{mb[j]:.2f} {x[j]:+.2f} {z[j]:+.2f} {y[j]:+.3f} {D['last'][j] / D['Rd'][j]:.1f} {D['inc'][j]:.0f} {d[j]:+.4f}")
    top = np.zeros(n, bool); top[o[:6]] = 1; run("without the six discs that add most", f, ~top); run("spin within 0.40 dex of usual", f, np.abs(z) < .4); run("spin within 0.25 dex of usual", f, np.abs(z) < .25); new = D["new"] == 1
    run("old with an image", f, ~new & im); run("old without an image", f, ~new & ~im); run("new", f, new); A = run("with", f, im, show=False)[0][:, -1]; Bb = run("without", f, ~im, show=False)[0][:, -1]; se = np.hypot(A[1:].std(), Bb[1:].std()); print(f"with less without an image: cj {A[0] - Bb[0]:+.3f} +- {se:.3f}")
    for w, t in (("with an image", im), ("without", ~im)): t = t & k; print(f"   {w}: n {t.sum()}, log mass {np.median(mb[t]):.2f}, log gas share {np.median((D['mg'] - D['ms'])[t]):+.2f}, tilt {np.median(D['inc'][t]):.0f}, last over disc length {np.median((D['last'] / D['Rd'])[t]):.1f}, beam over last {np.median(bl[t]):.2f}, spread of spin at one mass {z[t].std():.3f}, of gas share {x[t].std():.3f}, of the miss {1.4826 * np.median(np.abs((y - P @ b[0])[t])):.3f}")
def reach(f):
    """a listed star disc that is too long makes spin too high and the law's pull too low: leave out discs whose last ring lies within a few listed disc lengths"""
    u = D["last"] / D["Rd"]; print("discs by last ring in listed disc lengths: under 1.5, 2, 3, 4:", [int((ok & (u < c)).sum()) for c in (1.5, 2, 3, 4)], "; of those without an image:", [int((ok & ~im & (u < c)).sum()) for c in (1.5, 2, 3, 4)])
    for c in (1.5, 2, 3, 4): run(f"last ring from {c} disc lengths", f, u >= c)
    g = u >= 3; run("from 3, with an image", f, g & im); run("from 3, without an image", f, g & ~im); run("from 3, new", f, g & (D["new"] == 1)); run("from 3, fresh", f, g & (src > 0)); run("from 3, SPARC", f, g & (src == 0)); lk = L10(np.maximum(D["st"] + D["gs"], 1)[e] / D["r"][e]); run("from 3, beside ordinary pull", f, g, extra=(lk,))
    # usual star size in place of the listed one, for every disc: then spin differs only by gas
    p = np.polyfit(mb[ok], L10(D["Rd"])[ok], 2); run("usual star size at that mass in the spin, all discs", f, R=10 ** np.polyval(p, mb))
def skyreach(f):
    """the same cut in made-up skies"""
    A0 = B.A0[f]; D2 = B.store(); K = B.strengths()[f]; g = ok & (D["last"] / D["Rd"] >= 3)
    for c in ("law", "kinkA", "gas", "turn2", "turn2_weak"):
        o = B.sky(D2, f, c, np.random.default_rng(999), 60, K.get(c.split("_")[0], 0.) * (.75 if "weak" in c else 1)); h = B.reading(D2, *o, f, rows=["all"], keep=g)["all"]; print(f"{f[:5]} {c:10s} last ring from 3 disc lengths: cj {h[:, 0].mean():+.3f} +- {h[:, 0].std():.3f}, 95 per cent {np.percentile(h[:, 0], 2.5):+.3f} to {np.percentile(h[:, 0], 97.5):+.3f}; gas share alone {h[:, 2].mean():+.3f}", flush=True)
def skysplit(f):
    """the same split in made-up skies: how often does a sky without spin, or with a turning charge, show slopes as far apart, or cj as high, as the real discs?"""
    A0 = B.A0[f]; D2 = B.store(); K = B.strengths()[f]
    for c in ("law", "gas", "turn2"):
        S = 60; o = B.sky(D2, f, c, np.random.default_rng(4242), S, K.get(c, 0.)); g = [B.reading(D2, *o, f, rows=["all"], keep=ok & t)["all"][:, 0] for t in (im, ~im)]; h = B.reading(D2, *o, f, rows=["all"], keep=ok)["all"][:, 0]; d = g[0] - g[1]
        print(f"{f[:5]} {c:6s} with an image {g[0].mean():+.3f} +- {g[0].std():.3f}, without {g[1].mean():+.3f} +- {g[1].std():.3f}, difference {d.mean():+.3f} +- {d.std():.3f}, skies with difference at or below -0.156: {np.mean(d <= -.156):.2f}; all discs, skies with cj at or above +0.074: {np.mean(h >= .074):.2f}; with an image, skies at or below -0.055: {np.mean(g[0] <= -.055):.2f}, at or above: {np.mean(g[0] >= -.055):.2f}", flush=True)
if __name__ == "__main__":
    for f in (sys.argv[2:] or list(B.A0)): dict(subsets=subsets, blur=blur, robust=robust, noise=noise, pull=pull, skysplit=skysplit, reach=reach, skyreach=skyreach)[sys.argv[1]](f)
