"""SMD1: starlight of the 56 small WALLABY discs from their DR10 images, by a program that has to find each disc itself. No speed is read here.
python3 -W ignore -B smd1_light.py test [part parts]    the same program on SWI2's 207 atlas images, set beside the atlas
python3 -W ignore -B smd1_light.py         -> smd1_light.csv
Disc: the brightest patch near the gas's centre; its ellipse from its own shape; rings with stars and neighbours clipped; light inside the 26 mag line (r) as the atlas counts it. No r image: r from g and z with the colour line of the discs that have all three.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, csv, math; sys.dont_write_bytecode = True
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from astropy.io import fits
from scipy import ndimage as nd
from concurrent.futures import ProcessPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(H, "..", ".."); X = os.path.join(REPO, "_external_data"); EXT = np.array([3.214, 2.165, 1.211])

def sky(v, m):
    k = m & (v != 0) & np.isfinite(v)
    for _ in range(12): c = np.median(v[k]); s = 1.4826 * np.median(abs(v[k] - c)); k = k & (v < c + 2.5 * s) & (v > c - 4 * s)
    return c, s
WIDE = (0, 4, 5, 7, 33, 39, 42, 49, 54, 55)          # by eye, on the pictures alone: here the disc is found better as one patch above the line
OUT = {16: 'two galaxies touching', 32: 'under a very bright star', 49: 'a very bright star on its rim'}          # by eye; kept in the list, left out of the count
def measure(path, px, near, thr=2.0, shift=0.0, bands=None, way='grow'):
    """px arcsec per pixel; near: how far (arcsec) the disc's middle may lie from the image's"""
    d = np.asarray(fits.open(path)[0].data, float); n = d.shape[1]; yy, xx = np.mgrid[:n, :n] - (n - 1) / 2; R = np.hypot(xx, yy); have = [bool(np.isfinite(b).all() and (b != 0)[R < .8 * n / 2].mean() > .8) for b in d]
    if bands is not None: have = [h and b for h, b in zip(have, bands)]
    if not (have[0] and (have[1] or have[2])): return None
    e = [sky(b, R > .72 * n / 2) if h else (0, 1) for b, h in zip(d, have)]; D = np.array([b - c - shift * s / 30 for b, (c, s) in zip(d, e)]); z = np.sum([D[i] / e[i][1] for i in range(3) if have[i]], 0) / math.sqrt(sum(have)); zf = nd.median_filter(z, 5 if px < 2.5 else 3); sm = nd.gaussian_filter(zf, 1.); ss = sky(sm, R > .72 * n / 2)[1]; seg, _ = nd.label(sm > 1.5 * thr * ss)
    pk = sm * np.exp(-(R * px / near) ** 2); i0 = np.unravel_index(np.argmax(pk), pk.shape); base = 1.5 * thr * ss          # stars are smoothed away first; the disc grows down from its brightest place near the gas's middle and stops where it would swallow a neighbour
    if sm[i0] < base: return None
    lv, m, old = sm[i0] / 1.25, None, None
    if way == 'patch':
        wt = z.clip(0) * np.exp(-(R * px / near) ** 2); ids = np.unique(seg[(R * px < near) & (seg > 0)]); g_ = seg.copy(); k = max(ids, key=lambda i: wt[seg == i].sum()); l2, _ = nd.label(nd.binary_opening(seg == k, iterations=2)); m = nd.binary_fill_holes(l2 == max(np.unique(l2[l2 > 0]), key=lambda i: wt[l2 == i].sum())); i0 = tuple(np.argwhere(m & (seg == k))[0])
    while way == 'grow':
        lv = max(lv, base); g_, _ = nd.label(sm > lv); u = nd.binary_fill_holes(g_ == g_[i0]); c_ = np.array([(u * yy).sum(), (u * xx).sum()]) / u.sum(); ar = u.sum()
        if old is not None and old[1] > 40 and (np.hypot(*(c_ - old[0])) > .3 * math.sqrt(ar / math.pi) or ar > 2.2 * old[1]): break
        m, old = u, (c_, ar)
        if lv <= base: break
        lv /= 1.12
    seg[m] = 0; seg[seg == g_[i0]] = 0; lab = seg.max() + 1; seg[m] = lab; seg[(sm > base) & (seg == 0)] = lab + 1; w = np.sqrt(np.clip(sm, 0, np.percentile(sm[m], 90))) * m
    for _ in range(2): cx, cy = (w * xx).sum() / w.sum(), (w * yy).sum() / w.sum(); u = m.astype(float); a, b, c = [(u * p).sum() / u.sum() for p in ((xx - cx) ** 2, (yy - cy) ** 2, (xx - cx) * (yy - cy))]
    t = .5 * math.atan2(2 * c, a - b); q = math.sqrt(((a - b) / 2) ** 2 + c * c); A, B = 2 * math.sqrt((a + b) / 2 + q), 2 * math.sqrt(max((a + b) / 2 - q, .5)); ba = max(B / A, .15); X_, Y_ = (xx - cx) * math.cos(t) + (yy - cy) * math.sin(t), -(xx - cx) * math.sin(t) + (yy - cy) * math.cos(t); r = np.hypot(X_, Y_ / ba); st = max(1.5, A / 18); ed = np.arange(0, min(2.6 * A, .9 * n / 2) + st, st); nb = ((seg > 0) & (seg != lab) & (r > .6 * A)) | np.any([D_ == 0 for D_, h in zip(d, have) if h], 0); idx = np.digitize(r, ed) - 1; I = np.zeros((3, len(ed) - 1)); E = I + 0; ref = z
    for i in range(len(ed) - 1):
        k = (idx == i) & ~nb; v = ref[k]; ok = np.ones(len(v), bool)
        if len(v) < 5: k = idx == i; v = ref[k]; ok = np.ones(len(v), bool)
        else:
            for _ in range(6): c0 = np.median(v[ok]); s0 = max(1.4826 * np.median(abs(v[ok] - c0)), 1e-9); ok = (v < c0 + 3.5 * s0) & (v > c0 - 5 * s0)
        for j in range(3): w_ = D[j][k][ok]; I[j, i] = w_.mean() if len(w_) else 0; E[j, i] = np.hypot(w_.std() / max(len(w_), 1) ** .5 if len(w_) else 1, e[j][1] / 30)
    area = math.pi * ba * np.diff(ed ** 2) * (px / .262) ** 2; mid = .5 * (ed[1:] + ed[:-1]); return dict(I=I, E=E, area=area, ed=ed * px, mid=mid * px, ba=ba, pa=(math.degrees(t) - 90) % 180, A=A * px, cx=-cx * px, cy=cy * px, have=have, seg=m)
def sums(o, ebv, c0gz=None):
    """flux inside the 26 mag line in r, colour g - r and half-light axis; without r: from g and z"""
    f = 10 ** (.4 * EXT * ebv); I = o["I"] * f[:, None]; sb = lambda v: 22.5 - 2.5 * np.log10(np.maximum(v, 1e-9)) + 5 * math.log10(.262); use = 1 if o["have"][1] else None; g, z = I[0], I[2]
    if use is None: tg, tz = [(v * o["area"])[: max(3, len(o["area"]) // 2)].sum() for v in (g, z)]; gz = 2.5 * math.log10(max(tz, 1e-9) / max(tg, 1e-9)); gr = c0gz[0] + c0gz[1] * gz; ref = g * 10 ** (.4 * gr)
    else: ref = I[1]
    end = next((i for i in range(2, len(ref)) if sb(ref[i] / f[1]) > 26), len(ref)); F = [(v * o["area"])[:end].sum() for v in (g, ref, z)]; c = np.cumsum((ref * o["area"])[:end]); a50 = float(np.interp(.5 * c[-1], np.r_[0, c], o["ed"][: end + 1])); m = lambda a, b: 2.5 * math.log10(b / a) if a > 0 and b > 0 else float("nan"); g2 = m(F[0], F[1]); return dict(fg=F[0], fr=F[1], fz=F[2] if o["have"][2] else float("nan"), gr=g2, gz=m(F[0], F[2]) if o["have"][2] else float("nan"), a26=float(o["ed"][end]), a50=a50, ba=o["ba"], tot=(ref * o["area"]).sum() / F[1])
def job(a): return measure(*a)
def test(part=0, parts=1):
    S = os.path.join(REPO, "closure_2026_12_23", "SWI2_star_discs_from_images"); T = list(csv.DictReader(open(os.path.join(S, "swi2_targets.csv")))); at = {(round(float(x["ra"]), 4), round(float(x["dec"]), 4)): x for x in csv.DictReader(open(os.path.join(X, "dtf1_desi_tf", "sga.csv")))}; Q = []
    for k, q in enumerate(T):
        p = os.path.join(X, "swi2", "%03d.fits" % k); x = at.get((round(float(q["ra"]), 4), round(float(q["dec"]), 4)))
        if os.path.exists(p) and x and float(q["d26_arcmin"]) < 6 and k % parts == part: Q.append((k, q, x, p))
    with ProcessPoolExecutor(3) as ex: O = list(ex.map(job, [(p, float(q["pixscale"]), max(20., 9 * float(q["d26_arcmin"]))) for _, q, _, p in Q])); O2 = list(ex.map(job, [(p, float(q["pixscale"]), max(20., 9 * float(q["d26_arcmin"])), 2., 0., (1, 0, 1)) for _, q, _, p in Q]))
    f = lambda x: float(x) if x not in ("", None) else float("nan"); r = []; gz = []
    for (k, q, x, p), o in zip(Q, O):
        if o is None or not all(o["have"]): r.append([np.nan] * 6); continue
        s = sums(o, float(q["ebv"])); E = float(q["ebv"]); m = {b: f(x[b + "_mag_sb26"]) - EXT[i] * E for i, b in enumerate("grz")}; r.append([.4 * (2.5 * math.log10(s["fr"]) - 22.5 + m["r"]) if m["r"] > 5 else np.nan, s["gr"] - (m["g"] - m["r"]), math.log10(s["a50"] / f(x["r_sma50"])) if f(x["r_sma50"]) > 0 else np.nan, s["ba"] - f(x["ba"]), math.log10(s["a26"] * 2 / 60 / f(x["d26"])), s["gr"]]); gz.append((s["gz"], s["gr"]))
    r = np.array(r); gz = []
    for x in at.values():
        m = [f(x[b + "_mag_sb26"]) - EXT[i] * f(x["ebv"]) for i, b in enumerate("grz")]
        if min(m) > 10 and max(m) < 19 and f(x["dec"]) < 30: gz.append((m[0] - m[2], m[0] - m[1]))
    gz = np.array(gz); k = (gz[:, 0] > .1) & (gz[:, 0] < 1.3) & (abs(gz[:, 1]) < 1.5); gz = gz[k]; e = np.arange(.1, 1.31, .1); md = np.array([[np.median(gz[(gz[:, 0] >= a) & (gz[:, 0] < a + .1), j]) for j in (0, 1)] for a in e[:-1]]); c = np.polyfit(md[:, 0], md[:, 1], 1)[::-1]; u = gz[:, 1] - c[0] - c[1] * gz[:, 0]; k = abs(u) < .3
    print("%d atlas images, %d measured; g - r = %.3f + %.3f (g - z), scatter %.3f" % (len(Q), np.isfinite(r[:, 0]).sum(), *c, np.std(u[k])))
    for i, t in enumerate(("log light in r", "colour g - r", "log half-light axis", "axis ratio", "log 26 mag axis")): v = r[:, i][np.isfinite(r[:, i])]; md = np.median(v); print("  %-20s mine less atlas: middle %+.3f, scatter %.3f, off by over 0.15: %d of %d" % (t, md, 1.4826 * np.median(abs(v - md)), (abs(v - md) > .15).sum(), len(v)))
    b = [(math.log10(sums(o2, float(q["ebv"]), c)["fr"] / sums(o, float(q["ebv"]))["fr"]), sums(o2, float(q["ebv"]), c)["gr"] - sums(o, float(q["ebv"]))["gr"]) for (_, q, _, _), o, o2 in zip(Q, O, O2) if o and o2 and all(o["have"])]; b = np.array(b); print("  without the r image: log light %+.3f, scatter %.3f; colour %+.3f, scatter %.3f" % (np.nanmedian(b[:, 0]), 1.4826 * np.nanmedian(abs(b[:, 0] - np.nanmedian(b[:, 0]))), np.nanmedian(b[:, 1]), np.nanstd(b[:, 1]))); bad = [Q[i][1]["name"] for i in np.where(abs(r[:, 0] - np.nanmedian(r[:, 0])) > .15)[0]]; print("  far off:", bad); np.savetxt(os.path.join(H, "smd1_colour_line.txt"), c, header="g - r = c0 + c1 (g - z), from SWI2's atlas images")
def run():
    b = fits.open(os.path.join(X, "wrb1", "ls10", "survey-bricks-dr10-south.fits.gz"))[1].data; T = list(csv.DictReader(open(os.path.join(H, "smd1_targets.csv")))); c = np.loadtxt(os.path.join(H, "smd1_colour_line.txt")); A = [(os.path.join(X, "smd1", "img", "%03d.fits" % k), float(q["pixscale"]), .4 * float(q["last_arcsec"])) for k, q in enumerate(T)]; W = ['patch' if k in WIDE else 'grow' for k in range(len(T))]
    with ProcessPoolExecutor(3) as ex: O = list(ex.map(job, [(*a, 2., 0., None, v) for a, v in zip(A, W)])); O2 = list(ex.map(job, [(*a, 3.5, 0., None, v) for a, v in zip(A, W)]))
    w = csv.writer(open(os.path.join(H, "smd1_light.csv"), "w")); w.writerow("name ebv has_r fr gr a50 a26 ba pa dx dy fr_other_cut gr_other_cut a50_other_cut out".split()); n = 0
    for k, (q, o, o2) in enumerate(zip(T, O, O2)):
        a, d = float(q["ra"]), float(q["dec"]); E = float(b["ebv"][np.argmin(np.hypot((b["ra"] - a) * math.cos(math.radians(d)), b["dec"] - d))])
        if o is None: w.writerow([q["name"], "%.4f" % E] + [""] * 12 + [OUT.get(k, "not found")]); print("not found:", q["name"]); continue
        s = sums(o, E, c); s2 = sums(o2, E, c) if o2 else dict(fr=np.nan, gr=np.nan, a50=np.nan); w.writerow([q["name"], "%.4f" % E, int(o["have"][1])] + ["%.4g" % v for v in (s["fr"], s["gr"], s["a50"], s["a26"], s["ba"], o["pa"], o["cx"], o["cy"], s2["fr"], s2["gr"], s2["a50"])] + [OUT.get(k, "")]); n += 1
    print(n, "discs weighed")
if __name__ == "__main__": test(*map(int, sys.argv[2:])) if sys.argv[1:2] == ["test"] else run()
