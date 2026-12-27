"""SMD3, second program (blind twin), part 1: the light of the 57 WALLABY pilot discs on the Legacy Surveys images, measured by another hand.
  smd3b_light.py measure          smd3b_light.csv, one line per image; no speed is read here
  smd3b_light.py sheet FOLDER     pictures of the outlines and masks for the eye (FOLDER is outside the repo)
  smd3b_light.py check            the pixel scale and the light beside the survey's own catalogue
How: sharp peaks outside the disc are masked, inside it only those picked by eye as stars (STARS); the disc is the patch above 25 mag per square arcsec (g and z together) at the middle; its second moments give middle,
flattening and direction; light is summed in ellipses of that shape, each masked pixel (and, near and beyond the rim, each clipped one) taking the mean of its own ring; the sky comes from a ring outside;
the sum ends where the g ring falls to 27 mag per square arcsec or into the noise, and an exponential tail is added (at most 6 in 100). Half-light axis along the long axis.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import csv, gzip, io, os, sys
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import numpy as np
from scipy import ndimage as nd
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); REPO = os.path.dirname(os.path.dirname(LANE)); EXT = os.path.join(REPO, "_external_data")
OUTSIDE = {15: "two galaxies torn or touching", 25: "a pair touching", 34: "under a very bright star"}      # left out in the rules
RED = np.array([3.214, 2.165, 1.211]); NATIVE = .262
SB = lambda mag: 10 ** (.4 * (22.5 - mag)) * NATIVE ** 2         # nanomaggies per native pixel at so many mag per square arcsec
# by eye on the pictures alone, before any speed: peaks inside a disc that are stars or other galaxies (x, y in pixels; the mask's size follows the brightness). All other peaks inside a disc are its own knots and are kept
STARS = {0: ((145, 98), (121, 142), (149, 143), (146, 149), (103, 125)), 1: ((122, 115), (116, 121), (122, 121), (128, 121), (136, 142)), 2: ((101, 103), (113, 110), (156, 132), (147, 133)), 5: ((93, 103), (97, 134), (120, 156)), 6: ((134, 84), (150, 99), (148, 116)),
         7: ((115, 114),), 8: ((134, 113), (111, 123)), 9: ((131, 108),), 11: ((140, 118),), 12: ((148, 117), (146, 155)), 13: ((122, 148), (121, 156)), 14: ((103, 133),), 19: ((122, 126), (131, 111)), 20: ((120, 97), (113, 124), (114, 127), (138, 144)), 21: ((135, 104), (102, 129)), 22: ((113, 124),),
         23: ((128, 138),), 26: ((113, 118), (151, 114)), 32: ((102, 124), (158, 130), (97, 137), (110, 149)), 33: ((110, 155),), 35: ((100, 113), (107, 119)), 37: ((93, 122),), 38: ((127, 124),), 40: ((126, 102),), 44: ((168, 66), (151, 93), (176, 96)), 45: ((143, 141), (147, 141), (140, 153)), 48: ((149, 147),),
         49: ((110, 120),), 50: ((114, 145),), 51: ((157, 111),), 54: ((152, 111), (150, 112), (103, 134)), 55: ((98, 110), (91, 149), (100, 160), (124, 171)), 56: ((140, 128),)}
ROWS = (1, 12, 45, 51)                                            # bleeding rows cross the disc
HAND = {42: ((135, 112.5, 3), (139, 114.5, 3), (135, 108, 2.2), (152, 112, 6.5)),      # stars and a small galaxy at the rim
        47: ((135, 93, 9),), 51: ((160, 96, 8),),                                                 # galaxies beside the disc
        44: ((142, 32, 40), (183, 32, 44), (100, 30, 22), (60, 30, 22), (225, 30, 22)),      # two very bright stars below the disc
        39: ((139.7, 125.5, 3.2), (142, 121, 4.2), (144.5, 116.5, 4), (147, 112, 3.2))}      # a small red galaxy on edge over the disc's rim

def targets(): return list(csv.DictReader(open(os.path.join(LANE, "smd3_targets.csv"))))

def dust(ra, dec):
    t = fits.open(io.BytesIO(gzip.open(os.path.join(EXT, "wrb1", "ls10", "survey-bricks-dr10-south.fits.gz")).read()))[1].data
    a, d = np.radians(np.asarray(t["ra"], float)), np.radians(np.asarray(t["dec"], float)); e = np.asarray(t["ebv"], float); out = []
    for x, y in zip(np.radians(ra), np.radians(dec)):
        s = np.sin((d - y) / 2) ** 2 + np.cos(d) * np.cos(y) * np.sin((a - x) / 2) ** 2; out.append(e[np.argmin(s)])
    return np.array(out)

def spot(m, x0, y0, r):
    """adds a round mask"""
    a, b, c, d = max(int(y0 - r) - 1, 0), int(y0 + r) + 2, max(int(x0 - r) - 1, 0), int(x0 + r) + 2; y, x = np.ogrid[a:min(b, 256), c:min(d, 256)]; m[a:b, c:d] |= (x - x0) ** 2 + (y - y0) ** 2 <= r * r

def ellipse(g, shape=(256, 256)):
    """long-axis distance of every pixel in the ellipse system g = (x, y, axis ratio, angle)"""
    x0, y0, q, th = g; y, x = np.mgrid[:shape[0], :shape[1]].astype(float); x -= x0; y -= y0
    return np.hypot(x * np.cos(th) + y * np.sin(th), (-x * np.sin(th) + y * np.cos(th)) / q)

def stars(P, seen, pix):
    """sharp peaks: the picture less its median over 7 pixels, in units of noise and of the light below; each gets a round mask that grows with its brightness. Peaks near the middle are left for ring clipping"""
    s = np.zeros(P[0].shape); mask = np.zeros(s.shape, bool)
    use = [k for k in range(3) if seen[k].mean() > .5]
    for k in use: med = nd.median_filter(P[k], 7); ex = P[k] - med; n = 1.4826 * np.median(abs(ex[seen[k]])); s += ex / np.sqrt((5 * n) ** 2 + (.35 * np.maximum(med, 0)) ** 2) / len(use)
    top = (s == nd.maximum_filter(s, 3)) & (s > 1.); lab = []
    for j, i in zip(*np.where(top)):
        f = sum(np.sum(np.maximum(P[k][max(j - 2, 0):j + 3, max(i - 2, 0):i + 3] - np.median(P[k][max(j - 6, 0):j + 7, max(i - 6, 0):i + 7]), 0)) for k in use) / len(use) * (pix / NATIVE) ** 2      # its light, nanomaggies
        r = max(1.6, (1.3 + .9 * np.log10(max(f, 1.))) * 1.5 / pix, 1.2 * (max(f, 1) / 150.) ** .42 / pix); lab.append((i, j, r, f)); spot(mask, i, j, r)
    rows = np.zeros(s.shape, bool)
    for k in use:                                                   # bleeding rows of very bright stars
        m = nd.median_filter(P[k], (9, 1)); rows |= nd.binary_opening((P[k] > np.maximum(4 * m, 0) + .15) & seen[k], np.ones((1, 7)))
    return mask | rows, lab, rows

def patch(P, seen, mask, first=None):
    """the disc: connected patch at the middle above 25 mag per square arcsec"""
    lim = SB(25.); c = .5 * (P[0] / lim + P[2] / (3. * lim)); w = (~mask).astype(float); s = nd.gaussian_filter(c * w, 1.) / np.maximum(nd.gaussian_filter(w, 1.), .05)
    on = s > 1.; on &= nd.gaussian_filter(w, 1.) > .05
    lab, n = nd.label(on); y, x = np.mgrid[:256, :256]; d = np.hypot(x - 127.5, y - 127.5); best, k = -1, 0
    for j in range(1, n + 1):
        q = lab == j; a = q.sum(); near = d[q].min()
        if near < 12 and a > best: best, k = a, j
    q = nd.binary_fill_holes(lab == k); return q

def moments(q, w=None):
    y, x = np.nonzero(q); x0, y0 = x.mean(), y.mean(); xx, yy, xy = np.mean((x - x0) ** 2) + 1 / 12, np.mean((y - y0) ** 2) + 1 / 12, np.mean((x - x0) * (y - y0))
    t = .5 * np.arctan2(2 * xy, xx - yy); r = np.hypot(.5 * (xx - yy), xy); A, B = np.sqrt(.5 * (xx + yy) + r), np.sqrt(max(.5 * (xx + yy) - r, 1e-3)); return (x0, y0, B / A, t), 2 * A

def rings(P, a, ok, edges, clip_from=0.):
    """in each ring the mean of the pixels that are kept (beyond clip_from also clipped: 5 robust scatters up, 6 down), and the full sum with the rest filled by it"""
    k = np.digitize(a, edges) - 1; n = len(edges) - 1; mean, total, err, keep = np.zeros(n), np.zeros(n), np.zeros(n), ok.copy()
    for j in range(n):
        i = k == j
        if not i.any(): mean[j] = mean[j - 1] if j else 0.; continue
        v = P[i]; g = ok[i].copy()
        if g.sum() < 3: mean[j] = v[g].mean() if g.any() else (mean[j - 1] if j else v.mean()); total[j] = mean[j] * i.sum(); continue
        if g.sum() >= 12 and edges[j] >= clip_from:
            for _ in range(6):
                m = np.median(v[g]); s = 1.4826 * np.median(abs(v[g] - m)) + 1e-9; h = ok[i] & (v < m + 5 * s) & (v > m - 6 * s)
                if (h == g).all(): break
                g = h
        mean[j] = v[g].mean(); err[j] = v[g].std() / np.sqrt(g.sum()); total[j] = v[g].sum() + mean[j] * (~g).sum(); t = keep[i]; t[~g] = False; keep[i] = t
    return mean, total, err, keep

def one(i, t):
    pix = float(t["pixscale"]); d = np.nan_to_num(fits.open(os.path.join(EXT, "smd3", "img", "%03d.fits" % i))[0].data.astype(float)); seen = [nd.binary_erosion(p != 0, iterations=1, border_value=1) for p in d]
    f2 = (pix / NATIVE) ** 2
    mask, lab, rows = stars(d, seen, pix); hand = np.zeros((256, 256), bool)
    for hx, hy, hr in HAND.get(i, ()): spot(hand, hx, hy, hr)
    q = patch(d, seen, hand); g, A = moments(q)
    for turn in range(5):
        a = ellipse(g); m = hand.copy(); c = .5 * (d[0] / SB(25.) + d[2] / (3. * SB(25.))); e = np.arange(0, 256, max(1.5, A / 25)); mean, _, _, _ = rings(c, a, ~mask & ~hand, e, .5 * A); mod = np.interp(a, .5 * (e[1:] + e[:-1]), mean)
        for sx, sy, r, fl in lab:
            if a[sy, sx] > A or any(np.hypot(sx - u, sy - v) < 1.1 for u, v in STARS.get(i, ())): spot(m, sx, sy, r)
        m |= rows & (a > (.1 if i in ROWS else 1.) * A)
        p2 = [np.where(m, mod * SB(25.), d[0]), d[1], np.where(m, 3 * mod * SB(25.), d[2])]; q = patch(p2, seen, np.zeros_like(m)); q &= a < 1.6 * A; new, An = moments(q); done = abs(An / A - 1) < .01 and abs(new[2] - g[2]) < .01; g, A = new, An
        if done: break
    a = ellipse(g); ok = ~m; wide = ellipse((g[0], g[1], max(g[2], .6), g[3])); far = (a > max(1.5 * A, A + 6)) & (wide > 1.25 * A) & (wide < max(2.2 * A, A + 30)); sky = []; step = max(1., A / 30); e = np.arange(0, min(2.2 * A + 8, 180), step); mid = .5 * (e[1:] + e[:-1]); K = []
    for k in range(3):
        v = d[k][far & ok & seen[k]]
        if len(v) < 200: sky.append(0.); K.append(rings(d[k], a, ok & seen[k], e, .9 * A) if seen[k].mean() > .3 else None); continue
        for _ in range(8): c0, s0 = np.median(v), 1.4826 * np.median(abs(v - np.median(v))); v = v[abs(v - c0) < 3 * s0]
        sky.append(float(np.median(v))); K.append(rings(d[k] - sky[-1], a, ok & seen[k], e, .9 * A))
    hole = [float(((d[k] == 0) & (a < 1.1 * A)).sum() / (a < 1.1 * A).sum()) for k in range(3)]
    # where the sum ends: g ring at 27 mag per square arcsec, or below 3 times its own error and the sky's (taken as 26.8 at worst)
    mg, eg = K[0][0], K[0][2]; low = np.where((mg < SB(27.)) | (mg < 3 * eg))[0]; low = low[mid[low] > .8 * A]; j = int(low[0]) if len(low) else len(mid) - 1; j = min(j, int(np.searchsorted(mid, 1.8 * A))); out = dict(i=i, name=t["name"]); T = []; half = []; tails = []
    for k in range(3):
        if K[k] is None: T.append(np.nan); half.append(np.nan); tails.append(np.nan); continue
        s = K[k][1][:j]; C = np.cumsum(s); w = (mid[:j] > .55 * mid[j - 1]) & (K[k][0][:j] > 0); b = np.polyfit(mid[:j][w], np.log(K[k][0][:j][w]), 1) if w.sum() > 3 else (-1., 0.); h = min(max(-1 / b[0], .05 * A) if b[0] < 0 else .35 * A, .35 * A); E = e[j]
        area = np.pi * g[2]; tail = 2 * area * np.exp(b[0] * E + b[1]) * h * (E + h) if b[0] < 0 else 0.; tail = min(max(tail, 0), .06 * C[-1]); tot = C[-1] + tail; T.append(tot * f2); half.append(float(np.interp(.5 * tot, np.r_[0, C], e[:j + 1])) * pix); tails.append(tail / tot)
    ap = a < e[j]; w26 = np.where(mg < SB(26.))[0]; a26 = mid[w26[mid[w26] > .5 * A][0]] if (mid[w26] > .5 * A).any() else mid[-1]
    plain = [float((np.where(ap, d[k] - sky[k], 0) * ok).sum() * f2) if K[k] is not None else np.nan for k in range(3)]
    out.update(x=g[0], y=g[1], ba=g[2], pa=np.degrees(np.arctan2(-np.cos(g[3]), np.sin(g[3]))) % 180, a25=A * pix, a_end=e[j] * pix, a26=a26 * pix, raw_g=T[0], raw_r=T[1], raw_z=T[2], half_g=half[0], half_r=half[1], half_z=half[2], hole_r=hole[1], hole_g=hole[0], hole_z=hole[2], masked=float((~ok & ap).sum() / ap.sum()), tail_g=tails[0], sky_g=sky[0] / SB(27.), sky_r=sky[1] / SB(27.), sky_z=sky[2] / SB(27.), unfilled_g=plain[0] / T[0])
    return out, dict(d=d, a=a, m=m, A=A, end=e[j], g=g, keep=K[0][3], half=(half[1] if half[1] == half[1] and hole[1] < .02 else np.sqrt(half[0] * half[2])) / pix)

def measure():
    T = targets(); O = []; ebv = dust([float(t["ra"]) for t in T], [float(t["dec"]) for t in T])
    for i, t in enumerate(T): o, _ = one(i, t); o["ebv"] = ebv[i]; O.append(o)
    m = lambda f: np.where(np.array(f, float) > 0, 22.5 - 2.5 * np.log10(np.maximum(np.array(f, float), 1e-9)), np.nan)
    G, R, Z = (m([o["raw_" + b] for o in O]) - ebv * c for b, c in zip("grz", RED)); sound = np.array([o["hole_r"] < .02 and np.isfinite(o["raw_r"]) for o in O]); left = np.array([o["i"] in OUTSIDE for o in O])
    k = sound & ~left; c = np.polyfit((G - Z)[k], (G - R)[k], 1); res = (G - R)[k] - np.polyval(c, (G - Z)[k]); keep = abs(res) < 3 * 1.4826 * np.median(abs(res)) + 1e-3; c = np.polyfit((G - Z)[k][keep], (G - R)[k][keep], 1); res = (G - R)[k] - np.polyval(c, (G - Z)[k])
    print("colour relation from this lane's own %d discs with a sound r image: g - r = %.4f + %.4f (g - z), scatter %.3f mag (worst %+.3f)" % (k.sum(), c[1], c[0], 1.4826 * np.median(abs(res)), res[np.argmax(abs(res))])); old = np.loadtxt(os.path.join(REPO, "closure_2026_12_26", "SMD1_the_lag_in_small_discs", "smd1_colour_line.txt")); gz = np.median((G - Z)[k]); print("SMD1's line at the middle colour %.2f gives g - r %.3f, mine %.3f" % (gz, old[0] + old[1] * gz, np.polyval(c, gz)))
    # half-light axis: r where sound; else from g and z, with the ratio seen in the others
    hg, hr, hz = (np.array([o["half_" + b] for o in O], float) for b in "grz"); hq = np.sqrt(hg * hz); ratio = np.median((hr / hq)[k]); print("half-light axis in r over the mean of g and z: %.3f, scatter %.3f" % (ratio, np.std((hr / hq)[k])))
    gr = np.where(sound, G - R, np.polyval(c, G - Z)); Rm = np.where(sound, R, G - gr); a50 = np.where(sound, hr, ratio * hq)
    with open(os.path.join(HERE, "smd3b_light.csv"), "w") as f:
        w = csv.writer(f); cols = "name ebv sound_r fr gr gz a50 a25 a26 a_end ba pa x y fg fz half_g half_r half_z hole_r masked tail_g unfilled_g sky_g sky_r sky_z out".split(); w.writerow(cols)
        for n, o in enumerate(O):
            v = dict(o, sound_r=int(sound[n]), fr=10 ** (.4 * (22.5 - Rm[n])), gr=gr[n], gz=(G - Z)[n], a50=a50[n], fg=10 ** (.4 * (22.5 - G[n])), fz=10 ** (.4 * (22.5 - Z[n])), out=OUTSIDE.get(n, "")); w.writerow([v[q] if isinstance(v[q], (str, int)) else "%.4f" % v[q] if q in ("ebv", "gr", "gz", "ba", "hole_r", "masked", "tail_g", "unfilled_g", "sky_g", "sky_r", "sky_z") else "%.5g" % v[q] for q in cols])
    for n, o in enumerate(O): print("%2d %-15s r %s fr %8.0f g-r %.3f g-z %.3f a50 %5.1f a25 %5.1f end %5.1f b/a %.2f pa %5.1f masked %.3f tail %.3f not filled %.3f sky (share of 27 mag) %+.2f %+.2f %+.2f %s" % (n, o["name"][8:], "yes" if sound[n] else "NO ", 10 ** (.4 * (22.5 - Rm[n])), gr[n], (G - Z)[n], a50[n], o["a25"], o["a_end"], o["ba"], o["pa"], o["masked"], o["tail_g"], o["unfilled_g"], o["sky_g"], o["sky_r"], o["sky_z"], OUTSIDE.get(n, "")))

def sheet(where, a=0, b=5):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; T = targets(); os.makedirs(where, exist_ok=True)
    for s in range(int(a), int(b)):
        f, ax = plt.subplots(3, 4, figsize=(20, 15.4)); ax = ax.ravel()
        for j, i in enumerate(range(12 * s, min(57, 12 * s + 12))):
            o, q = one(i, T[i]); z = ax[j]; im = np.arcsinh((q["d"][0] / .003 + q["d"][2] / .009) / 2) / 7; im = np.clip(im, 0, 1); rgb = np.dstack([im, im, im]); rgb[q["m"]] = rgb[q["m"]] * .5 + np.array([.5, .1, .1]); r = max(25, 1.9 * q["A"]); z.imshow(rgb, origin="lower", interpolation="nearest"); z.contour(q["a"], [q["half"]], colors="lime", linewidths=1); z.contour(q["a"], [q["A"]], colors="yellow", linewidths=1); z.contour(q["a"], [q["end"]], colors="cyan", linewidths=1); z.set_xlim(q["g"][0] - r, q["g"][0] + r); z.set_ylim(q["g"][1] - r, q["g"][1] + r); z.set_title("%d %s b/a %.2f %s" % (i, T[i]["name"][8:], o["ba"], "OUT" if i in OUTSIDE else ""), fontsize=12)
        for z in ax[len(range(12 * s, min(57, 12 * s + 12))):]: z.axis("off")
        plt.tight_layout(); plt.savefig(os.path.join(where, "outline%d.png" % s), dpi=62); plt.close()

def check():
    """the survey's own fitted light for the few discs it lists whole (one brick, model near the middle) beside mine, raw"""
    T = {t["name"]: i for i, t in enumerate(targets())}; best = {}
    for c in csv.DictReader(open(os.path.join(EXT, "wrb1", "ls10", "ls10_counterparts.csv"))):
        if c["wname"] in T and c["TYPE"] in ("SER", "EXP", "DEV") and float(c["FLUX_G"]) > best.get(c["wname"], {"FLUX_G": 700})["FLUX_G"] and float(c["sep_arcsec"]) < 20: best[c["wname"]] = {k: float(c[k]) for k in ("FLUX_G", "FLUX_R", "FLUX_Z", "SHAPE_R", "sep_arcsec", "FRACFLUX_R")}
    L = {t["name"]: t for t in csv.DictReader(open(os.path.join(HERE, "smd3b_light.csv")))}; q = []
    for n, b in sorted(best.items(), key=lambda k: T[k[0]]):
        e = float(L[n]["ebv"]); v = [float(L[n]["fg"]) * 10 ** (-.4 * e * RED[0]) / b["FLUX_G"], float(L[n]["fr"]) * 10 ** (-.4 * e * RED[1]) / b["FLUX_R"] if L[n]["sound_r"] == "1" and b["FLUX_R"] > 0 else np.nan, float(L[n]["fz"]) * 10 ** (-.4 * e * RED[2]) / b["FLUX_Z"]]; q.append(v); print("  %2d %-15s pixel %5s mine over the catalogue's: g %.3f r %.3f z %.3f; half-light %.1f, catalogue %.1f; b/a %s %s" % (T[n], n[8:], targets()[T[n]]["pixscale"], *v, float(L[n]["a50"]), b["SHAPE_R"], L[n]["ba"], L[n]["out"]))
    p = np.array([float(targets()[T[n]]["pixscale"]) for n in sorted(best, key=lambda k: T[k])]); b = np.polyfit(np.log10(p), np.log10(np.array(q)[:, 0]), 1)[0]
    print("middle of the ratio g %.3f r %.3f z %.3f; %d discs; with the factor (pixscale/0.262)^2 the ratio goes as the pixel to the power %+.2f (without it, %+.2f): the factor is right" % (*np.nanmedian(np.array(q), 0), len(q), b, b - 2))

if __name__ == "__main__": {"measure": measure, "sheet": sheet, "check": check}[sys.argv[1]](*sys.argv[2:])
