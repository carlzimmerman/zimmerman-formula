"""SMD3: starlight of the 57 pilot discs left, from their DR10 images, by SMD1's program unchanged (it was tried there on 193 atlas images). No speed is read here.
nice python3 -W ignore -B smd3_light.py              -> smd3_light.csv
nice python3 -W ignore -B smd3_light.py sheet DIR    the pictures with the disc found on each, to look at by eye
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, csv, math; sys.dont_write_bytecode = True; ARG = sys.argv[1:]; sys.argv = sys.argv[:1]
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "SMD1_the_lag_in_small_discs")); import smd1_light as A
np, fits, ProcessPoolExecutor = A.np, A.fits, A.ProcessPoolExecutor
WIDE = (2, 22, 23, 25, 45, 47, 49, 56)          # by eye, on the pictures alone: here the disc is found better as one patch above the line
BAND = {47: (1, 0, 1), 40: (1, 0, 1)}          # by eye: the r image has a gap over the disc; g and z do the work, as where r is missing
OUT = {15: "two galaxies torn or touching", 25: "two galaxies touching (NED: ESO 576-IG 002)", 34: "under a very bright star"}          # by eye, on the pictures alone; kept in the list, left out of the count
def find():
    T = list(csv.DictReader(open(os.path.join(H, "smd3_targets.csv")))); P = [(os.path.join(A.X, "smd3", "img", "%03d.fits" % k), float(q["pixscale"]), .4 * float(q["last_arcsec"])) for k, q in enumerate(T)]; W = ["patch" if k in WIDE else "grow" for k in range(len(T))]
    with ProcessPoolExecutor(4) as ex: O = list(ex.map(A.job, [(*a, 2., 0., BAND.get(k), v) for k, (a, v) in enumerate(zip(P, W))])); O2 = list(ex.map(A.job, [(*a, 3.5, 0., BAND.get(k), v) for k, (a, v) in enumerate(zip(P, W))]))
    return T, P, O, O2
def sheet(out):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; from matplotlib.patches import Ellipse
    T, P, O, _ = find()
    for s in range(0, len(T), 15):
        fig, ax = plt.subplots(3, 5, figsize=(17.5, 11)); [a.axis("off") for a in ax.flat]
        for a, k in zip(ax.flat, range(s, min(s + 15, len(T)))):
            d = np.nan_to_num(np.asarray(fits.open(P[k][0])[0].data, float)); b = d[1] if (d[1] != 0).mean() > .5 else d[0]; m = np.median(b); g = 1.4826 * np.median(abs(b - m)) + 1e-9; n = b.shape[0]; e = n / 2 * P[k][1]; a.imshow(np.arcsinh((b - m) / g / 3), origin="lower", cmap="gray_r", vmin=-.3, vmax=4, extent=(e, -e, -e, e)); o = O[k]; ti = "%d %s" % (k, T[k]["name"][8:])
            if o:
                q = A.sums(o, 0., np.loadtxt(os.path.join(H, "..", "SMD1_the_lag_in_small_discs", "smd1_colour_line.txt")))
                for w, c in ((q["a26"], "r"), (q["a50"], "c")): a.add_patch(Ellipse((o["cx"], o["cy"]), 2 * w * o["ba"], 2 * w, angle=-o["pa"], fill=False, ec=c, lw=1))
                ti += "  b/a %.2f, g-r %.2f" % (o["ba"], q["gr"])
            else: ti += "  NOT FOUND"
            a.set_title(ti, fontsize=8); a.set_xlim(.62 * e, -.62 * e); a.set_ylim(-.62 * e, .62 * e)
        fig.tight_layout(); fig.savefig(os.path.join(out, "sheet_%d.png" % (s // 15)), dpi=62); plt.close(fig)
def main():
    b = fits.open(os.path.join(A.X, "wrb1", "ls10", "survey-bricks-dr10-south.fits.gz"))[1].data; c = np.loadtxt(os.path.join(H, "..", "SMD1_the_lag_in_small_discs", "smd1_colour_line.txt")); T, P, O, O2 = find()
    w = csv.writer(open(os.path.join(H, "smd3_light.csv"), "w")); w.writerow("name ebv has_r fr gr a50 a26 ba pa dx dy fr_other_cut gr_other_cut a50_other_cut out".split()); n = 0
    for k, (q, o, o2) in enumerate(zip(T, O, O2)):
        a, d = float(q["ra"]), float(q["dec"]); E = float(b["ebv"][np.argmin(np.hypot((b["ra"] - a) * math.cos(math.radians(d)), b["dec"] - d))])
        if o is None: w.writerow([q["name"], "%.4f" % E] + [""] * 12 + [OUT.get(k, "not found")]); print("not found:", k, q["name"]); continue
        s = A.sums(o, E, c); s2 = A.sums(o2, E, c) if o2 else dict(fr=np.nan, gr=np.nan, a50=np.nan); w.writerow([q["name"], "%.4f" % E, int(o["have"][1])] + ["%.4g" % v for v in (s["fr"], s["gr"], s["a50"], s["a26"], s["ba"], o["pa"], o["cx"], o["cy"], s2["fr"], s2["gr"], s2["a50"])] + [OUT.get(k, "")]); n += 1
        if abs(math.log10(s2["fr"] / s["fr"])) > .05 or not -.1 < s["gr"] < 1.1 or not o["have"][1]: print("look again: %d %s light by the other cut %+.3f dex, g - r %.2f, r image %s" % (k, q["name"], math.log10(s2["fr"] / s["fr"]), s["gr"], o["have"][1]))
    print(n, "discs weighed;", len(OUT), "left out by eye")
if __name__ == "__main__": sheet(ARG[1]) if ARG[:1] == ["sheet"] else main()
