#!/usr/bin/env python3
"""GOC1: how many targets of older lanes that asked only for "not zero" lie in blank parts of the ACT pressure map?   python3 goc1_blank_count.py -> goc1_blank_count.out"""
from goc1_lib import *; import time
EXT = os.path.join(os.path.dirname(REPO), "_external_data"); M = YMap(); OUT = []
def P(s): print(s, flush=True); OUT.append(s)
G = {}
def blank(ra, de):
    r, c = int(round(row(de))), int(round(col(ra))) % NX; k = (r // 6, c // 6)
    if k not in G: r0, c0 = max(min(k[0] * 6 - 3, M.NR - 13), 0), min(max(k[1] * 6 - 3, 0), NX - 13); G[k] = M.cut(r0, r0 + 12, c0, c0 + 12).astype(float).std() < BLANK
    return G[k]
def count(lab, ra, de, w=None, cap=6000):
    ok = (de > -35.9) & (de < 3.4); ra, de = ra[ok], de[ok]; n = len(ra); k = np.arange(n) if n <= cap else np.random.default_rng(1).choice(n, cap, replace=False); b = np.array([blank(ra[i], de[i]) for i in k]); nth = (ra[k] > 90) & (ra[k] < 300); P(f"{lab:58s} {n:7d} targets, {'all' if n <= cap else 'random ' + str(cap)} looked at: blank {100 * b.mean():5.1f} %   (RA 90-300: {100 * b[nth].mean() if nth.any() else 0:.1f} % of {nth.sum()}; the rest {100 * b[~nth].mean() if (~nth).any() else 0:.1f} % of {(~nth).sum()})")
P("Blank = pixel scatter below 1.5e-6 in the 12 x 12 pixels at the target. Lanes that required only finite and not zero.")
L = np.load(os.path.join(REPO, "real_research", "data", "lensing_rar", "lr_lenses.npz")); m = (L["logM"] >= 10.6) & (L["logM"] <= 11.0)
count("GH3 / GH4, KiDS lenses, z <= 0.25", L["ra"][m & (L["z"] <= .25)], L["dec"][m & (L["z"] <= .25)]); count("GH3 / GH4 / GH5, KiDS lenses, all z", L["ra"][m], L["dec"][m])
f = os.path.join(EXT, "gh5_work", "gh5_lenses.npz")
if os.path.exists(f): D = np.load(f); c = D["cen"].astype(bool); count("GH5, DESI centrals", D["ra"][c], D["dec"][c]); q = c & (D["comp"] > .8); count("GH5, DESI centrals, complete tier", D["ra"][q], D["dec"][q])
h = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data; g = lambda k: np.asarray(h[k], float); Mg = np.clip(g("MGAS500") * 1e11, 1, None); s = (np.log10(Mg) >= 13.1) & (np.log10(Mg) < 13.6) & (g("BEST_Z") >= .05) & (g("BEST_Z") <= .3) & (g("DEC") > -35) & (g("DEC") < 3.5); count("FR3, eRASS1 clusters", g("RA")[s], g("DEC")[s])
for p in sys.argv[1:]:
    d = fits.open(p, memmap=True)[1].data; ra, de, z, M_, sat = (np.asarray(d[k]) for k in ("RA", "DEC", "Z", "M_HALO", "IS_SAT")); s = ~sat & (ra >= 125) & (ra <= 240) & (de >= -6) & (de <= 3.5) & (z >= .05) & (z <= .3) & (M_ >= 10 ** 13.5) & (M_ < 10 ** 14.5); count("GO2, DESI groups in its box (before its isolation cut)", ra[s].astype(float), de[s].astype(float))
open(os.path.join(HERE, "goc1_blank_count.out"), "w").write("\n".join(OUT) + "\n")
