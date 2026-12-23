"""CNL1 blind: what a rung holds, and the three words, as frozen on the criteria page. Used on the sky and on practice skies alike. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
from blind_lib import *; from scipy.stats import chi2 as X2
def holds(stars, W, gb, gu):
    """H and G in host star masses; stars = companions' stars, background off, whole"""
    s = np.maximum(np.asarray(stars, float), 0); return W + .05 + 1.95 * s + .2 + np.asarray(gb), np.maximum(1.25 * W + .05 + 2.56 * s + .6 + np.asarray(gu), 4.7)
def word1(need, err, ratio, H, G, names=RUNG):
    """need raw; the planted ratio comes off only where above 1"""
    use = np.isfinite(need) & (need > 0); g = []
    for q in range(len(need)):
        if not use[q]: g.append("-"); continue
        l = np.log(need[q]) - np.log(max(ratio[q], 1.)); lo, hi = np.exp(l - 2 * err[q]), np.exp(l + 2 * err[q]); g.append("SHORT" if lo > G[q] else "HELD" if lo < H[q] and hi < 2 * G[q] else "OPEN" if err[q] <= .3 else "open, too noisy")
    c = [q for q in range(len(need)) if g[q] in ("SHORT", "HELD", "OPEN")]; s = [g[q] == "SHORT" for q in c]
    if len(c) >= 2 and all(s): w = "SHORT ON EVERY RUNG"
    else:
        k = len(c)
        while k > 0 and s[k - 1]: k -= 1
        if len(c) - k >= 2: w = f"THE LAW STOPS BY {names[c[k]]} COMPANIONS"
        elif not any(s) and len(c) >= 2 and sum(g[q] == "HELD" for q in c) >= len(c) - 1: w = "THE LAW HOLDS TO THE GROUPS"
        else: w = "CANNOT TELL"
    return w, g
def _chi(y, m, v, d0, tau):
    """least chi-square with a level d ~ N(d0, tau)"""
    a = (1 / v).sum() + 1 / tau ** 2; b = ((y - m) / v).sum() + d0 / tau ** 2; d = b / a; return float(((y - m - d) ** 2 / v).sum() + ((d - d0) / tau) ** 2), float(d)
def word2(need, err, ratio, H, halo, both=False):
    u = np.isfinite(need) & (need > 0); y, v = np.log(need[u]), err[u] ** 2; cl, dl = _chi(y, np.log((H * ratio)[u]), v + (.01 if both else 0), 0., .1); ch, dh = _chi(y, np.log(halo[u]), v + .01, np.log(.8), .3); n = int(u.sum()); d = cl - ch
    if abs(d) < 9: w = "CANNOT TELL"
    else: w = ("ORDINARY HALOS' LADDER" if d > 0 else "LAW'S LADDER") if X2.sf(min(cl, ch), n) > .01 else "NEITHER"
    return w, dict(law=cl, halos=ch, p_law=float(X2.sf(cl, n)), p_halos=float(X2.sf(ch, n)), level_law=float(np.exp(dl)), level_halos=float(np.exp(dh)), n=n)
def word3(lx, ly, err):
    """slope of ln need against ln held, both in solar masses"""
    u = np.isfinite(ly); x, y, w = lx[u], ly[u], 1 / err[u] ** 2; xm, ym = (w * x).sum() / w.sum(), (w * y).sum() / w.sum(); sxx = (w * (x - xm) ** 2).sum(); b = (w * (x - xm) * (y - ym)).sum() / sxx; c = (w * (y - ym - b * (x - xm)) ** 2).sum() / max(u.sum() - 2, 1); e = max(sxx ** -.5 * max(c, 1) ** .5, .12); return "CLIMBS FASTER THAN THE LAW" if b - 1 > 3 * e else "KEEPS THE LAW'S SLOPE" if abs(b - 1) <= 2 * e else "CANNOT TELL", float(b), float(e), float(c)
