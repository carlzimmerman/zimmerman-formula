"""STO2, addendum A: the shape of the Milky Way's cold part at each bit's last touch, when only streams touch. Growths of STO1 (q 0.15) and STO2 (q 0.45), read only.
  python3 -W ignore -B sto2_last_touch.py shares        python3 -W ignore -B sto2_last_touch.py read N -> sto2_last_touch.out / .json
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); A_ = sys.argv[1:]; sys.argv = [sys.argv[0]]; sys.path[:0] = [ME, os.path.join(ME, "..", "JLY1_calm_charge_that_holds_its_shape")]
from jly1_byradius import *; import jly1_byradius as BR; import numpy as np, math
from concurrent.futures import ProcessPoolExecutor
X = os.path.abspath(os.path.join(ME, "..", "..", "_external_data")); M0_, G_SI, MS, A0_ = 7.5e10, 6.6743e-11, 1.98847e30, dict(canonical=9.3603e-11, alt=1.1312e-10); LINE = {f: (G_SI * M0_ * MS * a) ** .25 / 1e3 / 6 for f, a in A0_.items()}
B_ = 500. * 1.98847e33 / 3.0857e21 ** 2 * 200 * 1.02271                    # K x 200 km/s, kpc^3 per Msun and billion years
def last_touch(d, line, odds=1., lo=4., hi=20., edges=None):
    """share of ordinary matter in place at the last touch; a bit touches only while it and its partner move faster than the line"""
    t, R, m = d["t"], np.maximum(d["R"], 1e-3), d["m"]; sp = np.hypot(d["v"], d["vt"]); e = np.geomspace(.3, 3000, 121); vol = 4 * math.pi / 3 * np.diff(e ** 3); g = d["gather"]; f = np.zeros(R.shape[1]); S = np.ones(R.shape[1]); L = np.zeros(R.shape[1])
    for k in range(1, len(t)):
        mov = sp[k] > line; rho = np.histogram(R[k][mov], e, weights=m[mov])[0] / vol; h = np.where(mov, odds * B_ * rho[np.clip(np.searchsorted(e, R[k]) - 1, 0, len(vol) - 1)], 0.); x = np.exp(-h * (t[k] - t[k - 1])); f = f * x + (1 - x) * CK.share(t[k], *g); L = L * x + (1 - x) * t[k]; S = S * x
    f = f + S; end = sp[-1] < line; r = R[-1]; q = lambda a, b, y: float((y * m)[end & (r > a) & (r < b)].sum() / max(m[end & (r > a) & (r < b)].sum(), 1e-30))
    return dict(f=q(lo, hi, f), age=q(lo, hi, L), never=q(lo, hi, S), by=[q(a, b, f) for a, b in zip(edges[:-1], edges[1:])] if edges is not None else None)
def growths(lane, f): return [dict(np.load(p)) for p in (os.path.join(X, lane, "clock", "%s_%d.npz" % (f, k)) for k in range(4)) if os.path.exists(p)]
LANES = (("sto1", "q 0.15"), ("sto2", "q 0.45"))
if __name__ == "__main__":
    LOG.clear(); OK.clear(); OUT = {}; J_ = []; ED = np.sqrt(np.array(MIDR)[1:] * np.array(MIDR)[:-1]); ED = np.r_[MIDR[0] ** 2 / ED[0], ED, MIDR[-1] ** 2 / ED[-1]]
    P("STO2, addendum A: the share of ordinary matter in place at the last touch, when only streams touch; line %.1f / %.1f km/s" % (LINE["canonical"], LINE["alt"]))
    for lane, nm in LANES:
        for f in FT:
            D = growths(lane, f)
            if not D: continue
            A = [last_touch(d, LINE[f], edges=ED) for d in D]; z = [last_touch(d, LINE[f], odds=0.)["f"] for d in D]; big = [last_touch(d, LINE[f], odds=1e3)["f"] for d in D]; two = [last_touch(d, LINE[f], odds=2.)["f"] for d in D]; half = [last_touch(d, LINE[f], odds=.5)["f"] for d in D]
            OK.append(abs(np.mean(z) - 1) < 1e-9 and np.mean(big) >= np.mean([a["f"] for a in A]) - np.mean([a["never"] for a in A]) - 1e-6); by = np.nanmean([a["by"] for a in A], 0)
            P("  %s %-9s %d growths: share %.3f (%s); never touched %.3f; mean time of the last touch %s billion years; twice the odds %.3f, half %.3f; odds x 1000 %.3f; no odds %.3f; by radius %s" % (nm, f, len(D), np.mean([a["f"] for a in A]), " ".join("%.2f" % a["f"] for a in A), np.mean([a["never"] for a in A]), " ".join("%.1f" % a["age"] for a in A), np.mean(two), np.mean(half), np.mean(big), np.mean(z), " ".join("%.0f kpc %.2f;" % x for x in zip(MIDR, by))))
            J_ += [(("jelly", 1., float(np.mean([a["f"] for a in A]))), f, "%s main" % nm), (("radius", 1., tuple(by)), f, "%s by radius" % nm), (("jelly", 1., float(np.mean(two))), f, "%s twice the odds" % nm)] if len(D) == 4 else []
    if A_[0] == "shares": sys.exit()
    J_ += [(("jelly", 1., 0.), f, "nothing given way") for f in FT]; comps(); RANK = ["ONE MILKY WAY DOES IT", "STRAINED", "FAILS"]
    with ProcessPoolExecutor(int(A_[1])) as ex: R_ = list(ex.map(jobr, J_))
    g = {(t, f): o for t, k, f, o in R_}
    for tag, k, f, o in R_: P("  %-26s %-9s given way %s  %s" % (tag, f, "%.3f" % k[2] if k[0] == "jelly" else "by radius", line(o)))
    for lane, nm in LANES:
        for f in FT:
            if (nm + " main", f) not in g: continue
            b0 = RANK.index(g["nothing given way", f]["word"]); w = lambda t: ["SETS IN TIME", "LATE", "TOO LATE"][min(2, max(0, RANK.index(g[t, f]["word"]) - b0))]; v = w(nm + " main"); fr = [t for t in (nm + " by radius", nm + " twice the odds") if w(t) != v]
            P("  WORD by the last touch, %s, %-9s %s%s; the fit: %s" % (nm, f, v, ", FRAGILE (%s)" % "; ".join("%s: %s" % (t, w(t)) for t in fr) if fr else "", g[nm + " main", f]["word"])); OUT["%s %s" % (nm, f)] = dict(word=v, fit=g[nm + " main", f]["word"], fragile=fr, chi2=float(g[nm + " main", f]["chi2"]))
    P("\nchecks: %d of %d pass" % (sum(OK), len(OK))); P("STO2 addendum A; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(os.path.join(ME, "sto2_last_touch.out"), "w").write("\n".join(LOG) + "\n"); json.dump(OUT, open(os.path.join(ME, "sto2_last_touch.json"), "w"), indent=0)
