"""WBM28, second program, step 3: the one reading. The locked speed differences are opened here and nowhere else in this program.
argv: go PART      PART = main (phi, T, C2, C3) | rows1 | rows2 | shuffle (C4)        -> _external_data/wbm28_second/read_PART.json
      rehearse PART SEED PHI   the same on made-up speeds (nothing locked is opened)
      word [TAG]   collects the parts, puts the errors together, gives the word by the rules' section 6
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from fit2 import *
A = sys.argv[1:]; t0 = time.time(); S = table(); s = np.hypot(S["radial_velocity_error1"], S["radial_velocity_error2"]); solved = S["nss"]; base = ~solved & (s < 1)
STAR = ("weights in three zones", "row heavy, its own odds", "both stars quiet", "wings of the error (Student 5)", "none inside the census's edge", "rounder wide orbits", "joint error under 0.7", "joint error under 2")


def show(nm, r, k=""): print("%-44s n %5d  %s %.2f +- %.2f (%.2f to %.2f) over 0: %.1f, under best at 1: %.1f | scale %.3f scatter %.2f unrelated %.4f inner %.2f%s | %.0f s" % (nm, r["n"], k, r["v"], r["e"], r["lo"], r["hi"], r["d0"], r["d1"], *r["p"][:3], np.exp(r["p"][3]), " others %.2f" % r["p"][4] if len(r["p"]) > 4 else "", time.time() - t0), flush=True)


def left(F, tab_):
    """share of tight ones left that a fitted T stands for: piecewise straight line through A1's rows 0.10, 0.25, 0.40 (and 0 at none), carried on beyond"""
    q = json.load(open(EXT / "tight.json")); x = np.array([0, q["few"], q["main"], q["many"]]); y = np.array([0, .10, .25, .40]); f = lambda n: float(np.interp(n, x, y) if n <= x[-1] else y[-1] + (n - x[-1]) * (y[-1] - y[-2]) / (x[-1] - x[-2])); return f, x


def both(nm, S, tb, use, dv, out, T=True, **kw):
    F = Fit(S, tb, use, **kw).give(dv[use]); r = F.run("phi"); show(nm, r, "phi"); out[nm] = dict(phi=r)
    if T: q = Fit(S, tb, use, **kw).give(dv[use]).run("T"); show(nm, q, "T  "); out[nm]["T"] = q
    return F


def part_main(dv, out):
    tb = load_tab("main"); F = both("main", S, tb, base, dv, out); both("each pair for itself (not boxes)", S, tb, base, dv, out, pairwise=True); r = out["main"]["phi"]; print("line shifts by colour", F.c[:4].round(3), "by brightness", F.c[4:].round(3), "+-", F.ce.round(3)); out["shifts"] = F.c.tolist()
    P = F.chance(np.array(r["p"]), F.ft, F.ff); see = np.bincount(F.b, minlength=NB); print("bins from", TE.tolist(), "\n  seen    ", see.tolist(), "\n  foretold", P.sum(0).round(1).tolist()); P1 = F.chance(np.array(F.best(0., np.array(r["p"]), "phi")[1]), 0, 0); print("  with none", P1.sum(0).round(1).tolist()); out["hist"] = [see.tolist(), P.sum(0).tolist(), P1.sum(0).tolist()]
    L2 = lib(2); W2 = weights(S, L2); c = lambda D: {k: v[base] for k, v in D.items()}; Sb, L2, W2 = c(S), c(L2), c(W2); sb = s[base]; p = r["p"]; f = lambda x: [(np.abs(x) > 3 * sb).sum(), (np.abs(x) > 5 * sb).sum(), np.diff(np.percentile(x / sb, (16, 84)))[0] / 2, np.diff(np.percentile(x, (16, 84)))[0] / 2]; Q = []
    for i in range(24): g = np.random.default_rng([28, 9, i]); d = make_sky(Sb, sb, W2, L2, g, r["v"], r["v"], np.exp(p[3]), p[0], p[1], p[2], F.c); Q.append(f(d - F.X @ line_shift(F.X, d, sb, Sb["vc"])[0]))
    Q = np.array(Q, float); m, e = Q.mean(0), Q.std(0, ddof=1); x = f(dv[base] - F.X @ F.c); z = [(x[j] - m[j]) / m[j] ** .5 for j in (0, 1)]; w = [x[j] / m[j] - 1 for j in (2, 3)]; ok = abs(z[0]) < 3 and abs(z[1]) < 3 and abs(w[0]) < .05
    print("C2: over 3 joint errors %d, foretold %.1f (%.1f errors); over 5: %d, %.1f (%.1f); middle 68 per cent, scaled %.3f, %.3f (%+.1f per cent), in km/s %.3f, %.3f (%+.1f per cent) -> %s" % (x[0], m[0], z[0], x[1], m[1], z[1], x[2], m[2], 100 * w[0], x[3], m[3], 100 * w[1], "met" if ok else "FAILED")); out["C2"] = dict(ok=bool(ok), seen=[float(y) for y in x], made=m.tolist(), z=z, w=w)
    g = S["grvs1"] + S["grvs2"]; ok = True
    for nm, x in (("distance", S["d"]), ("brightness", g)):
        h = np.median(x[base]); a, b = (Fit(S, tb, base & k).give(dv[base & k]).run("phi") for k in (x < h, x >= h)); d = abs(a["v"] - b["v"]) / np.hypot(a["e"], b["e"]); show("C3 lower half by " + nm, a, "phi"); show("C3 upper half by " + nm, b, "phi"); print("   apart by %.1f errors -> %s" % (d, "met" if d < 2.5 else "FAILED")); ok &= d < 2.5; out["C3 " + nm] = dict(a=a, b=b, apart=float(d))
    out["C3"] = bool(ok)


def part_rows1(dv, out):
    tb = load_tab("main"); mx = np.maximum(S["ruwe1"], S["ruwe2"]); quiet = (S["radial_velocity_error1"] < 1.3 * S["e01"]) & (S["radial_velocity_error2"] < 1.3 * S["e02"])
    for nm, use, kw in ((STAR[2], base & quiet, {}), (STAR[4], base, dict(inner=False)), (STAR[6], base & (s < .7), {}), (STAR[7], ~solved & (s < 2), {}), ("only pairs over 1 thousand au", base & (S["sep"] > 1), {}), ("10 arcsec or more apart", base & (S["th"] >= 10), {}), ("both brighter than 11 in the velocity band", base & (S["grvs1"] < 11) & (S["grvs2"] < 11), {}), ("RUWE under 1.05", base & (mx < 1.05), {}), ("old lists alone", base & S["old"], {}), ("pairs outside the old lists", base & ~S["old"], {}), ("solved doubles put back", s < 1, {})): both(nm, S, tb, use, dv, out, **kw)


def part_rows2(dv, out):
    for nm, c in ((STAR[0], "zone"), (STAR[1], "heavy"), (STAR[3], "student"), (STAR[5], "round"), ("companions weighted by the RUWE they give", "ruwe"), ("mine: companions weighed by the speed error", "error"), ("mine: A1's mass scale in the wide orbits", "scaled")): both(nm, S, load_tab(c), base, dv, out)
    tb = load_tab("main"); both("mine: A1's odds on the alt footing", S, tb, base, dv, out, odds=weights(S, lib(1), foot="alt"))
    tz = dict(tb); tz["T"] = tb["T"].copy(); k = tb["OT"] + tb["OF"]; tot = np.maximum(k + tb["OI"], 1e-12)[:, None, None]; both("mine: the inner ones counted with phi", S, dict(T=np.stack([tb["T"][0], tb["T"][1], (tb["T"][2] * tb["OF"][:, None, None] + tb["T"][3] * tb["OI"][:, None, None]) / np.maximum(tb["OF"] + tb["OI"], 1e-12)[:, None, None], tb["T"][3]]), OT=tb["OT"], OF=tb["OF"] + tb["OI"], OI=tb["OI"]), base, dv, out, T=False, inner=False)


def part_shuffle(dv, out):
    tb = load_tab("main"); ref = Fit(S, tb, base, pairwise=True).give(dv[base]).run("phi"); k = np.flatnonzero(base); c = np.digitize(s[k], np.quantile(s[k], np.arange(1, 20) / 20)); out["C4"] = []
    for i in range(10):
        g = np.random.default_rng([28, 11, i]); o = {n: tb[n].copy() for n in ("OT", "OF", "OI")}
        for j in range(20):
            a = k[c == j]; b = g.permutation(a)
            for n in ("OT", "OF"): o[n][a] = tb[n][b]
        r = Fit(S, tb, base, odds=o).give(dv[base]).run("phi"); q = Fit(S, tb, base, odds=o, pairwise=True).give(dv[base]).run("phi"); show("C4 shuffle %d" % i, r, "phi"); print("    pair by pair: %.2f +- %.2f, over 0 %.1f; best ln L %+.1f against A1's own" % (q["v"], q["e"], q["d0"], q["lm"] - ref["lm"])); out["C4"].append(dict(box=r, pair=q, gain=q["lm"] - ref["lm"]))


def verdict(v, e, d0):
    return "THEY PUSH ALONG THE LINE OF SIGHT TOO" if d0 >= 4.5 and abs(v - 1) < 2 * e else "THERE ARE FEWER" if (1 - v) >= 3 * e else "THERE ARE MORE" if (v - 1) >= 3 * e else "CANNOT TELL"


def word(tag):
    R = {}; [R.update(json.load(open(f))) for f in sorted(EXT.glob("%s_*.json" % tag))]; tb = load_tab("main"); o = {k: tb[k][base] for k in ("OT", "OF")}; f, x = left(None, None); N = lambda t, ff: float((t * o["OT"] / (1 + t * o["OT"] + ff * o["OF"])).mean())
    for w in ("phi", "T"):
        m = R["main"][w]; v = [m["v"]] + [R[k][w]["v"] for k in STAR if k in R]; sy = (max(v) - min(v)) / 2; e = float(np.hypot(m["e"], sy)); print("%s = %.2f +- %.2f (fit %.2f, half the range of the rows with a star %.2f: %.2f to %.2f); ln L over zero %.1f" % (w, m["v"], e, m["e"], sy, min(v), max(v), m["d0"]))
        if w == "phi": syp = sy; W = verdict(m["v"], e, m["d0"]); print("WORD:", W, "| checks C2", R["C2"]["ok"], "C3", R["C3"])
        else:
            for t in (m["v"], max(m["v"] - e, 0), m["v"] + e, 1., 2.5): print("   T %.2f: %.4f of the pairs have a tight one -> share left %.2f" % (t, N(t, m["p"][4] if t != 1 else 1.), f(N(t, m["p"][4] if t != 1 else 1.))))
            print("   A1's rows: share left 0, 0.10, 0.25, 0.40 have", x.round(4).tolist())
    for k, r in R.items():
        if not (isinstance(r, dict) and "phi" in r): continue
        a = r["phi"]; e2 = float(np.hypot(a["e"], syp)); print("  %-1s %-44s n %5d phi %5.2f +- %.2f  over 0 %4.1f | T %s | alone it would say: %s" % ("*" if k in STAR else "", k, a["n"], a["v"], a["e"], a["d0"], "%.2f +- %.2f" % (r["T"]["v"], r["T"]["e"]) if "T" in r else "-", verdict(a["v"], e2, a["d0"])))
    if "C4" in R: print("C4 shuffled: boxes", np.round([r["box"]["v"] for r in R["C4"]], 2).tolist(), "pair by pair", np.round([r["pair"]["v"] for r in R["C4"]], 2).tolist(), "ln L against A1's own odds", np.round([r["gain"] for r in R["C4"]], 1).tolist())


if __name__ == "__main__":
    PART = dict(main=part_main, rows1=part_rows1, rows2=part_rows2, shuffle=part_shuffle)
    if A[0] == "word": word(A[1] if len(A) > 1 else "read"); sys.exit()
    if A[0] == "rehearse": L2 = lib(2); W2 = weights(S, L2); dv = make_sky(S, s, W2, L2, np.random.default_rng([28, 13, int(A[2])]), float(A[3]), float(A[3]), c=PLANT); tag = "rehearsal"
    if A[0] == "go":
        z = np.load(REPO / "_external_data" / "wbm28" / "locked_dv.npz"); assert (z["source_id1"] == S["source_id1"]).all() and (z["source_id2"] == S["source_id2"]).all(); dv = z["dv"]; assert np.isfinite(dv).all(); tag = "read"
    out = {}; PART[A[1]](dv, out); json.dump(out, open(EXT / ("%s_%s.json" % (tag, A[1])), "w"))
