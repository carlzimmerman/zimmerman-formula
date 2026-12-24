#!/usr/bin/env python3
"""WBM11 parts A and B.   python3 -B wbm11.py check|A|speeds|B      (check: made-up pairs and the speeds only; A: the one reading of the directions, after the rules are committed)"""
import json, sys
from wbm11_need import *
WHAT = sys.argv[1] if __name__ == "__main__" else ""; ERR0 = 1.17                      # (1.08)^2, WBM7's own measure from the parallaxes of close pairs


def vector(l, S):
    """relative motion of the two stars on the sky, east and north, as vectors in space minus the part the pair's common motion gives two directions (WBM2's rule)"""
    q = {k + n: S["%s|%s%s" % (l, k, n)] for k in ("ra", "dec", "pmra", "pmdec", "radial_velocity", "radial_velocity_error") for n in "12"}; Z = np.load(os.path.join(EXT, "wbm7/pairs7.npz" if l[-1] == "N" else "wbm_shared/pairs.npz")); D = Z[l + "_main|d_pc"]
    r1, E1, N1 = frame(q["ra1"], q["dec1"]); r2, E2, N2 = frame(q["ra2"], q["dec2"]); rm = r1 + r2; rm /= np.linalg.norm(rm, axis=1)[:, None]; dot = lambda a, b: (a * b).sum(1)[:, None]; m1 = q["pmra1"][:, None] * E1 + q["pmdec1"][:, None] * N1; m2 = q["pmra2"][:, None] * E2 + q["pmdec2"][:, None] * N2
    ok = {n: np.isfinite(q["radial_velocity" + n]) & np.isfinite(q["radial_velocity_error" + n]) for n in "12"}; w = {n: np.where(ok[n], np.nan_to_num(q["radial_velocity_error" + n], nan=1.) ** -2., 0) for n in "12"}; t = w["1"] + w["2"]; rv = np.where(t > 0, sum(np.nan_to_num(q["radial_velocity" + n]) * w[n] for n in "12") / np.maximum(t, 1e-30), 0)
    m = (m1 + m2) / 2; V = m - dot(m, rm) * rm + (rv / (K_ * D / 1000))[:, None] * rm; d = m2 - m1 - ((V - dot(V, r2) * r2) - (V - dot(V, r1) * r1)); d -= dot(d, rm) * rm; E = np.stack([-rm[:, 1], rm[:, 0], 0 * D], 1); E /= np.linalg.norm(E, axis=1)[:, None]; return (d * E).sum(1), (d * np.cross(rm, E)).sum(1)


def orbit_part(t, s, q):
    """the share of T that orbits lying along or across the pair would make if the ellipse is lined up with the pair by chance; q: mean cos 2(motion against the line between the stars) of the list"""
    p = t.p; return float((t.w(s) * q * np.cos(2 * (np.pi / 2 - p["pa"] - p["axis"]))).sum() / t.nrm)


def directions(l, S, pool, keep=None, seed=1, sky=40):
    p = load(l, S); e, n = vector(l, S); m = p["strong"] if keep is None else p["strong"] & keep(p); v = np.hypot(e, n) * p["u"]; assert np.max(abs(v / (p["v"] / p["vc"]) - 1)) < 1e-3, np.max(abs(v / (p["v"] / p["vc"]) - 1)); p = cutout(p, m); s = v[m]; f = np.arctan2(n, e)[m] - p["axis"]; qm = float(np.cos(2 * (np.arctan2(n, e)[m] - np.pi / 2 + p["pa"])).mean()); t = Test(p, pool, seed); o = orbit_part(t, s, qm); T = t.T(s, f); g = np.random.default_rng(seed + 50)
    x = [t.k2(t.T(*make(p, max(k, 0) ** .5, pool, g))) for k in (t.k2(T - o),) for _ in range(sky)]; h = np.random.default_rng(seed + 51).exponential(size=(200, len(s))); b = [t.k2(t.T(s, f, w / w.mean()) - o) for w in h]; z = float((t.w(s) * np.sin(2 * f)).sum() / np.sqrt((t.w(s) ** 2).sum() / 2)); return dict(k2=t.k2(T - o), err=max(float(np.std(x, ddof=1)), float(np.std(b, ddof=1))), sky=float(np.std(x, ddof=1)), boot=float(np.std(b, ddof=1)), across=z, orbit=t.k2(T) - t.k2(T - o), pairs=len(s))


def put(rows): w = np.array([r["err"] for r in rows]) ** -2.; k = np.array([r["k2"] for r in rows]); m = (w * k).sum() / w.sum(); return float(m), float(w.sum() ** -.5), float((w * (k - m) ** 2).sum())


def need(which, ls=("N", "cN"), keep=None, n=10, planted=None):
    """k^2 the real speeds ask for, with its error from made-up pairs of that k"""
    N = Need(ls, which, n); g = np.random.default_rng(3); D, E = {}, {}
    for l in ls: p = N.P[l]; s = p["v"] / p["vc"]; D[l] = N.mid(l, s); E[l] = N.errors(l, s, g)
    k2, c, d, L = N.fit(D, E); x = [N.fit({l: N.mid(l, N.draw(l, k2 ** .5, g)) for l in ls}, E)[0] for _ in range(12)]; return dict(k2=float(k2), err=float(np.std(x, ddof=1)), back=float(np.mean(x)), chi2=float(c), dof=d, level=L, steps={l: (D[l] - N.Y[l][0]).round(3).tolist() for l in ls})


def a_word(kd, ed, ks, es):
    d = kd - ks; e = np.hypot(ed, es)
    if kd >= ERR0 + 2.5 * ed and abs(d) < 2 * e: return "ERRORS TOO SMALL"
    if d <= -2.5 * e and abs(kd - ERR0) < 2 * ed: return "NOT THE ERRORS"
    return "CANNOT TELL"


if WHAT == "check":
    S = np.load(os.path.join(OUT, "stars.npz")); pool = real_pool(); o = {}
    for l in ("N", "cN"):                                                                  # the vectors give back the stored speeds; no direction is printed
        p = load(l, S); e, n = vector(l, S); print(NAME[l], "largest difference of the speed from the stored one: %.1e" % np.max(abs(np.hypot(e, n) * p["u"] / (p["v"] / p["vc"]) - 1)))
    for l in ("U", "R", "cU", "cR"):
        p = load(l, S); e, n = vector(l, S); print(NAME[l], "largest difference of the speed from the stored one: %.1e" % np.max(abs(np.hypot(e, n) * p["u"] / (p["v"] / p["vc"]) - 1)))
elif WHAT == "speeds":
    J = {w: need(w) for w in sys.argv[2:]}
    for w, r in J.items(): print("%-8s k^2 from speeds %.2f +- %.2f (planted at that value it comes back as %.2f)  chi2 %.1f for %d  levels over made-up pairs %s  steps %s" % (w, r["k2"], r["err"], r["back"], r["chi2"], r["dof"], r["level"], r["steps"]), flush=True); json.dump(r, open(os.path.join(HERE, "wbm11_speeds_%s.json" % w), "w"))
elif WHAT == "A":
    S = np.load(os.path.join(OUT, "stars.npz")); pool = real_pool(); sl = track(); red = lambda p: np.maximum(*(p["st"]["bp_rp" + n] - sl(p["st"]["phot_g_mean_mag" + n] - 5 * np.log10(p["d"] / 10)) for n in "12")) < .05; ru = lambda p: np.fmax(p["st"]["ruwe1"], p["st"]["ruwe2"]) < 1.05
    newton = np.load(os.path.join(EXT, "wbm5/sky_main.npz"))["cU|N"][:64].astype(float)[:, load("cU", S)["ratio"] < .01].ravel(); sp = {w: json.load(open(os.path.join(HERE, "wbm11_speeds_%s.json" % w))) for w in ("central", "none")}; ks, es = sp["central"]["k2"], sp["central"]["err"]; J = {}
    ROWS = {"main": (pool, None), "no red star": (pool, red), "both RUWE below 1.05": (pool, ru), "error above 7 per cent of the orbital speed": (pool, lambda p: p["ratio"] > .07), "within 1.4 times circular": (pool, "slow"), "Newton's speeds": (newton, None)}
    for nm, (pl, k) in ROWS.items():
        q = {l: directions(l, S, pl, (lambda p: p["v"] / p["vc"] < 1.4) if k == "slow" else k) for l in ("N", "cN")}; m, e, c = put(q.values()); J[nm] = dict(k2=m, err=e, chi2=c, lists=q, word=a_word(m, e, ks, es)); print("%-46s k^2 = %.2f +- %.2f  %s" % (nm, m, e, J[nm]["word"]), {l: "%.2f +- %.2f (sky %.2f, resampled %.2f, across %+.1f, orbit part %+.2f, pairs %d)" % tuple(r[a] for a in ("k2", "err", "sky", "boot", "across", "orbit", "pairs")) for l, r in q.items()}, flush=True)
    for l in ("N", "cN"): r = J["main"]["lists"][l]; J[NAME[l]] = a_word(r["k2"], r["err"], ks, es); print(NAME[l], "alone:", J[NAME[l]])
    J["speeds"] = sp; json.dump(J, open(os.path.join(HERE, "wbm11_A.json"), "w"), indent=1)
    print("PART A:", J["main"]["word"], "  speeds ask for %.2f +- %.2f (no hidden stars: %.2f +- %.2f)" % (ks, es, sp["none"]["k2"], sp["none"]["err"]))
elif WHAT == "B":
    S = np.load(os.path.join(OUT, "stars.npz")); pool = clean_pool(); sl = track(); out = {}; k2 = float(sys.argv[2]); Z = np.load(os.path.join(EXT, "wbm5/sky_nohidden.npz"))
    for l in LISTS:
        p = load(l, S); p = cutout(p, p["strong"]); c = np.concatenate([p["st"]["ruwe" + n] for n in "12"]); cores = np.minimum(c[np.isfinite(c)], 1.05); g = np.random.default_rng(23); x = np.log(p["v"] / p["vc"]); md = lambda o: np.log(np.nanmedian(np.concatenate([q["s"] for q in o]))); r = np.maximum(*(p["st"]["bp_rp" + n] - sl(p["st"]["phot_g_mean_mag" + n] - 5 * np.log10(p["d"] / 10)) for n in "12"))
        no = md([make_slip(p, k2 ** .5, pool, g, RC1.pop_of("C"), sl, cores, False) for _ in range(8)]); y = {w: [make_slip(p, k2 ** .5, pool, g, RC1.pop_of(POP[w]), sl, cores) for _ in range(6)] for w in ("central", "more", "fewer")}; e = .8 / len(x) ** .5; eng = "" if l[-1] == "N" else "  WBM5's own skies differ from the made-up pairs by %+.3f" % (np.log(np.median(Z[l + "|N"].astype(float)[:, load(l, S)["strong"]])) - md([make_slip(p, 1., pool, g, RC1.pop_of("C"), sl, cores, False) for _ in range(8)]))
        out[l] = dict(real=float(np.median(x) - no), err=float(e), **{w: float(md(o) - no) for w, o in y.items()}, not_red=[float(np.median(x[r < .05]) - no), float(np.log(np.nanmedian(np.concatenate([o["s"][o["red"] < .05] for o in y["central"]]))) - no)], red=[float(np.median(x[r >= .05]) - no), float(np.log(np.nanmedian(np.concatenate([o["s"][o["red"] >= .05] for o in y["central"]]))) - no)])
        q = out[l]; print("%-15s real over no hidden stars %+.3f +- %.3f   predicted %+.3f (fewer %+.3f, more %+.3f)   not red: real %+.3f, predicted %+.3f   red: %+.3f, %+.3f%s" % (NAME[l], q["real"], q["err"], q["central"], q["fewer"], q["more"], *q["not_red"], *q["red"], eng), flush=True)
    d = np.array([q["real"] - q["central"] for q in out.values()]); w = "HIDDEN STARS MAKE THE LEVEL" if abs(d.mean()) < .02 and abs(d).max() < .04 else "THEY MAKE PART OF IT" if all(.5 < q["central"] / q["real"] < 1.5 for q in out.values()) else "NOT AS PREDICTED"; print("PART B:", w, "  real minus predicted", d.round(3), "mean %.3f" % d.mean()); json.dump(dict(lists=out, word=w), open(os.path.join(HERE, "wbm11_B.json"), "w"), indent=1)
