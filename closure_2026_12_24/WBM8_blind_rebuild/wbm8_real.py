#!/usr/bin/env python3
"""WBM8 step 3: the real pairs, read once. First shapes (directions), then sizes (counts), then the registered gamma.
Usage: wbm8_real.py shapes | sizes | gamma. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, sys, time
sys.dont_write_bytecode = True
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.special import erf
import wbm8 as W
import wbm8_checks as C

HID = {"main": {}, "none": dict(f=0.0), "f373": dict(f=0.373), "slow": dict(f={"U": 0.14, "R": 0.25}, slow=True), "pre": dict(precut=True)}
J = W.OUT / "wbm8_fit.json"


def shape_fit(T, D, which="UR"):
    sets = [(D[x], D["c" + x]) for x in which]
    dat = [W.q_bins(s, (s[0]["dv"], s[1]["dv"])) for s in sets]
    return dat, W.fit_shape(dat, sets, [(T[x], T["c" + x]) for x in which])


def tab(name, size=None):
    f = W.OUT / f"tables_{name}.npz"
    if not f.exists():
        _, T = C.tables(11, **HID[name]); np.savez(f, **T)
    z = np.load(f); return {k: z[k] for k in z.files}


def shapes():
    D = {x: W.load(x) for x in ("U", "cU", "R", "cR")}; out = {}
    for name in HID:
        T = tab(name); dat, (c, V, chi, m) = shape_fit(T, D)
        out[name] = dict(c=c.tolist(), V=V.tolist(), chi=chi)
        print(name, "corners at 0.6, 2.5, 8, 20 kAU", c.round(2), "+-", np.sqrt(np.diag(V)).round(2), "chi2 %.1f for 12" % chi)
        if name == "main":
            for x, q, mm in zip("UR", dat, (m[:8], m[8:])):
                print("  mean q", x, q[:, 0].round(3), "+-", q[:, 1].round(3), "model", mm.round(3))
            for x in "UR":
                _, (c, V, chi, _) = shape_fit(T, D, x); out["only" + x] = dict(c=c.tolist(), V=V.tolist(), chi=chi)
                print("  from", x, "alone", c.round(2), "+-", np.sqrt(np.diag(V)).round(2), "chi2 %.1f for 4" % chi)
    J.write_text(json.dumps(out, indent=1))


def shifted_far():
    """far pairs of the finder's 30 shifted skies through the same cuts, per bin of separation"""
    f = W.OUT / "shifted_far.npz"
    if f.exists():
        return np.load(f)["n"]
    import wbm8_data as B
    z = np.load(B.SIDE / "stage_A.npz"); F = {k: z[k] for k in ("parallax", "parallax_error", "phot_g_mean_mag", "ruwe", "ipd_frac_multi_peak", "b")}
    star = ((np.abs(F["b"]) > 14.9) & (F["phot_g_mean_mag"] < 17) & (F["parallax"] / F["parallax_error"] >= 40) & (F["ruwe"] < 1.4) & (F["ipd_frac_multi_peak"] <= 2))
    n = np.zeros(12); files = sorted((B.W / "dr4cs1_shell" / "stage_E").glob("*.npz")); assert len(files) == 30, len(files)
    for g in files:
        e = np.load(g); a, b, th = e["a"], e["b"], e["th"]; m = star[a] & star[b] & (np.abs(F["b"][a]) > 15); a, b, th = a[m], b[m], th[m]
        p1, p2 = F["parallax"][a], F["parallax"][b]; d1, d2 = 1e3 / p1, 1e3 / p2; d = 0.5 * (d1 + d2)
        sd = np.hypot(1e3 * F["parallax_error"][a] / p1 ** 2, 1e3 * F["parallax_error"][b] / p2 ** 2)
        Mt = sum(W.P.mass_of_MG(F["phot_g_mean_mag"][k] - 5 * np.log10(d / 10)) for k in (a, b))
        ok = (d >= 250) & (d < 500) & (np.abs(d1 - d2) < np.minimum(4 * sd, 8)) & (Mt > 0.464) & (Mt < 4.31)
        n += np.histogram(th[ok] / p1[ok], W.SED)[0]
    np.savez(f, n=n / 30); return n / 30


def sizes():
    z = np.load(W.OUT / "pairs8.npz"); S = {k: z[k] for k in z.files if "|p|" not in k}
    fit = json.loads(J.read_text()); a5 = float(W.alpha_of(np.array([5.0]), np.array(fit["main"]["c"]))[0])
    cnt = W.Counts(a5); print("shape at 5 kAU: %.2f" % a5)
    sh = shifted_far(); print("far, shifted skies per bin", sh.round(1))
    R = {}; bad = {}
    for x in "UR":
        r, s = S[f"{x}|R"].copy(), S[f"{x}|s"]; r[r > 1] = 1; b = np.digitize(s, W.SED) - 1
        if x == "R":
            m = np.isfinite(r) & (s >= 15) & (s < 30)
            inb = [k for k in range(12) if W.SED[k] >= 14.9 and W.SED[k + 1] <= 30.1]
            q = np.isin(b, inb) & np.isfinite(r); c = r[q].sum() / sh[inb].sum(); print("scale of the shifted skies %.3f from bins" % c, inb)
            for k in range(12):
                m = ~np.isfinite(r) & (b == k)
                if m.any():
                    r[m] = min(c * sh[k] / (b == k).sum(), 1.0)
        R[x] = r
        h = np.bincount(b, minlength=12)[:12]; ch = np.bincount(b, r, 12)[:12]
        print(x, "pairs", h, "\n   chance share", (ch / h).round(3))
        # second way: parallaxes
        zz, zm = S[f"{x}|z"], S[f"{x}|zmax"]; use = zm > 1.5
        et = np.where(use, 1 - erf(1.5 / np.sqrt(2)) / erf(zm / np.sqrt(2)), 0); ec = np.where(use, 1 - 1.5 / zm, 0)
        far = (zz > 1.5) & use; b2 = lambda q: np.bincount(b[use], q[use].astype(float), 12)[:12]
        nn, ob, tt, cc = b2(np.ones(len(b))), b2(far), b2(et), b2(ec); lo = W.SED[1:] <= 3.6
        k0 = ob[lo].sum() / tt[lo].sum(); share = (ob - k0 * tt) / (cc - k0 * tt); e = np.sqrt(ob * (1 - ob / nn) + (tt * k0) ** 2 / ob[lo].sum()) / (cc - k0 * tt)
        rr = b2(r) / nn; d = (share - rr) / e
        bad[x] = [k for k in range(12) if W.SED[k + 1] <= 31 and abs(d[k]) > 2]
        print("   second way  ", share.round(3), "+-", e.round(3), "\n   distance", d.round(1), "bins below 30 kAU further than 2:", int((abs(d[W.SED[1:] <= 31]) > 2).sum()), " wide tail of errors factor %.3f" % k0)
    raw = lambda x, m: np.histogram(S[f"{x}|s"][m], W.SED)[0].astype(float)
    cha = lambda x, m: np.histogram(S[f"{x}|s"][m], W.SED, weights=np.minimum(R[x][m], 1))[0]
    res = {}
    for name, xs, sel in (("both", "UR", lambda x: R[x] < 9), ("near", "U", lambda x: R[x] < 9), ("far", "R", lambda x: R[x] < 9), ("G<15", "UR", lambda x: S[f"{x}|G"] < 15),
                          ("|b|>30", "UR", lambda x: S[f"{x}|b"] > 30), ("R<0.3", "UR", lambda x: R[x] < 0.3)):
        o = cnt.fit([raw(x, sel(x)) for x in xs], [cha(x, sel(x)) for x in xs], [(i, k) for i, x in enumerate(xs) for k in bad[x]]); res[name] = (o[0].tolist(), o[1].tolist())
        print(f"sizes {name:7s}", o[0].round(2), "+-", o[1].round(2), "chi2 %.1f for %d, chance pull %.1f" % (o[2], 12 * len(xs) + 1 - 4 - len(xs), o[3]))
    print("bins left out", bad)
    x = res["both"][0]; tr = [W.translate(al, y) for al, y in zip((1.30, 1.32, 1.17), x)]; fit["pubtr"] = tr
    print("published shapes 1.30 1.32 1.17 in this program's meaning", np.round(tr, 2), "; plain thermal 1.0 ->", round(W.translate(1.0, 1.6), 2))
    fit["sizes"] = res; J.write_text(json.dumps(fit, indent=1))


CASES = {
    "main": ("main", "meas", {}), "published shapes": ("pub", "meas", {}), "sizes a^-1.6 to 60": ("main", "1.6", {}), "published, a^-1.6": ("pub", "1.6", {}),
    "steeper sizes": ("main", "steep", {}), "published, steeper": ("pub", "steep", {}), "no hidden stars": ("none", "meas", HID["none"]),
    "hidden 0.373": ("f373", "meas", HID["f373"]), "slow hidden only": ("slow", "meas", HID["slow"]), "0.179 before cuts": ("pre", "meas", HID["pre"]),
    "shapes from other sample": ("other", "meas", {}),
    "shown: one shape 1.35": ("1.35", "meas", {}), "shown: published, no hidden": ("pub", "meas", HID["none"]),
    "shown: published at given s": ("pub", "meas", dict(efix=True)), "shown: published, hidden 0.373": ("pub", "meas", HID["f373"]),
    "shown: published, translated": ("pubtr", "meas", {}), "shown: published translated, no hidden": ("pubtr", "meas", HID["none"]),
    "shown: published, slow": ("pub", "meas", HID["slow"])}


def case(name):
    sh, sz, kw = CASES[name]; n = 64
    fit = json.loads(J.read_text()); x, e = [np.array(q) for q in fit["sizes"]["both"]]
    size = {"meas": lambda: W.Size(x, 200.0), "1.6": lambda: W.Size(), "steep": lambda: W.Size(x + e * np.array([0, 1, 1]), 200.0)}[sz]()
    D = {q: W.load(q) for q in "UR"}; mod = W.model_medians(); shape = W.alpha_of
    if sh in ("pub", "pubtr"):
        c = np.random.default_rng(3).normal([1.30, 1.32, 1.17] if sh == "pub" else fit["pubtr"], [0.05, 0.07, 0.15], (n, 3)); cc = {"U": c, "R": c}; shape = W.alpha_pub
    elif sh == "1.35":
        cc = {q: np.full((n, 4), 1.35) for q in "UR"}
    elif sh == "other":
        cc = {q: W.draw_corners(fit["only" + o]["c"], fit["only" + o]["V"], n, 3) for q, o in (("U", "R"), ("R", "U"))}
    else:
        c = W.draw_corners(fit[sh]["c"], fit[sh]["V"], n, 3); cc = {"U": c, "R": c}
    return name, W.skies(D, cc, size, mod, n, 1 + list(CASES).index(name), shape=shape, **kw)


def line(tag, r):
    s = " | ".join(f"{f}: zN {q['zN']:+.2f} zB {q['zB']:+.2f} share {q['share']:.2f} +- {q['err']:.2f} (stat {q['stat']:.2f}) apart {q['sep']:.1f}" for f, q in r.items())
    print(f"{tag:32s} {W.word(r):18s} {s}", flush=True)


def gam():
    t0 = time.time(); mod = W.model_medians(); D = {q: W.load(q) for q in "UR"}
    with ProcessPoolExecutor(1) as ex:
        G = dict(ex.map(case, list(CASES)))
    np.savez(W.OUT / "skies.npz", **{f"{n}|{x}|{g}|{f}": v for n, a in G.items() for x, b in a.items() for g, c in b.items() for f, v in c.items()})
    print("skies after %.0f s" % (time.time() - t0), flush=True)
    vc0 = {q: np.hypot(*D[q]["raw"].T) / D[q]["vc"] for q in D}
    Gr = {f: {q: W.gamma(D[q]["gN"], np.hypot(*D[q]["dv"].T) / D[q]["vc"], f, mod, range(32)) for q in D} for f in W.A0}
    for f in Gr:
        print("real", f, {q: (round(v[0], 4), "kappa %.3f" % v[1]) for q, v in Gr[f].items()}, "motions as the builder made them", {q: round(W.gamma(D[q]["gN"], vc0[q], f, mod, range(32))[0], 4) for q in D})
    V = {f: {q: v[0] for q, v in Gr[f].items()} for f in Gr}
    rd = lambda n, **k: {f: W.read(V[f], G[n], f, **k) for f in W.A0}
    for n in CASES:
        r = rd(n); line(n, r)
        if n in ("main", "published shapes", "shown: published, translated", "no hidden stars", "hidden 0.373", "slow hidden only"):
            for f in r:
                print("      skies", f, {q: "N %.4f law %.4f scatter %.4f" % v for q, v in r[f]["sky"].items()})
            line("      near", rd(n, which=("U",))); line("      far", rd(n, which=("R",)))
    line("systematic errors doubled", rd("main", sysf=2.0)); line("boosted sky lowered 0.028", rd("main", lower=0.028))
    print("seconds %.0f" % (time.time() - t0))


if __name__ == "__main__":
    {"shapes": shapes, "sizes": sizes, "gamma": gam}[sys.argv[1]]()
