"""LWT1, second program: attacks thought of AFTER the edge-on slope was read.  None of them can change the sealed word.
python3 -B lwt1b_after.py E|O|L canonical|alt
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json
sys.dont_write_bytecode = True
import lwt1b_lib as B, lwt1b as M
import numpy as np

L10 = B.L10; SEALED = B.slope


def mslope(y, x, mb, how):
    """the same free level in mass; how: a number is Huber's bend in robust sigmas, 'median' least absolute, 'plain' least squares, 'biweight' the sealed one"""
    if how == "biweight": return SEALED(y, x, mb)
    k = np.isfinite(y) & (mb >= 9) & (mb < 11.5)
    X = np.concatenate([x[k][:, None], B.hats(mb[k])], 1); Y = y[k]; w = np.ones(len(Y))
    for _ in range(1 if how == "plain" else 60):
        q = np.linalg.solve((X.T * w) @ X + 1e-6 * np.eye(X.shape[1]), (X.T * w) @ Y); r = Y - X @ q; s = 1.4826 * np.median(abs(r)) + 1e-9
        w = 1 / np.maximum(abs(r), 0.05 * s) if how == "median" else np.minimum(1, (how if how != "plain" else 1e9) * s / np.maximum(abs(r), 1e-9))
    return float(q[0])


def layon(t, F, how, reps=3, es=0.12):
    old = B.slope
    B.slope = lambda y, x, mb, w0=None: mslope(y, x, mb, how)
    try: return B.undone(t, t["lw"], F, reps=reps, es=es)
    finally: B.slope = old


def bayes(t, F, how, e=0.12):
    """the other way with mass errors: move each listed mass to its likely true value by the crowding of the listed ones (GSH1's way), with my built widths"""
    a, b = B._dens(t["ms"], t["mg"]); f = 0; h, w = np.polynomial.hermite_e.hermegauss(5)
    for z, q in zip(h, w): f = f + q / w.sum() * np.einsum("in,jn,ijn->n", B.lagr(B.DS, np.clip(e * e * a + e * z, -.5, .5)), B.lagr(B.DG, np.clip(t["eg"] ** 2 * b, -.3, .3)), F)
    return mslope(t["lw"] - f, B.share(t["ms"], t["mg"]), B.tot(t["ms"], t["mg"]), how)


def main():
    g, ft = sys.argv[1], sys.argv[2]
    a0 = B.A0[ft]; S = B.Out(); R = {}; T = B.table()
    c = T["gr"] - 0.6
    T["w1_flat"] = T["w1"] - 0.405 * np.clip(c, -.9, 1)                     # W1 light with no colour term, as near-infrared light of one kind of star should have
    T["w1_flat"] = T["w1_flat"] + np.nanmedian(T["msS"] - T["w1_flat"])
    T["r_plus"] = T["msS"] + 0.3 * np.clip(c, -.9, 1)                       # star mass per 3.6 micron light rising by 0.3 dex per magnitude of g - r
    sky = M.sky(T, "law", B.A0[ft], np.random.default_rng(77))
    say = lambda k, v, s: (R.__setitem__(k, v), S(s))
    odd = dict(sky); rng = np.random.default_rng(5); xo = B.share(sky["msS"], sky["mg"]); hit = rng.uniform(size=len(xo)) < np.where(xo < -0.25, 0.13, 0.045)
    odd["W"] = np.where(hit, sky["W"] * 10 ** -rng.uniform(0.15, 0.6, len(xo)), sky["W"])      # as many far too narrow discs as the real edge-on set has
    for lab, Q in (("made-up, law exact", sky), ("the same, narrow strays", odd), ("real", T)):
        t = B.pick(B.put(Q), g); F = B.grid(t, a0=a0); y = t["lw"] - F[2, 1]; x, mb = B.share(t["ms"], t["mg"]), B.tot(t["ms"], t["mg"])
        for how in ("biweight", "median", 1.5, "plain"):
            v = [mslope(y, x, mb, how), layon(t, F, how), bayes(t, F, how)]
            say(f"{lab}|{how}", v, f"[{g} {ft}] {lab:24s} slope by {str(how):9s}: errors not undone {v[0]:+.4f}, undone by laying on {v[1]:+.4f}, by crowding {v[2]:+.4f}")
        k = (mb >= 9) & (mb < 11.5); H = B.hats(mb[k]); _, sc, q = B.slope(y, x, mb, more=True); r = y[k] - H @ q[1:]; th = np.percentile(x[k], np.arange(0, 101, 20)); fif = [(x[k] >= a) & (x[k] <= b) for a, b in zip(th[:-1], th[1:])]
        bad = abs(r - q[0] * x[k]) > 4 * sc
        o = dict(share=[float(np.median(x[k][f])) for f in fif], miss=[float(np.median(r[f])) for f in fif], low=[float((bad & (r < 0))[f].mean()) for f in fif], high=[float((bad & (r > 0))[f].mean()) for f in fif], n=int(k.sum()), scatter=sc)
        say(f"{lab}|fifths", o, f"    n {k.sum()}, scatter {sc:.4f}; fifths of gas share " + " ".join(f"{a:+.2f}" for a in o["share"]) + "; middle miss " + " ".join(f"{a:+.3f}" for a in o["miss"]) + "; share of discs more than 4 scatters too narrow " + " ".join(f"{a:.3f}" for a in o["low"]) + ", too wide " + " ".join(f"{a:.3f}" for a in o["high"]))
    S("    star masses, real discs: slope with errors undone, scatter of the widths about the law (smaller: that star mass follows the turning better), record's way")
    for ms in ("msS", "z", "w1", "w1_flat", "r_plus"):
        t = B.pick(B.put(T, ms=ms), g); F = B.grid(t, a0=a0); y = t["lw"] - F[2, 1]; x, mb = B.share(t["ms"], t["mg"]), B.tot(t["ms"], t["mg"]); raw, sc, _ = B.slope(y, x, mb, more=True); b = layon(t, F, "biweight"); h = layon(t, F, 1.5); u = B.pick(B.put(T, ms=ms, level=()), g); rec = B.record(u, a0)
        o = dict(built=b, huber=h, scatter=sc, record=rec, lean=B.slope(t["ms"] - t["msS"], x, mb), extra=float(1.4826 * np.nanmedian(abs(t["ms"] - t["msS"] - np.nanmedian(t["ms"] - t["msS"])))))
        say("stars|" + ms, o, f"    {ms:8s}: lines built {b:+.4f} (Huber {h:+.4f}), scatter {sc:.4f}, record's way {rec:+.4f}; against r-band masses: own spread {o['extra']:.3f}, lean on gas share {o['lean']:+.3f}")
    t = B.pick(B.put(T), g); F = B.grid(t, a0=a0); Z = np.zeros_like(F); x, mb = B.share(t["ms"], t["mg"]), B.tot(t["ms"], t["mg"]); y = t["lw"] - L10(2 * t["sini"])
    o = dict(seen_raw=mslope(y, x, mb, "biweight"), asked_raw=mslope(F[2, 1] - L10(2 * t["sini"]), x, mb, "biweight"), seen=B.undone(t, y, Z, reps=3), moster=B.undone(t, t["lw"], B.grid(t, model="moster"), reps=3), count=B.undone(t, t["lw"], B.grid(t, model="count"), reps=3))
    say("fall", o, f"    fall of width over 2 sin tilt per tenfold gas over stars: as listed, seen {o['seen_raw']:+.4f}, the law {o['asked_raw']:+.4f}; errors undone, seen {o['seen']:+.4f}; left over against halos by star mass {o['moster']:+.4f}, halos by all ordinary mass {o['count']:+.4f}")
    S("    star scale moved as a whole: middle of log width seen less built, slope with errors undone, scatter")
    t = B.pick(B.put(T), g)
    for sc_ in (0.0, 0.1, 0.2, 0.3):
        F = B.grid(t, a0=a0, s=sc_); y = t["lw"] - F[2, 1]; k = (mb >= 9) & (mb < 11.5); _, sc, _ = B.slope(y, x, mb, more=True); o = dict(level=float(np.median(y[k])), built=layon(t, F, "biweight"), huber=layon(t, F, 1.5), scatter=sc)
        say(f"scale|{sc_}", o, f"    +{sc_:.1f} dex: level {o['level']:+.3f}, slope {o['built']:+.4f} (Huber {o['huber']:+.4f}), scatter {sc:.4f}")
    S("    W1 star masses put on the level of the r-band ones, with a colour term of so many dex per magnitude of g - r")
    for cc in (0.0, 0.2, 0.4, 0.6):
        T["tmp"] = T["w1"] + (cc - 0.405) * np.clip(c, -.9, 1); T["tmp"] = T["tmp"] + np.nanmedian(T["msS"] - T["tmp"]); t = B.pick(B.put(T, ms="tmp"), g); F = B.grid(t, a0=a0); y = t["lw"] - F[2, 1]; _, sc, _ = B.slope(y, B.share(t["ms"], t["mg"]), B.tot(t["ms"], t["mg"]), more=True); o = dict(built=layon(t, F, "biweight"), huber=layon(t, F, 1.5), scatter=sc)
        say(f"W1 colour|{cc}", o, f"    {cc:.1f}: slope {o['built']:+.4f} (Huber {o['huber']:+.4f}), scatter {sc:.4f}")
    json.dump(R, open(os.path.join(B.HERE, f"lwt1b_after_{g}_{ft}.json"), "w"), indent=1, default=float)
    open(os.path.join(B.HERE, f"lwt1b_after_{g}_{ft}.out"), "w").write("\n".join(S.L) + M.FOOT)


if __name__ == "__main__":
    main()
