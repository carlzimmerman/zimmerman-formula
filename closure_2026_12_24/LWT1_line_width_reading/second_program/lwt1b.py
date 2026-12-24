#!/usr/bin/env python3
"""LWT1, second program: is the gas-share trend of line widths still there when each disc's line is built?  Rules: ../FROZEN_CRITERIA.md and RULES_B.md
  python3 -B lwt1b.py sky law|moster|count|lean canonical|alt FIRST LAST     made-up skies, one after another
  python3 -B lwt1b.py run E|L|O|S canonical|alt                             the reading (refuses while RULES_B.md is not sealed)
  python3 -B lwt1b.py rows E|L canonical|alt                                attacks
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math, hashlib
sys.dont_write_bytecode = True
import lwt1b_lib as B
import numpy as np

L10 = B.L10
FOOT = "\nInformation only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n"
BUILDER, SIZES, TILTLEAN = 0.005, 0.008, dict(E=0.003, L=0.020, O=0.009, S=0.009)
NCODE = ("lwt1b_lib.py", "lwt1b.py", "RULES_B.md")


def save(name, R, S):
    json.dump(R, open(os.path.join(B.HERE, name + ".json"), "w"), indent=1, default=float)
    open(os.path.join(B.HERE, name + ".out"), "w").write("\n".join(S.L) + FOOT)


# ---------------------------------------------------------------- made-up skies
def sky(T0, truth, a0, rng):
    """a sky in which one model is exactly true.  Real discs (levelled) lend their masses, sizes, shapes, distances and hydrogen brightness over noise; each is given a new tilt at random,
    a thickness, an axis ratio, the drift of mass, size and shape with axis ratio, errors in every listed number, and its signal to noise from its new width"""
    P = B.put(T0)
    mb = B.tot(P["ms"], P["mg"])
    k = (P["snr"] > 9) & (P["i"] > 30) & np.isfinite(P["ms"]) & (mb > 8.3) & (mb < 12)
    P = {a: b[k] for a, b in P.items() if isinstance(b, np.ndarray) and len(b) == len(k)}
    N = len(P["ms"])
    n = lambda s: rng.normal(size=N) * s
    # masses: the listed spread at fixed gas mass holds the errors already, so it is drawn in first
    m = P["ms"]
    c = np.polyfit(P["mg"], m, 3)
    d = m - np.polyval(c, P["mg"])
    v = (1.4826 * np.median(abs(d))) ** 2
    ms = np.polyval(c, P["mg"]) + d * math.sqrt(max(1 - 0.12 ** 2 / v, 0.3))
    mg, lre = P["mg"].copy(), P["lre"] + n(0.05)
    ci = rng.uniform(0, 1, N)
    q0 = np.clip(0.2 + n(0.04), 0.1, 0.35)
    q = np.clip(np.sqrt(q0 ** 2 + (1 - q0 ** 2) * ci ** 2) * (1 - abs(n(0.05)) * ci) + n(0.01), 0.07, 1)
    si = np.sqrt(1 - ci ** 2)
    model = "law" if truth == "lean" else truth
    V, _ = B.speeds(ms, mg, lre, P["n"], model, a0, rh=n(0.06))
    V = V * 10 ** (n(0.035) + (-0.036 * B.share(ms, mg) if truth == "lean" else 0))[:, None]
    e = np.hypot(P["eW"] / P["W"], 0.02)
    W = B.width(V, si) * np.maximum(1 + n(1.0) * e, 0.3)
    dd = n(0.025)
    t = {a: P[a] for a in ("seen", "eg")}
    fn = {a: B.drift(T0, T0[b], law_of=True) for a, b in (("ms", "msS"), ("lre", "lre"), ("ln", "ln"))}
    mhi = mg - L10(1.33) + n(1.0) * P["eg"] + 2 * dd
    t.update(W=W, eW=P["eW"] / P["W"] * W, snr=P["snr"] * np.sqrt(P["W"]) / np.sqrt(W), D=P["D"] * 10 ** dd, sba=q, i=B.tilt(q), mhi=mhi, mg=mhi + L10(1.33),
             msS=ms + n(0.12) + 2 * dd + fn["ms"](q, mhi), lre=lre + dd + fn["lre"](q, mhi), ln=np.clip(P["ln"] + n(0.03) + fn["ln"](q, mhi), L10(0.5), L10(6)))
    t["z"], t["w1"] = t["msS"] + n(0.05), t["msS"] + n(0.05)
    return t


def skies(truth, ft, a, b):
    S = B.Out()
    T0 = B.table()
    a0 = B.A0[ft]
    R = []
    for j in range(a, b + 1):
        rng = np.random.default_rng(9100 + j + 1000 * ("law", "moster", "count", "lean").index(truth))
        T = sky(T0, truth, a0, rng)
        P, raw = B.put(T), B.put(T, level=())
        o = dict(seed=j)
        for g in ("E", "L"):
            t, u = B.pick(P, g), B.pick(raw, g)
            r, c = B.undone(t, t["lw"], B.grid(t, a0=a0), reps=4, curve=True)
            f = B.undone(dict(t), t["lw"], B.grid(t, a0=a0, sz=0), es=1e-3, eg=t["eg"] * 0 + 1e-3, reps=1)
            free = T["snr"] * np.sqrt(T["W"]) > 280                          # signal cut that no width can bend
            tf = B.pick({k: v[free] for k, v in P.items() if isinstance(v, np.ndarray)}, g, snr=0)
            rf = B.undone(tf, tf["lw"], B.grid(tf, a0=a0), reps=4)
            m = B.undone(t, t["lw"], B.grid(t, model="moster"), reps=4)
            o[g] = dict(n=len(t["lw"]), built=r, built_raw=f, free=rf, n_free=len(tf["lw"]), moster=m, record=B.record(u, a0), record_nolean=B.record(u, a0, lean=False), record_levelled=B.record(t, a0))
            q = o[g]
            S(f"  sky {j:2d} {g} n {q['n']:5d}: record's way {q['record']:+.3f} (no lean {q['record_nolean']:+.3f}) | lines built, law {q['built']:+.4f} (errors not undone {q['built_raw']:+.4f}; cut free of width {q['free']:+.4f}, n {q['n_free']}) | against halos by star mass {q['moster']:+.4f}")
        R.append(o)
    S(f"truth: {truth}, {ft}, {len(R)} skies")
    for g in ("E", "L"):
        for k in ("record", "record_nolean", "record_levelled", "built", "built_raw", "free", "moster"):
            v = np.array([o[g][k] for o in R])
            S(f"  {g} {k:16s} mean {v.mean():+.4f} spread {v.std(ddof=1) if len(v) > 1 else 0:.4f}")
    save(f"lwt1b_sky_{truth}_{ft}_{a}-{b}", R, S)


# ---------------------------------------------------------------- the reading
def seal():
    return {f: hashlib.sha256(open(os.path.join(B.HERE, f), "rb").read()).hexdigest() for f in NCODE}


def sealed():
    f = os.path.join(B.HERE, "SEAL.json")
    return os.path.exists(f) and json.load(open(f))["files"] == seal()


def models(ft):
    a0 = B.A0[ft]
    return dict(law=dict(a0=a0), moster=dict(model="moster"), count=dict(model="count"))


def fall(t, F, w0=None):
    """dex of width over 2 sin tilt per tenfold gas over stars at one ordinary mass: seen, and asked for by the model (F its built widths), same discs, same slope reader, mass errors undone"""
    zero = np.zeros_like(F)
    y = t["lw"] - L10(2 * t["sini"])
    seen = B.undone(t, y, zero, reps=4, w0=w0)
    left = B.undone(t, t["lw"], F, reps=4, w0=w0)
    return seen, seen - left


def read(T, g, ft, model="law", full=True, redraw=100, **pk):
    a0 = B.A0[ft]
    base = models(ft)[model]
    t = B.pick(B.put(T), g, **pk)
    F = B.grid(t, **base)
    b, curve = B.undone(t, t["lw"], F, curve=True)
    rng = np.random.default_rng(4242)
    N = len(t["lw"])
    draws = [B.undone(t, t["lw"], F, reps=1, w0=np.bincount(rng.integers(0, N, N), minlength=N).astype(float), seed=100 + i) for i in range(redraw)]
    ch = float(np.std(draws))
    q = lambda **kw: B.undone(t, t["lw"], B.grid(t, **dict(base, **kw)), reps=4)
    b4 = q()
    sh = lambda **kw: q(**kw) - b4
    R = {"chance": ch, "builder": BUILDER, "star sizes": SIZES, "tilt lean": TILTLEAN[g]}
    R["own motion"] = 0.5 * (sh(own=12.0) - sh(own=6.0))
    R["one side brighter"] = sh(side=1.3)
    R["hydrogen radius"] = 0.5 * (sh(rh=0.05) - sh(rh=-0.05))
    R["its lean"] = 0.5 * (sh(rhlean=0.03) - sh(rhlean=-0.03))
    lay = [sh(layout=k) for k in ("apert", "ring", "lean")]
    R["gas layout"] = 0.5 * (max(lay + [0]) - min(lay + [0]))
    def again(level):
        u = B.pick(B.put(T, level=level), g, **pk)
        return B.undone(u, u["lw"], B.grid(u, **base), reps=4)
    R["levelling"] = 0.5 * (again(("lre", "ln")) - b4)
    er = math.sqrt(sum(v * v for v in R.values()))
    out = dict(n=N, beta=b, reading=R, reading_error=er, errors_laid_on=curve, layouts=dict(zip(("apert", "ring", "lean"), lay)), sizes=dict(larger=sh(sz=0.05), smaller=sh(sz=-0.05)))
    seen, asked = fall(t, F)
    out["fall_seen"], out["fall_asked"] = seen, asked
    if full:
        X = {"star scale": sh(s=0.10), "its drift": sh(sm=0.03), "gas scale": sh(g=0.06), "star-mass error": 0.5 * (B.undone(t, t["lw"], F, es=0.16, reps=4) - B.undone(t, t["lw"], F, es=0.08, reps=4))}
        v = [b4]
        for ms in ("z", "w1"):
            u = B.pick(B.put(T, ms=ms), g, **pk)
            v.append(B.undone(u, u["lw"], B.grid(u, **base), reps=4))
        out["star_masses"] = dict(r=v[0], z=v[1], w1=v[2])
        X["star masses"] = 0.5 * (max(v) - min(v))
        if model != "law":
            X["halo mass"] = sh(dm=0.10)
            X["concentration"] = sh(dc=0.05)
        out["full"] = X
        out["full_error"] = math.sqrt(er ** 2 + sum(a * a for a in X.values()))
        z = b / out["full_error"]
        out["z"], out["own_word"] = z, "HOLDS" if abs(z) <= 2 else "STRAINED" if abs(z) <= 3 else "BREAKS"
    raw = B.pick(B.put(T, level=()), g, **pk)
    out["record"] = B.record(raw, a0, model=model)
    out["record_nolean"] = B.record(raw, a0, lean=False, model=model)
    out["record_levelled"] = B.record(t, a0, model=model)
    out["word"] = word(out["record"], b, er)
    return out


def word(rec, b, er):
    z = b / er
    if rec <= b - 3 * er:
        return "NOTHING SURE LEFT" if abs(z) <= 2 else "PART LEFT" if z < 0 else "TURNS ROUND"
    if abs(rec - b) <= 2 * er and z <= -3:
        return "ALL LEFT"
    return "CANNOT TELL"


ROWS = [("star masses from z", dict(ms="z")), ("star masses from W1", dict(ms="w1")), ("star sizes 0.05 larger", dict(sz=0.05)), ("star sizes 0.05 smaller", dict(sz=-0.05)), ("signal to noise 30", dict(snr=30)),
        ("signal cut no width can bend", dict(free=280)), ("only sizes levelled", dict(level=("lre",))), ("round bulges", dict(nmax=6.0)), ("star-mass error 0.08", dict(es=0.08)), ("star-mass error 0.16", dict(es=0.16)),
        ("gas as in Apertif only", dict(layout="apert")), ("gas in the ring only", dict(layout="ring")), ("gas layout that leans", dict(layout="lean")), ("not in ALFALFA", dict(seen=False)), ("in ALFALFA", dict(seen=True)),
        ("beyond 100 Mpc", dict(dist=(100, 1e4))), ("nearer than 100 Mpc", dict(dist=(0, 100))), ("ordinary mass over 10^10.25", dict(mass=(10.25, 12))), ("under 10^10.25", dict(mass=(8, 10.25)))]


def row(T, g, ft, er, ch, n0, ms="msS", level=("ms", "lre", "ln"), snr=15, free=None, es=0.12, seen=None, dist=None, mass=None, **kw):
    a0 = B.A0[ft]
    if free: T = {k: v[T["snr"] * np.sqrt(T["W"]) > free] for k, v in T.items()} | {}
    out = []
    P, raw = B.put(T, ms=ms, level=level), B.put(T, ms=ms, level=())
    k = np.ones(len(T["W"]), bool)
    if seen is not None: k &= T["seen"] == seen
    if dist: k &= (T["D"] > dist[0]) & (T["D"] <= dist[1])
    cut = lambda Q: B.pick({a: b[k] for a, b in Q.items() if isinstance(b, np.ndarray)}, g, snr=0 if free else snr)
    t, u = cut(P), cut(raw)
    def part(t, F=None):
        if not mass: return None
        m = B.tot(t["ms"], t["mg"]); return ((m >= mass[0]) & (m < mass[1])).astype(float)
    b = B.undone(t, t["lw"], B.grid(t, a0=a0, **kw), es=es, reps=4, w0=part(t))
    rec = B.record({a: b_[part(u) > 0] for a, b_ in u.items()} if mass else u, a0, e=es)
    n = int(part(t).sum()) if mass else len(t["lw"])
    e = math.sqrt(er ** 2 - ch ** 2 + ch ** 2 * n0 / n)
    return dict(n=n, beta=b, err=e, record=rec, word=word(rec, b, e))


def rows(T, g, ft, base, S, name):
    R = {}
    er, ch, n0 = base["reading_error"], base["reading"]["chance"], base["n"]
    for lab, kw in ROWS:
        R[lab] = q = row(T, g, ft, er, ch, n0, **kw)
        S(f"  [{g} {ft}] {lab:30s} n {q['n']:5d}: record's way {q['record']:+.4f}, lines built {q['beta']:+.4f} +- {q['err']:.4f} (z {q['beta'] / q['err']:+.1f})  {q['word']}")
    save(name, R, S)


def show(S, g, ft, m, o):
    S(f"[{g} {ft}] {m}: n {o['n']}; record's way {o['record']:+.4f} (lean out {o['record_nolean']:+.4f}; masses levelled {o['record_levelled']:+.4f})")
    S(f"    lines built: beta {o['beta']:+.4f} +- {o['reading_error']:.4f} (reading)" + (f" +- {o['full_error']:.4f} (full), z {o['z']:+.1f} {o['own_word']}" if "full" in o else "") + f"; word by the criteria {o['word']}")
    S("    reading error: " + ", ".join(f"{k} {abs(v):.4f}" for k, v in o["reading"].items()))
    if "full" in o: S("    full error adds: " + ", ".join(f"{k} {v:+.4f}" for k, v in o["full"].items()) + "; star masses r, z, W1: " + " ".join(f"{v:+.4f}" for v in o["star_masses"].values()))
    S(f"    width over 2 sin tilt falls by {o['fall_seen']:+.4f} dex per tenfold gas over stars at one mass; the model asks for {o['fall_asked']:+.4f}")
    S("    slope with extra error laid on 0, 0.5, 1, 1.5, 2 times: " + " ".join(f"{v:+.4f}" for v in o["errors_laid_on"]))


def main():
    c = sys.argv[1]
    if c == "sky":
        return skies(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
    if c == "seal":
        json.dump(dict(files=seal(), note="rules, code and made-up-sky output were written before any slope of E or L was read"), open(os.path.join(B.HERE, "SEAL.json"), "w"), indent=1)
        return print("sealed")
    if c == "test":                         # the whole reading and all rows on a made-up sky, to see that they run
        ft = "canonical"
        T = sky(B.table(), sys.argv[2], B.A0[ft], np.random.default_rng(77))
        S = B.Out()
        S("MADE-UP SKY, truth " + sys.argv[2])
        o = read(T, "E", ft, redraw=40)
        show(S, "E", ft, "law", o)
        return rows(T, "E", ft, o, S, "lwt1b_test_" + sys.argv[2])
    if not sealed():
        return print("not sealed, or changed since: nothing is read")
    g, ft = sys.argv[2], sys.argv[3]
    T = B.table()
    S, R = B.Out(), {}
    if c == "run":
        for m in (sys.argv[4].split(",") if len(sys.argv) > 4 else ("law",)):
            R[m] = read(T, g, ft, m)
            show(S, g, ft, m, R[m])
            save(f"lwt1b_run_{g}_{ft}" + ("" if len(sys.argv) < 5 else "_" + sys.argv[4].replace(",", "_")), R, S)
    if c == "rows":
        o = json.load(open(os.path.join(B.HERE, f"lwt1b_run_{g}_{ft}.json")))["law"]
        rows(T, g, ft, o, S, f"lwt1b_rows_{g}_{ft}")


if __name__ == "__main__":
    main()
