#!/usr/bin/env python3
"""FSA1: is the push strength a0 sealed in when a galaxy settles? Rules: FROZEN_CRITERIA.md
  python3 -B fsa1.py forecast     what sealing asks for: slopes, levels, scatter; no real speed
  python3 -B fsa1.py check        made-up speeds: a sealed world and a law world
  python3 -B fsa1.py read         the frozen reading (refuses unless the rules are committed)
Information only; adopts nothing; no gate word moves; kappa = 1/2 FITTED; footings never pooled."""
import sys, os, json, subprocess; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(REPO, "closure_2026_12_23", "GSP2_ages_from_spectra"))
import numpy as np, gsp2 as Q, fsa1_clock as C, gsh1_edge as ED
S, L10, A0 = Q.S, np.log10, Q.A0["alt"]; OUT = []
def say(*a): s = " ".join(str(b) for b in a); print(s, flush=True); OUT.append(s)
F = lambda t, a0=A0, **k: S.fore(t, "law", a0, **k)
rob = lambda a: 1.4826 * np.median(abs(a - np.median(a)))

def boost(t, le):
    """what sealing adds to the law's speed: a0 raised by H/H0 at settling, less its middle value (kappa refit)"""
    t = dict(t); t.setdefault("sl", S.slopes(t["ms"], t["mg"])); m = np.median(le); return F(t, A0 * 10 ** (le - m)) - F(t)

def blur(t, q, rng, e=0.12):
    """a truth behind the listed masses (as GSP2's corrected false trend): returns true star masses"""
    P = np.column_stack([np.ones(len(t["ms"])), t["mg"], t["mg"] ** 2, q["s"], q["s"] ** 2, q["d"], q["d"] ** 2]); m = P @ np.linalg.lstsq(P, t["ms"], rcond=None)[0]; r = t["ms"] - m; return m + r * np.sqrt(max(1 - e * e / r.var(), 0))

def world(t, q, le, sealed, rng, M=12, e=0.12):
    """made-up skies: speeds from true masses with or without sealing; everything read again from blurred masses"""
    ms = blur(t, q, rng, e); n = len(ms); Z = (np.zeros(n),) * 2; tt = dict(t, ms=ms, sl=Z); a = A0 * 10 ** (le - np.median(le)) if sealed else A0; ft = F(tt, a, e=1e-6); o = []
    for _ in range(M):
        u = dict(t, ms=ms + e * rng.normal(size=n), mg=t["mg"] + t["eg"] * rng.normal(size=n)); u["mb"] = L10(10 ** u["ms"] + 10 ** u["mg"]); u["x"] = u["mg"] - u["ms"] - S.mid(np.clip(u["mb"], 8.5, 11.5)); u["sl"] = S.slopes(u["ms"], u["mg"]); y = ft - F(u) + 0.08 * rng.normal(size=n); k = (u["mb"] >= 9) & (u["mb"] < 11.5); o.append(four(y[k], u["x"][k], q["s"][k], boost(u, le)[k], u["mb"][k]))
    return np.array(o)

def four(y, x, s, p, mb, W=None):
    """gas share beside size; the boost beside size; gas share and boost together"""
    a = Q.fit(y, [x, s], mb, W)[:, 0]; b = Q.fit(y, [p, s], mb, W)[:, 0]; c = Q.fit(y, [x, s, p], mb, W); r = np.stack([a, b, c[:, 0], c[:, 2]], 1); return r if W is not None else r[0]
NAMES = ("gas share beside size", "boost beside size", "gas share beside both", "boost beside both")

def partial(y, x, s, p, mb, w=None):
    """how well the miss follows gas share, and how well the boost, once mass and size are taken off (correlations)"""
    j = np.floor((mb - 9) / 0.25).astype(int); w = np.ones(len(y)) if w is None else w; X = np.column_stack([(j == i).astype(float) for i in np.unique(j)] + [mb, s]); sw = np.sqrt(w)[:, None]; lim = 3 * rob(y); y = np.clip(y, np.median(y) - lim, np.median(y) + lim); g = lambda a: a - X @ np.linalg.lstsq(X * sw, a * sw[:, 0], rcond=None)[0]; Y, a, b = g(y), g(x), g(p); c = lambda u, v: (w * u * v).sum() / np.sqrt((w * u * u).sum() * (w * v * v).sum()); return c(Y, a), c(Y, b)

def edges(clockf):
    """edge minus inside on measured curves: slope with gas share that sealing puts there; no real speed (it cancels in the difference of two forecasts)"""
    o = {}
    for nm, G in (("SPARC", ED.prep(ED.sparc())),):
        x = np.array([g["x"] for g in G]); mb = np.array([g["mb"] for g in G]); le = clockf(np.array([L10(g["Mg"] / g["Ms"]) for g in G])); le = le - np.median(le); d = []
        for g, l in zip(G, le): a = ED.misses([g], "law", A0); b = ED.misses([g], "law", A0 * 10 ** l); u = a - b; d.append((u[0] - u[1]).item() if np.ndim(u[0]) == 0 else float(u[0][0] - u[1][0]))
        o[nm] = (len(G), S.beta(np.array(d), x, mb, None, 0.5, 5))
    return o

def lenses():
    """break of red and blue galaxies of 10^10.6 to 10^11.7 at z below 0.2, DESI"""
    a = np.load(os.path.join(REPO, "_external_data", "fjd1_fastspec", "bright400_v4.0.npy")); k = (a["LOGMSTAR"] > 10.6) & (a["LOGMSTAR"] < 11.7) & (a["Z"] > 0.02) & (a["Z"] < 0.2) & (a["DN4000_IVAR"] > 100) & (a["DN4000"] > 0.8) & (a["DN4000"] < 2.5) & (a["FLUX_G"] > 0) & (a["FLUX_R"] > 0); a = a[k]; gr = -2.5 * L10(a["FLUX_G"] / a["FLUX_R"]) - 1.9 * a["Z"]; red = gr > 0.66; return {n: (int(m.sum()), float(np.median(a["DN4000"][m]))) for n, m in (("red", red), ("blue", ~red))}

def forecast():
    t, q, n = Q.load("fashi"); say(f"FASHI discs with a good spectrum {len(q['d'])} of {n}; break middle {np.median(q['d']):.3f}"); T = S.sample(); T["sl"] = S.slopes(T["ms"], T["mg"]); say(f"all FASHI discs {len(T['ms'])}")
    say("canonical: dark energy's density is constant, so H plays no part, log E = 0 for every disc and every slope below is 0.000 by construction")
    say("alt, a0 at the mean forming time, less its middle value")
    for lab, u, sz, le in (("break, 4,628 discs", t, q["s"], C.log_e(q["d"])), ("break, mean of H instead", t, q["s"], C.log_e(q["d"], mean=True)), ("break less 0.10 (whole disc younger than its middle)", t, q["s"], C.log_e(q["d"], shift=-0.10)), ("break, metals -0.4", t, q["s"], C.log_e(q["d"], m=3)),
                           ("gas share, 4.5 Gyr, all discs", T, None, C.log_e_gas(T["mg"] - T["ms"])), ("gas share, 9 Gyr", T, None, C.log_e_gas(T["mg"] - T["ms"], 9.0)), ("gas share, 3 Gyr", T, None, C.log_e_gas(T["mg"] - T["ms"], 3.0))):
        p = boost(u, le); a = S.beta(le, u["x"], u["mb"]); b = S.beta(p, u["x"], u["mb"]); tail = f"; beside size {Q.fit(p, [u['x'], sz], u['mb'])[0, 0]:+.3f}" if sz is not None else ""
        j = np.poly1d(np.polyfit(u["mb"], le, 2)); say(f"  {lab:52s}: H/H0 middle {10 ** np.median(le):.2f}; log a0 on x {a:+.3f}; speed on x {b:+.3f}{tail}; companions {0.25 * a + 0.015:+.3f}; spread of log a0 at one mass {rob(le - j(u['mb'])):.3f}; d log speed / d log a0 {np.median((F(u, A0 * 1.1) - F(u)) / L10(1.1)):.3f}")
    say("edge minus inside, SPARC, gas-share clock:", {k: (a, round(b, 4)) for k, (a, b) in edges(C.log_e_gas).items()})
    for w, (m, d) in lenses().items(): say(f"  massive {w} galaxies: {m}, break {d:.3f}, log a0 raised by {float(C.log_e(d)):.3f} (metals -0.4: {float(C.log_e(d, m=3)):.3f}, +0.2: {float(C.log_e(d, m=5)):.3f})")

def check():
    t, q, _ = Q.load("fashi"); le = C.log_e(q["d"]); rng = np.random.default_rng(51); R = {}
    for nm, s in (("law", False), ("sealed", True)):
        o = world(t, q, le, s, rng); R[nm] = o.mean(0).tolist(); say(f"world {nm:6s}: " + "; ".join(f"{a} {b:+.3f} +- {c:.3f}" for a, b, c in zip(NAMES, o.mean(0), o.std(0))))
    d = np.array(R["sealed"]) - np.array(R["law"]); say("sealed less law (what the reading, freed of false trends, should show if a0 is sealed): " + "; ".join(f"{a} {b:+.3f}" for a, b in zip(NAMES, d))); json.dump(R, open(os.path.join(HERE, "fsa1_check.json"), "w"), indent=1)

def ready():
    g = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip()
    if not g("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md") or g("status", "--porcelain", "--", "FROZEN_CRITERIA.md"): sys.exit("the rules are not committed: nothing is read")

def one(which, lab, t, q, le, rng, N=200, null=None):
    f = F(t); y = t["v"] - f; p = boost(t, le); n = len(y); nul = world(t, q, le, False, rng, 8).mean(0) if null is None else null; b = four(y, t["x"], q["s"], p, t["mb"]); W = np.stack([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(N)]).astype(float); ch = four(y, t["x"], q["s"], p, t["mb"], W).std(0); sh = {}
    for k, v in S.SYS.items(): sh[k] = four(t["v"] - F(t, **{k: v}), t["x"], q["s"], p, t["mb"]) - b
    sh["star error"] = 0.5 * (four(t["v"] - F(t, e=0.16), t["x"], q["s"], p, t["mb"]) - four(t["v"] - F(t, e=0.08), t["x"], q["s"], p, t["mb"])); sh["width slope"] = four(y + S.J["cov"][1][1] ** 0.5 * t["xw"], t["x"], q["s"], p, t["mb"]) - b; sh["rule's lean"] = four(y + S.J["elean"] * t["x"], t["x"], q["s"], p, t["mb"]) - b
    X = np.column_stack([np.ones(n), t["mb"], t["mb"] ** 2, q["c"], q["c"] ** 2]); u = q["d"] - X @ np.linalg.lstsq(X, q["d"], rcond=None)[0]; h = Q.heavier(t, 0.10 * u / u.std()); h["sl"] = S.slopes(h["ms"], h["mg"]); sh["star mass with age"] = four(h["v"] - F(h), h["x"], q["s"], boost(h, le), h["mb"]) - b
    full = np.sqrt(ch ** 2 + sum(v ** 2 for v in sh.values())); b = b - nul; rx, rp = partial(y, t["x"], q["s"], p, t["mb"]); D = [np.diff(np.abs(partial(y, t["x"], q["s"], p, t["mb"], w)))[0] for w in W[:100]]
    say(f"[{which}] {lab}, n {n}: " + "; ".join(f"{a} {c:+.3f} +- {e:.3f} (chance {d:.3f}, false trend {z:+.3f})" for a, c, e, d, z in zip(NAMES, b, full, ch, nul)) + f" | miss follows gas share {rx:+.3f}, boost {rp:+.3f}; boost less gas share in size {abs(rp) - abs(rx):+.3f} +- {np.std(D):.3f} | level: law's miss {np.median(y):+.3f}, with kappa held {np.median(t['v'] - F(t, A0 * 10 ** le)):+.3f}")
    return dict(n=n, b=b.tolist(), full=full.tolist(), chance=ch.tolist(), null=nul.tolist(), shifts={k: v.tolist() for k, v in sh.items()}, rx=rx, rp=rp, better=abs(rp) - abs(rx), ebetter=float(np.std(D)))

def read():
    ready(); R = {}
    for w in ("fashi", "alfalfa"):
        t, q, _ = Q.load(w); rng = np.random.default_rng(61); R[w] = one(w, "THE FROZEN READING", t, q, C.log_e(q["d"]), rng)
        for lab, kw in (("mean of H", dict(mean=True)), ("break less 0.10", dict(shift=-0.10)), ("metals -0.4", dict(m=3))): R[w + "|" + lab] = one(w, lab, t, q, C.log_e(q["d"], **kw), rng, 60)
    json.dump(R, open(os.path.join(HERE, "fsa1_read.json"), "w"), indent=1, default=float)

if __name__ == "__main__":
    c = sys.argv[1] if len(sys.argv) > 1 else ""
    if c in ("forecast", "check", "read"): globals()[c](); open(os.path.join(HERE, f"fsa1_{c}.out"), "w").write("\n".join(OUT) + "\n")
    else: print(__doc__)
