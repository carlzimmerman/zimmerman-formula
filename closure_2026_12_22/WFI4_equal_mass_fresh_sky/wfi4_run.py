#!/usr/bin/env python3
"""WFI4: speeds of companions at equal star mass, sky against the box (halos) and against the law. python3 -W ignore -B wfi4_run.py forecast | read old | read fresh | rows old | rows fresh
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import json, multiprocessing as mp, time
from wfi4_lib import *
NS = (1.15, 1.6, 2., 3., 4., 5.5, 7., 9.); LINK = .42; SYS = .06; DR = (1, 2, 3); BC = (0, 1)      # BC: star-mass classes in which blue galaxies are graded
def jv(j): n = len(j); return (n - 1) / n * ((j - np.nanmean(j, 0)) ** 2).sum(0)
def side(parts, NK):
    """ln speed (shell, class) and the same with every block left out; parts: per shell a list of (P, sel, b, w)"""
    y, j, nh, kk, bg = [], [], [], [], []
    for ps in parts: H = [hist(P, s, NK, b, w) for P, s, b, w in ps]; h = sum(x[0] for x in H); a, b = jack(h); y.append(a); j.append(b); nh.append(sum(x[1] for x in H).sum(0)); kk.append(sum(x[2] for x in H).sum(0)); bg.append(h.sum((0, 2)))
    return dict(y=np.concatenate(y), j=np.concatenate(j, 1), hosts=np.concatenate(nh), net=np.concatenate(kk), pairs=np.concatenate(bg))
def skyside(nm, o):
    f = os.path.join(XD, f"pairs_{nm}.pkl"); T, den = pickle.load(open(f, "rb")) if o == BASE else skypairs(nm, o); PS = [prep(T, s, o) for s in SM]; al = np.ones(T["n"], bool); return {k: side([[(P, c, None, None)] for P in PS], 40) for k, c in (("all", al), ("red", T["red"]), ("blue", ~T["red"]))}, den, [blueshare(T, P).tolist() for P in PS]
def places(nm):
    "what the box needs from the sky, without any speed"
    T, den = pickle.load(open(os.path.join(XD, f"pairs_{nm}.pkl"), "rb")); return den, [blueshare(T, prep(T, s, BASE)).tolist() for s in SM]
def boxside(z):
    """one draw of the box, three lines of sight; laws only when asked"""
    den, share, o, seed, laws, axes = z; B, lim = simpairs(den, o, seed, axes); r = np.random.default_rng(1000 + seed); PS = [[prep(T, s, o, see(T, s, o, r)) for T in B] for s in SM]; out = {}; al = [np.ones(T["n"], bool) for T in B]; put = lambda nm, cs, bw=None: out.__setitem__(nm, side([[(P, cs[i][a], *(bw[i][a] if bw else (None, None))) for a, P in enumerate(q)] for i, q in enumerate(PS)], 27))
    put("all", [al] * 3); col = {m: [[colour(T, P, m, share[i], r) for T, P in zip(B, PS[i])] for i in range(3)] for m in (LINK, 0., None)}
    for m, c in col.items(): put(f"blue {m}", c); put(f"red {m}", [[~x for x in q] for q in c])
    for ft in L.FT if laws else ():
        for N in NS: bw = [[lawbin(T, P, ft, N, o) for T, P in zip(B, PS[i])] for i in range(3)]; put(f"law {ft} {N} all", [al] * 3, bw); put(f"law {ft} {N} blue", col[LINK], bw); put(f"law {ft} {N} red", [[~x for x in q] for q in col[LINK]], bw)
    return out
def pool_draws(res): return {k: {q: np.mean([r[k][q] for r in res], 0) for q in res[0][k]} for k in res[0]}
def mean(S, B, cl=None):
    """weighted mean of ln speed sky less box, its error, chi-square of the scatter; weights fixed from both sides"""
    y = S["y"] - B["y"]; v = jv(S["j"]) + jv(B["j"]); u = np.isfinite(y) & np.isfinite(v) & (v > 0); u = u if cl is None else u & np.isin(np.arange(9) % 3, cl); w = np.where(u, 1 / np.where(u, v, 1), 0); w = w / w.sum(); d = lambda j: jv(np.nan_to_num(j) @ w[:, None])[0]; m = np.nansum(w * y); return m, np.sqrt(d(S["j"]) + d(B["j"])), float(np.nansum(np.where(u, (y - m) ** 2 / np.where(u, v, 1), 0))), int(u.sum()) - 1, y, np.sqrt(v), w
def ratio(S, B, m):
    """pull of blue over red on the sky, over the same in the box; the two lighter star-mass classes"""
    y = lambda q: (q["blue"]["y"] - q["red"]["y"], q["blue"]["j"] - q["red"]["j"]); a, ja = y(S); b, jb = y(dict(blue=B[f"blue {m}"], red=B[f"red {m}"])); v = jv(ja) + jv(jb); u = np.isfinite(a) & np.isfinite(b) & np.isfinite(v) & np.isin(np.arange(9) % 3, BC); w = np.where(u, 1 / np.where(u, v, 1), 0); w /= w.sum(); d = lambda j: jv(np.nan_to_num(j) @ w[:, None])[0]; return 2 * np.nansum(w * (a - b)), 2 * np.sqrt(d(ja) + d(jb)), 2 * np.nansum(w * a), 2 * np.sqrt(d(ja))
X = lambda m, e: f"{np.exp(m):.3f} +- {np.exp(m) * e:.3f}"
def needN(S, B, ft, k):
    c = [2 * mean(S[k], B[f"law {ft} {N} {k}"], BC if k == "blue" else None)[0] for N in NS]; e = 2 * mean(S[k], B[f"law {ft} {NS[2]} {k}"], BC if k == "blue" else None)[1]; e = np.hypot(e, SYS); g = lambda lv: float(np.exp(np.interp(-lv, -np.array(c), np.log(NS)))); return g(0), g(e), g(-e), dict(zip(NS, c)), e
def report(nm, S, B, say, laws=True):
    m, e, c, n, y, ey, w = mean(S["all"], B["all"]); say(f"{nm}: ALL galaxies, pull on the sky over ordinary halos {X(2 * m, 2 * e)} (with the 0.06 of choices {np.exp(2 * m) * np.hypot(2 * e, SYS):.3f}); scatter chi-square {c:.1f} for {n}"); say("   by class (near, mid, far; light, middle, heavy): " + " ".join(f"{np.exp(2 * a):.2f}+-{2 * np.exp(2 * a) * b:.2f}" for a, b in zip(y, ey)) + "; by shell " + ", ".join(X(*(2 * np.array(mean(dict(y=np.where(np.arange(9) // 3 == i, S["all"]["y"], np.nan), j=S["all"]["j"]), B["all"])[:2]))) for i in range(3)) + "; by star mass " + ", ".join(X(*(2 * np.array(mean(S["all"], B["all"], (i,))[:2]))) for i in range(3)))
    say("   km/s, sky " + " ".join(f"{np.exp(x):.0f}" for x in S["all"]["y"]) + " | box " + " ".join(f"{np.exp(x):.0f}" for x in B["all"]["y"]) + " | net companions per host, sky " + " ".join(f"{x:.2f}" for x in S["all"]["net"] / S["all"]["hosts"]) + " | box " + " ".join(f"{x:.2f}" for x in B["all"]["net"] / B["all"]["hosts"])); out = dict(all=[2 * m, 2 * e, c, n], cls=(2 * y).tolist(), ecls=(2 * ey).tolist())
    for k in (LINK, 0., None): a = ratio(S, B, k); out[f"ratio {k}"] = a; say(f"   blue over red at equal star mass, halos with {'the simulation star formation' if k is None else f'link {k}'}: {X(*a[:2])}; red {X(*(2 * np.array(mean(S['red'], B[f'red {k}'])[:2])))}, blue {X(*(2 * np.array(mean(S['blue'], B[f'blue {k}'], BC)[:2])))}")
    say(f"   raw, no simulation: pull of blue over red at equal star mass {X(*a[2:])}")
    if laws:
        for ft in L.FT:
            for k in ("all", "red", "blue"): N, lo, hi, c_, er = needN(S, B, ft, k); out[f"law {ft} {k}"] = [N, lo, hi, c_, er]; say(f"   law on {ft}, {k}: star masses needed {N:.1f} [{lo:.1f}, {hi:.1f}]; pull on the sky over the law's at 1.15 star masses {np.exp(c_[1.15]):.2f} ({c_[1.15] / er:+.1f} errors, choices included), at 2 {np.exp(c_[2.]):.2f} ({c_[2.] / er:+.1f})")
    return out
def boxes(den, share, o, draws, laws, p): return pool_draws(p.map(boxside, [(den, share, o, s, laws, (0, 1, 2)) for s in draws], 1))
def main():
    t0 = time.time(); a = sys.argv[1:]; out = []; say = lambda s: (print(s, flush=True), out.append(s)); name = "_".join(a); p = mp.get_context("spawn").Pool(3)
    if a[0] == "forecast":          # box only: what halos and the law say here, and known answers
        den, share = places("fresh"); B = boxes(den, share, BASE, DR, True, p); say("forecast from the box alone; nothing about the sky's speeds is used or shown")
        for ft in L.FT: say(f"law on {ft}: pull over ordinary halos, all galaxies: " + ", ".join(f"N {N:g}: {np.exp(2 * mean(B[f'law {ft} {N} all'], B['all'])[0]):.2f}" for N in NS))
        q = lambda m: np.exp(2 * np.nanmean((B[f"blue {m}"]["y"] - B[f"red {m}"]["y"])[np.isin(np.arange(9) % 3, BC)])); say(f"halos, pull of blue over red at equal star mass: link 0 {q(0.):.2f}, link {LINK} {q(LINK):.2f}, own star formation {q(None):.2f}")
        T = p.map(boxside, [(den, share, BASE, 11 + i, True, (i,)) for i in range(3)], 1)       # one line of sight each, another draw, taken as the sky
        for i, t in enumerate(T):
            asky = lambda k: {q_: dict(t[k0], j=t[k0]["j"]) for q_, k0 in k.items()}; r = [mean(asky(dict(all=k))["all"], B["all"])[:2] for k in ("all", "law canonical 2.0 all", "law alt 7.0 all")]; w = ratio(dict(blue=t[f"blue {LINK}"], red=t[f"red {LINK}"]), B, 0.); say(f"line of sight {i} taken as the sky: planted halos {X(*(2 * np.array(r[0])))}; law canonical 2 {X(*(2 * np.array(r[1])))}; law alt 7 {X(*(2 * np.array(r[2])))}; planted link {LINK} against link 0, blue over red {X(*w[:2])}")
    if a[0] == "read":
        S, den, share = skyside(a[1], BASE); B = boxes(den, share, BASE, DR, True, p); say(f"hosts {S['all']['hosts'].astype(int).tolist()}, companions {S['all']['pairs'].astype(int).tolist()}, of blue hosts {S['blue']['pairs'].astype(int).tolist()}"); r = report(a[1], S, B, say)
        for s in DR: b = boxes(den, share, BASE, (s,), False, p); m, e = mean(S["all"], b["all"])[:2]; say(f"   draw {s} alone: all {X(2 * m, 2 * e)}; blue over red (link {LINK}) {X(*ratio(S, b, LINK)[:2])}")
        json.dump(r, open(os.path.join(HERE, f"wfi4_{name}.json"), "w"), default=float)
    if a[0] == "rows":
        R = {"as graded": {}, "area 5 per cent smaller": dict(area=.95), "area 5 per cent larger": dict(area=1.05), "0.1 dex more star-mass scatter in the box": dict(noise=.1), "0.2 dex more": dict(noise=.2), "lone by 0 dex": dict(iso=0.), "lone by 0.3 dex": dict(iso=.3), "companions 30 to 150 kpc": dict(R1=150.), "companions 150 to 300 kpc": dict(R0=150.), "Wisconsin star masses": dict(native=True), "no lost close pairs in the box": dict(got=1.), "all close pairs lost": dict(got=0.), "redshift errors 0": dict(verr=0.), "redshift errors 30 km/s": dict(verr=30.), "spectra without a warning": dict(warn=True), "companions 0.2 dex heavier": dict(dlc=.2), "box at its own distance scale": dict(h=.678)}; k = list(R)
        for r, (m, e, c, n, w, w0) in zip(k, p.imap(row, [(a[1], dict(BASE, **R[x])) for x in k], 1)): say(f"{r}: all {X(m, e)}, chi-square {c:.1f} for {n}; blue over red {X(*w)} (link {LINK}), {X(*w0)} (own star formation)")
        S = skyside(a[1], dict(BASE, shift=6000.))[0]["all"]; T0 = skyside(a[1], BASE)[0]["all"]; say("destroyed on purpose, partners taken 6000 km/s away: net companions per host " + " ".join(f"{x:.3f}" for x in S["net"] / S["hosts"]) + " against " + " ".join(f"{x:.2f}" for x in T0["net"] / T0["hosts"]) + "; pairs " + " ".join(f"{x:.0f}" for x in S["pairs"]) + " against " + " ".join(f"{x:.0f}" for x in T0["pairs"]))
    p.close(); print(f"{time.time() - t0:.0f} s"); open(os.path.join(HERE, f"wfi4_{name}.out"), "w").write("\n".join(out) + "\n")
def row(z):
    nm, o = z; S, den, share = skyside(nm, o); B = pool_draws([boxside((den, share, o, s, False, (0, 1, 2))) for s in (1, 2)]); m, e, c, n = mean(S["all"], B["all"])[:4]; return 2 * m, 2 * e, c, n, ratio(S, B, LINK)[:2], ratio(S, B, None)[:2]
if __name__ == "__main__": main()
