#!/usr/bin/env python3
"""NCZ1 second program: attacks on its own result, made after the word. No votes.
  python3 -B attack_b.py 1..6     one attack each, text kept in _external_data/ncz1b_attack_<k>.txt
  python3 -B attack_b.py join     attack_b.out
NCZ1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math; sys.dont_write_bytecode = True
import numpy as np, ncz1b as N
L = N.L; FOOT = "canonical"; LAW = N.lines(); N.sealed()
def zone(C, flip=False, rad=2.):
    """companions near a neighbour in place and speed: inside rad halo radii and 3 spreads"""
    P = C.P; k = (P["X"] < rad) & (np.abs(C.c["dv"][P["i"]] - P["dv"]) < 3 * P["sg"]); o = np.zeros(P["n"], bool); o[P["i"][k]] = True; return o
def lone_to(h, c, nb):
    """distance (kpc) to the nearest galaxy within 1,000 km/s that breaks loneliness, for hosts lone to 300 kpc"""
    r = np.full(len(h["mb"]), np.inf); k = np.abs(nb["dv"]) < 1000; np.minimum.at(r, nb["h"][k], np.hypot(nb["x"], nb["y"])[k]); return r
def a1(say):
    say("1. The drift with loneliness. Hosts lone to 300 kpc and parts of them; all slopes from the same 100 redraws of hosts and 100 of cubes")
    h, c, nb = N.real(lone=300.); far = lone_to(h, c, nb); cuts = (300., 500., 700., 1000., 1500.); S = []
    for r in cuts: C = N.Case(h, c, nb, FOOT, sel=far[c["h"]] >= r); fs, ps, b, own, ks = C.fits(tol=1e-5); S.append((C, fs, ps, b, ks))
    rng = np.random.default_rng(1); out = {}
    for lab in ("hosts", "cubes"):
        g = np.arange(len(h["mb"])) if lab == "hosts" else np.unique(np.floor(h["U"] * h["D"][:, None] / 40.).astype(int), axis=0, return_inverse=True)[1].ravel(); B = []
        for _ in range(100): w = rng.poisson(1, g.max() + 1)[g].astype(float); B.append([[f.run(w[C.c["h"]][k])[f.nb] for f, k in zip(fs, ks)] for C, fs, ps, b, ks in S])
        out[lab] = np.array(B)
    big = lambda f: max(float(np.std(f(v))) for v in out.values())
    for a, r in enumerate(cuts): b = S[a][3]; say(f"   lone to {r:5.0f} kpc: {len(S[a][0].c['h']):6d} companions; before {b[0]:+.4f} +- {big(lambda v: v[:, a, 0]):.4f}, neighbours' part in {b[1]:+.4f} +- {big(lambda v: v[:, a, 1]):.4f}, twice as near {b[2]:+.4f} +- {big(lambda v: v[:, a, 2]):.4f}; amplitudes {np.exp(S[a][2][1][-3:]).round(2)}, share {S[a][1][1].share(S[a][2][1]).mean():.3f}")
    for i, j in ((0, 1), (0, 3), (1, 3), (1, 4)):
        d = [S[j][3][m] - S[i][3][m] for m in range(3)]; e = [big(lambda v: v[:, j, m] - v[:, i, m]) for m in range(3)]; q = (d[0] - d[1], big(lambda v: (v[:, j, 0] - v[:, i, 0]) - (v[:, j, 1] - v[:, i, 1]))); say(f"   from {cuts[i]:.0f} to {cuts[j]:.0f} kpc the slope climbs by: before {d[0]:+.4f} +- {e[0]:.4f}, with the part {d[1]:+.4f} +- {e[1]:.4f}, twice as near {d[2]:+.4f} +- {e[2]:.4f}; taken away by the part {q[0]:+.4f} +- {q[1]:.4f}")
    say("   between 300 and 500 kpc alone:"); C = N.Case(h, c, nb, FOOT, sel=far[c["h"]] < 500); fs, ps, b, _, ks = C.fits(tol=1e-5); e = N.errs(N.redraw(C, fs, ks, rng, 60), 1); say(f"     {len(C.c['h'])} companions, before {b[0]:+.4f}, with the part {b[1]:+.4f} +- {e[0]:.4f} (step {b[1] - b[0]:+.4f} +- {e[1]:.4f}), amplitudes {np.exp(ps[1][-3:]).round(2)}")
    C = N.Case(h, c, nb, FOOT, sel=(far[c["h"]] >= 500) & (far[c["h"]] < 1000)); fs, ps, b, _, ks = C.fits(tol=1e-5); e = N.errs(N.redraw(C, fs, ks, rng, 60), 1); say(f"   nearest at 500 to 1,000 kpc: {len(C.c['h'])} companions, before {b[0]:+.4f}, with the part {b[1]:+.4f} +- {e[0]:.4f} (step {b[1] - b[0]:+.4f} +- {e[1]:.4f}), amplitudes {np.exp(ps[1][-3:]).round(2)}")
def a2(say):
    say("2. Counts alone: companions near a neighbour in place and speed (2 halo radii, 3 spreads), less those near the same neighbours turned through the host. No fit")
    h, c, nb = N.real(); C = N.Case(h, c, nb, FOOT); T = N.Case(h, c, nb, FOOT, dict(N.N0, flip=True)); g = C.grp; i = c["h"]; n = len(h["mb"]); rng = np.random.default_rng(2)
    for rad in (1., 2., 4.):
        a, b = zone(C, rad=rad), zone(T, rad=rad); d = a.astype(float) - b; t = []
        for k in range(3): m = np.bincount(i[g == k], minlength=n).astype(float); s = np.bincount(i[g == k], d[g == k], minlength=n); W = rng.poisson(1, (400, n)); v = (W @ s) / (W @ m); t.append((d[g == k].mean(), v.std(), a[g == k].mean(), b[g == k].mean()))
        say(f"   inside {rad:.0f} radii: gas-poor / usual / gas-rich, share in zones {[round(float(v[2]), 3) for v in t]}, turned {[round(float(v[3]), 3) for v in t]}, difference " + ", ".join(f"{v[0]:+.4f} +- {v[1]:.4f}" for v in t) + f"; gas-poor less gas-rich {t[0][0] - t[2][0]:+.4f} +- {math.hypot(t[0][1], t[2][1]):.4f}")
    say("   companions' speed less the neighbour's, in its spreads, companions inside 1 / 1 to 2 / 2 to 4 radii; real less turned, per bin 0-1, 1-2, 2-3, 3-5, 5-8 spreads")
    for lo, hi in ((0, 1), (1, 2), (2, 4)):
        R = []
        for Q in (C, T): P = Q.P; k = (P["X"] >= lo) & (P["X"] < hi); R.append(np.histogram(np.abs(c["dv"][P["i"][k]] - P["dv"][k]) / P["sg"][k], [0, 1, 2, 3, 5, 8])[0])
        say(f"     {lo} to {hi} radii: real {R[0].tolist()}, turned {R[1].tolist()}, difference {(R[0] - R[1]).tolist()}")
def other(C, r):
    """the same neighbours, the same speeds, another profile"""
    from scipy.special import erf
    P = C.P; g = C.sg * 2 ** .5; C.r = r / C.T[P["i"]]; C.Q = np.bincount(P["i"], C.r * .5 * (erf((C.win - P["dv"]) / g) + erf((C.win + P["dv"]) / g)), P["n"]); C.base = None; return C
def a3(say):
    say("3. Is it the neighbours' companions, or the crowd that moves with the neighbours? The third part with other profiles, same speeds")
    h, c, nb = N.real(); q = dict(N.N0, cut=12.); C = N.Case(h, c, nb, FOOT, q); P = C.P; w = 10 ** (.5 * (P["lh"] - 12)); rng = np.random.default_rng(3); X = P["X"]
    prof = {"inside 1 radius only": w * N.nfw2(X, 4.) / P["R2"] ** 2 * (X < 1), "inside 2 radii only": w * N.nfw2(X, 4.) / P["R2"] ** 2 * (X < 2), "main: inside 4 radii": w * N.nfw2(X, 4.) / P["R2"] ** 2 * (X < 4), "only 4 to 12 radii, flat (no companions of theirs there)": (X >= 4) / 4e4, "flat inside 12 radii": (X < 12) / 4e4}
    for lab, r in prof.items():
        other(C, r); fs, ps, b, _, ks = C.fits(tol=1e-5, check=False); f = lambda f, p: f.f(p, f.w)[0]; e = N.errs(N.redraw(C, fs, ks, rng, 50), 1, line=False); sh = fs[1].share(ps[1]); say(f"   {lab:58s}: slope {b[1]:+.4f} +- {e[0]:.4f}, less before {b[1] - b[0]:+.4f} +- {e[1]:.4f}; ln L gained {f(fs[0], ps[0]) - f(fs[1], ps[1]):.1f}; share by gas third {[round(float(sh[C.grp == k].mean()), 3) for k in range(3)]}; one floor share left {np.mean((1 / (1 + np.exp(-ps[1][fs[1].nb + 1:fs[1].nb + 1 + fs[1].nc])))[fs[1].c]):.3f} (before {np.mean((1 / (1 + np.exp(-ps[0][fs[0].nb + 1:])))[fs[0].c]):.3f})")
def a4(say):
    say("4. Companions sorted by how much a neighbour can reach their PLACE (weight Q: places and neighbours' speeds only, the companion's own speed does not enter). The old fit in each part")
    h, c, nb = N.real(); C = N.Case(h, c, nb, FOOT); Q = C.Q; m = np.median(Q[Q > 0]); rng = np.random.default_rng(4); K = {"no neighbour's halo reaches (Q = 0)": Q == 0, "Q below its middle": (Q > 0) & (Q < m), "Q above its middle": Q >= m, "Q in the upper tenth": Q >= np.quantile(Q, .9), "all but the upper tenth": Q < np.quantile(Q, .9), "all but the upper quarter": Q < np.quantile(Q, .75)}
    def go(k, lab):
        D = N.Case(h, c, nb, FOOT, sel=k); fs, ps, b, _, ks = D.fits(tol=1e-5, check=False); e = max(float(v[:, 0].std()) for v in N.redraw(D, fs[:1], ks[:1], rng, 60).values()); say(f"   {lab:42s}: {int(k.sum()):6d} companions, slope {b[0]:+.4f} +- {e:.4f}, the law's miss {(b[0] - LAW[0]) / math.hypot(e, N.LAWERR):+.1f}; with the part in {b[1]:+.4f}")
    [go(k, lab) for lab, k in K.items()]
    say("   the half of the sky towards the nearest big neighbour (within 1,500 km/s) and the half away from it")
    k = np.abs(nb["dv"]) < 1500; r = np.hypot(nb["x"], nb["y"]) / N.r200(N.lhalo(nb["lm"])); o = np.lexsort((r[k], nb["h"][k])); I = nb["h"][k][o]; f = np.r_[True, I[1:] != I[:-1]]; ux, uy = np.full(len(h["mb"]), np.nan), np.full(len(h["mb"]), np.nan); ux[I[f]], uy[I[f]] = nb["x"][k][o][f], nb["y"][k][o][f]; s = c["px"] * ux[c["h"]] + c["py"] * uy[c["h"]]; go(s > 0, "towards"); go(s < 0, "away"); go(np.isnan(s), "hosts with no such neighbour")
    g = C.grp; say(f"   companions towards / away by gas third: {[(int((s[g == k] > 0).sum()), int((s[g == k] < 0).sum())) for k in range(3)]}")
def a5(say):
    say("5. Made-up speeds with the share this sky asks for: which world gives the slopes seen (before, with the part, twice as near)? 16 skies each")
    h, c, nb = N.real(); C = N.Case(h, c, nb, FOOT); S = N.Made(C); M = json.load(open(N.STORE + "read_main.json"))[FOOT]; A = np.array(M["amp"])[C.grp]; p = A * C.Q / (1 + A * C.Q); A1 = np.full(len(p), .9); p1 = A1 * C.Q / (1 + A1 * C.Q); x = S.x; rng = np.random.default_rng(5); say(f"   seen: {M['before']:+.4f}, {M['b']:+.4f}, {M['check']['b']:+.4f}")
    for lab, y, q in (("the law, share as fitted", S.law, p), ("the law, the same share round all", S.law, p1), ("slope -0.055 of another cause, share as fitted", S.law - .055 * (x - x.mean()), p), ("slope -0.055 of another cause, the same share round all", S.law - .055 * (x - x.mean()), p1), ("halos by star mass (Moster), share as fitted", S.mos, p)):
        B, Am = [], []
        for _ in range(16): dv, _n = S.sky(y, q, rng); o = C.fits(dv); B.append(o[2]); Am.append(np.exp(o[1][1][-3:]))
        B = np.array(B); say(f"   {lab:56s}: before {B[:, 0].mean():+.4f}, part {B[:, 1].mean():+.4f}, twice as near {B[:, 2].mean():+.4f}; scatter {B.std(0).round(4)}, of the step {(B[:, 1] - B[:, 0]).std():.4f}, {(B[:, 2] - B[:, 0]).std():.4f}; amplitudes back {np.median(Am, 0).round(2)}")
def a6(say):
    say("6. Neighbours, one thing at a time (canonical; 50 redraws)"); rng = np.random.default_rng(6)
    def go(lab, C): fs, ps, b, _, ks = C.fits(tol=1e-5); r = N.redraw(C, fs, ks, rng, 50); e, q = N.errs(r, 1), N.errs(r, 2); a = np.exp(ps[1][-3:]); sh = fs[1].share(ps[1]); say(f"   {lab:52s}: n {len(C.c['h']):6d} before {b[0]:+.4f}, part {b[1]:+.4f} +- {e[0]:.4f} (step {b[1] - b[0]:+.4f} +- {e[1]:.4f}), twice as near {b[2]:+.4f} +- {q[0]:.4f}; amplitudes {a.round(2)}, shares {[round(float(sh[C.grp == k].mean()), 3) for k in range(3)]}")
    h, c, nb = N.real(); H, Z, t = L.tables(); lh = N.lhalo(nb["lm"])
    go("as in the main reading", N.Case(h, c, nb, FOOT))
    for lab, k in (("only neighbours with halos above 10^13", lh > 13), ("only neighbours with halos below 10^13", lh <= 13), ("only neighbours within 1,000 km/s", np.abs(nb["dv"]) < 1000), ("only neighbours beyond 1,000 km/s", np.abs(nb["dv"]) >= 1000)): go(lab, N.Case(h, c, {q: v[k] for q, v in nb.items()}, FOOT))
    h2, c2, nb2 = N.real(dict(N.N0, unlisted=10.2)); un = ~np.isfinite(Z["lm"][nb2["j"]]); go("neighbours without a listed mass alone, as 10^10.2", N.Case(h2, c2, {q: v[un] for q, v in nb2.items()}, FOOT, dict(N.N0, unlisted=10.2)))
    d = (Z["bits"][c["j"]] & 10) > 0; go("companions in DESI", N.Case(h, c, nb, FOOT, sel=d)); go("companions not in DESI", N.Case(h, c, nb, FOOT, sel=~d)); m = h["mb"][c["h"]]; go("ordinary mass below 10^10.5", N.Case(h, c, nb, FOOT, sel=m < 10.5)); go("ordinary mass above 10^10.5", N.Case(h, c, nb, FOOT, sel=m >= 10.5))
if __name__ == "__main__":
    a = sys.argv[1]
    if a == "join":
        t = ["NCZ1 second program, attacks after the word. No votes. Canonical; alt gives the same slopes to 0.0001.\n"] + [open(N.STORE + f"attack_{k}.txt").read() for k in range(1, 7)]; open(os.path.join(N.MYDIR, "attack_b.out"), "w").write("\n".join(t) + N.LAST + "\n")
    else: log = []; say = lambda *v: (print(*v, flush=True), log.append(" ".join(map(str, v)))); globals()["a" + a](say); open(N.STORE + f"attack_{a}.txt", "w").write("\n".join(log) + "\n")
