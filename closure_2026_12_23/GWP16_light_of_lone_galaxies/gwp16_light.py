"""GWP16: the light of lone galaxies against the final law's own halos (FROZEN_CRITERIA.md). python3 -W ignore -B gwp16_light.py known | grade -> gwp16_<mode>.out (grade also .json)
known: the four known answers, the sabotage among them; grade: refuses to run unless they pass. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True; mode = sys.argv[1]; from gwp16_lib import *; LG = []
def P(s=""): print(s, flush=True); LG.append(s)
if mode == "known":
    ok = []; t = lambda c, s: (ok.append(bool(c)), P(("PASS " if c else "FAIL ") + s))
    for c in (150., 1000.):
        for ft in FT:
            a0 = A0K[ft]; M = 1e11; e = np.geomspace(.05, c, 6001); mt = M * (1 + np.sqrt(1 + 4 * a0 * e * e / (GK * M))) / 2 - M; r = np.sqrt(e[1:] * e[:-1]); f = light(r, np.diff(mt), M, False, RM); w = lawcut([11.], ft, c)[0]; q = ring(f[None])[0][2:] / w[2:]; t(np.abs(q - 1).max() < .03, "(1) the law's mass cut at %.0f kpc, in shells, over WLS1's rings, %s: %s" % (c, ft, " ".join("%.3f" % x for x in q)))
    F = Field(); m = F.tm(); np.save(B16 + "/tm.npy", m)
    B = F.sums(WG.names("canonical")); r = WG.main(B, m); t(abs(r["near"] - 1.191) < .01 and abs(r["far"] - .440) < .01 and abs(r["Q"] - .37) < .01 and abs(r["eQ"] - .10) < .01, "(2) WLS1's repaired reading: near %.3f +- %.3f, far %.3f +- %.3f, far over near %.3f +- %.3f, ordinary halo %.2f" % (r["near"], r["en"], r["far"], r["ef"], r["Q"], r["eQ"], r["h"]))
    for ft in FT: a, b = np.load("%s/%s_%g_%g_%g.npz" % (B16, ft, 1e11, 20., .5)), json.load(open(os.path.join(B16, "..", "gwp14", "gal", "%s_1e+11_1_main.json" % ft))); t(abs(a["worst"] - b["worst"]) < 1e-6, "(3) X 20, growth 0.5, 1e11 Msun, %s: worst miss %+.6f, GWP14's voting run %+.6f" % (ft, a["worst"], b["worst"]))
    t(r["L"] <= -3, "(4) SABOTAGE refused: the law's halo run on to 1 Mpc, shape %+.1f errors" % r["L"]); P("ALL PASS" if all(ok) else "%d FAIL" % (len(ok) - sum(ok)))
if mode == "grade":
    assert "ALL PASS" in open(os.path.join(HERE, "gwp16_known.out")).read(); F = Field(); m = F.tm(); J = {}; both = (0, 1)
    V = {"": ("", AS, None), "growth 0.5 alone": ("", (.5,), None), "growth 1 alone": ("", (1.,), None), "mean density not taken off": ("nomean", AS, None), "runs of 1e10 Msun for all": ("", AS, 0), "runs of 1e11 Msun for all": ("", AS, 1)}
    for ft in FT:
        M = 10 ** lawmass(F.s, ft); tb = {o: runs(ft, o) for o in ("", "nomean")}; base = WG.names(ft); mine = []
        for v, (o, aa, only) in V.items():
            for X in XS: k = "run %s %g %s" % (ft, X, v); F.T[k] = F.spread(lens(tb[o], M, X, aa, only)); mine.append(k)
        col = lambda v, X: len(base) + list(V).index(v) * len(XS) + XS.index(X); S_ = {"": F.sums(base + mine), "KiDS alone": F.sums(base + mine, skies=SKY[:1]), "DECADE alone": F.sums(base + mine, skies=SKY[1:])}
        on = {X: [bool((np.abs(z["d"][z["rr"] <= z["R"] / 2 * 1.0001]) <= .1).all()) for a in AS for z in [np.load("%s/%s_%g_%g_%g.npz" % (B16, ft, 1e11, X, a))]] for X in XS}
        def read(B, s, v=""):
            """shape of the sample s, height of both samples together; per X the errors from the run"""
            g = lambda s: jack(lambda x: np.r_[heights(x, m, s, bfit(x, s), 0, ALL, (NEAR, OUT))], B); a, e, c = g(s); n, en, _ = g(both); t = lambda s, k, r: (lambda q: (m[None] * q[..., 7 + k])[..., slice(*r)].sum() / (m[None] * q[..., 7])[..., slice(*r)].sum())(B.sum(0)[list(s)]); o = {}
            for X in XS: k = col(v, X); h = t(s, k, OUT) / t(s, k, NEAR); N = t(both, k, NEAR); o[X] = dict(shape=h, height=N, zs=(a[1] - h * a[0]) / np.hypot(np.sqrt(c[1, 1] - 2 * h * c[0, 1] + h * h * c[0, 0]), SYS), zh=(n[0] - N) / np.hypot(en[0], .12))
            return o, (a[1] / a[0], n[0], en[0])
        def word(o):
            for lim, w in ((2, "THE LIGHT ALLOWS IT"), (3, "STRAINED")):
                if any(all(on[X]) and abs(q["zs"]) < lim and abs(q["zh"]) < lim for X, q in o.items()): return w
            return "REFUSED"
        def window(o, lim=2): x = np.linspace(np.log(XS[0]), np.log(XS[-1]), 2000); y = [np.interp(x, np.log(XS), [o[X][k] for X in XS]) for k in ("zs", "zh")]; i = (np.abs(y[0]) < lim) & (np.abs(y[1]) < lim); return "%.1f to %.1f" % (np.exp(x[i].min()), np.exp(x[i].max())) if i.any() else "none"
        o, d = read(S_[""], (0,)); w = word(o); P("\n[%s] sky: far over near %.2f (new lone galaxies), near light %.2f +- %.2f of the law's by spin (new and old)" % (ft, *d)); P("  supply X | far over near | errors | near over the law's | errors | law holds from 2 kpc to R/2, both growths | farthest radius on the law, 1e11 Msun, growth 0.5 and 1, of R; pull there over a0, against 1/X")
        for X in XS:
            q = o[X]; e = []
            for a in AS: z = np.load("%s/%s_%g_%g_%g.npz" % (B16, ft, 1e11, X, a)); b = np.flatnonzero(np.abs(z["d"]) > .1); j = (b[0] - 1) if len(b) else len(z["rr"]) - 1; e.append("%.0f of %.0f kpc, %.3f" % (z["rr"][max(j, 0)], z["R"], z["g"][max(j, 0)] / A0K[ft]))
            P("  %8g | %.2f | %+.1f | %.2f | %+.1f | %s | %s; %.3f" % (X, q["shape"], q["zs"], q["height"], q["zh"], "yes" if all(on[X]) else "no", ", ".join(e), 1 / X))
        ch = []; P("  window of X at 2 errors %s, at 3 errors %s" % (window(o), window(o, 3)))
        for n_, B, s, v in [("old lone galaxies alone", "", (1,), ""), ("both together", "", both, ""), ("KiDS alone", "KiDS alone", (0,), ""), ("DECADE alone", "DECADE alone", (0,), "")] + [(v, "", (0,), v) for v in V if v]: x, dd = read(S_[B], s, v); y = word(x); ch += [n_] * (y != w); P("     %-28s sky %.2f, near %.2f +- %.2f; shape errors %s; height errors %s; window %s; %s" % (n_, *dd, " ".join("%+.1f" % x[X]["zs"] for X in XS), " ".join("%+.1f" % x[X]["zh"] for X in XS), window(x), y if y != w else "="))
        t = S_[""].sum(0)[list(both)]; sm = [(m[None] * t[..., 7 + 1])[..., slice(*r)].sum() / (m[None] * t[..., 7])[..., slice(*r)].sum() for r in (NEAR, OUT)]; hh = [o[X]["height"] for X in XS]; P("  beside: simulated halos of these galaxies bend %.2f near and %.2f far of the law's light; near that is a supply of %s" % (*sm, "%.0f" % np.exp(np.interp(sm[0], hh, np.log(XS))) if sm[0] <= max(hh) else "over 60"))
        P("  THE WORD [%s]: %s%s" % (ft, w, " [FRAGILE: %s]" % ", ".join(ch) if ch else ", no row changes it")); J[ft] = dict(word=w, fragile=ch, window=window(o), rows={str(X): q for X, q in o.items()}, on={str(X): on[X] for X in XS})
    json.dump(J, open(os.path.join(HERE, "gwp16_grade.json"), "w"), indent=1)
P("GWP16; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "gwp16_%s.out" % mode), "w").write("\n".join(LG) + "\n")
