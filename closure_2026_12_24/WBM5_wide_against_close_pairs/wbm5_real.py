#!/usr/bin/env python3
"""WBM5, the one reading of the real pairs (rules: FROZEN_CRITERIA.md). Run through wbm5_read.py real SHARED OUT.
Information only; kappa = 1/2 FITTED; footings never pooled."""
import json, os
import numpy as np
from wbm5_read import FOOTS, SYS, GAM, SETS, WB2, HERE, Lane, boot, logs, quant, word
CORNER = np.log([.6, 2.5, 8, 20])


def real(shared, out, fake=None):
    """fake: (gravity, sky number) reads a made-up sky in place of the real speeds, to try the program; its file goes to OUT."""
    K = Lane(shared, out); kn = json.load(open(os.path.join(HERE, "wbm5_known.json"))); J = {"checks before": kn["ok"]}; get = K.speeds if fake is None else lambda z, name="main": K.sky("known", z, fake[0])[fake[1]].astype(float); v = {z: get(z) for z in "UR"}; v2 = {z: get(z, "mass2") for z in "UR"}
    R = {(z, f, n): (logs(v[z], K.g[z, f, n])[0], boot(v[z], K.g[z, f, n])) for z in "UR" for f in FOOTS for n in SETS}
    val = lambda f, n: {z: R[z, f, n] for z in "UR"}

    # ---- the gate and the close-pair tests
    J["tests"] = {}
    for n in ("T1", "T2", "T3"):
        for votes in ("UR", "U", "R"):
            q = {f: K.joint(f, n=n, votes=votes, sysk=0, val=val(f, n)) for f in FOOTS}; J["tests"]["%s %s" % (n, votes)] = dict(ok=all(min(abs(x["zN"]), abs(x["zB"])) < 2 for x in q.values()), **q)
    gate = J["tests"]["T1 UR"]["ok"]; closeok = J["tests"]["T2 UR"]["ok"] and J["tests"]["T3 UR"]["ok"]

    # ---- the main ratio and its rows
    def row(data=None, n="main", **kw):
        z = {f: K.joint(f, n=n, val=data[f] if data else val(f, n), **kw) for f in FOOTS}; return dict(word=word(z), **z)
    m2 = {f: {z: (logs(v2[z], K.g[z, f, "main"])[0], R[z, f, "main"][1]) for z in "UR"} for f in FOOTS}
    J["main"] = row(); J["vote"] = {"shapes as published": row(case="published"), "no hidden stars": row(case="nohidden"), "hidden stars in 0.373": row(case="hidden373"), "slow hidden stars only": row(case="slow"), "orbit sizes one error steeper": row(case="steeper"),
        "near alone": row(votes="U"), "far alone": row(votes="R"), "S2, the whole spread": row(stat="S2"), "stricter limits": row(n="strict"), "partners from close lists": row(n="close"), "partners from both": row(n="both"), "second mass relation": row(m2)}
    J["shown"] = {"one shape, 1.35": row(case="one135"), "orbit sizes a^-1.6": row(case="size16"), "no systematic errors": row(sysk=0), "S2 with published shapes": row(stat="S2", case="published"), "S2 with one shape": row(stat="S2", case="one135"), "S2 near alone": row(stat="S2", votes="U"), "S2 far alone": row(stat="S2", votes="R")}
    J["deciles"] = {}
    for f in FOOTS:
        for z in "UR":
            _, C = K.disc(z, f); r = R[z, f, "main"][0]; a, b = (K.L("main", z, f, "main", h).mean(0) for h in "NB"); I = np.linalg.inv(C)
            J["deciles"]["%s %s" % (z, f)] = dict(real=r.round(3).tolist(), newton=a.round(3).tolist(), law=b.round(3).tolist(), error=np.sqrt(np.diag(C)).round(3).tolist(), chi2N=round(float((r - a) @ I @ (r - a)), 1), chi2B=round(float((r - b) @ I @ (r - b)), 1), of=9)
    skip = () if closeok else ("partners from close lists", "partners from both"); fr = [k for k, x in J["vote"].items() if k not in skip and x["word"] != J["main"]["word"]] + ([] if closeok else ["the test on close pairs"])
    J["word"] = "NO WORD (the test inside the test fails)" if not gate else "NO WORD (power or checks)" if not all(kn["ok"].values()) else J["main"]["word"] + ("; FRAGILE by " + ", ".join(fr) if fr else "")

    # ---- how wrong a guess would have to be
    S = json.load(open(os.path.join(WB2, "wbm2_shapes.json")))["all"]; cor, low = np.array(S["corners"]), np.linalg.cholesky(np.array(S["cov"])); draws = cor + np.random.default_rng(4).standard_normal((300, 4)) @ low.T
    AG, FG, FC = np.arange(0, 3.01, .5), np.array([0, .179, .373, 1.0]), ("nohidden", "main", "hidden373", "hidden1"); J["wrong guess"] = {}

    def solve(x, y, t):
        """where the curve y(x) reaches t; None if it never does on the grid."""
        for a in range(len(x) - 1):
            if (y[a] - t) * (y[a + 1] - t) <= 0 and y[a] != y[a + 1]:
                return round(float(x[a] + (t - y[a]) / (y[a + 1] - y[a]) * (x[a + 1] - x[a])), 2)
        return None
    for f in FOOTS:
        for z in "UR":
            g = K.g[z, f, "main"]; sep = np.log(np.concatenate([K.Z["%s_main|sep_kAU" % s] for s in (z, "c" + z)])); al = lambda i, w, c: float(np.average(np.interp(sep[g[i]], CORNER, c), weights=g[w])); aw, ap = al("ni", "nw", cor), al("di", "dw", cor)
            ed = float(np.std([al("ni", "nw", c) - al("di", "dw", c) for c in draws])); mid = lambda case, h, i, w: float(np.log(quant(K.sky(case, z, "N" if h == "N" else "B_" + f)[:64][:, g[i]], g[w], [.5])).mean())
            tN, tB = (float(K.L("main", z, f, "main", h)[:, 4].mean()) for h in "NB"); r = float(R[z, f, "main"][0][4]); d = dict(alpha_weak=round(aw, 2), alpha_partners=round(ap, 2), step=round(aw - ap, 2), step_error=round(ed, 2))
            for h, other, nm in (("N", tB, "Newton looks like the law"), ("B", tN, "the law looks like Newton")):
                c = [mid("alpha%.1f" % a, h, "ni", "nw") for a in AG]; q = [mid(x, h, "ni", "nw") for x in FC]; base = mid("main", h, "di", "dw"); own = tN if h == "N" else tB
                shift = own - (float(np.interp(aw, AG, c)) - base); y = np.array(c) - base + shift; yf = np.array(q) - base; yf += own - yf[1]                # tied to the main skies at their own guess
                pf = [mid(x, h, "di", "dw") for x in FC]; yp = q[1] - np.array(pf); yp += own - yp[1]
                a_ = solve(AG, y, other); d[nm] = dict(alpha_weak=a_, step=None if a_ is None else round(a_ - ap, 2), errors_away=None if a_ is None else round((a_ - aw) / ed, 1), hidden_share_weak=solve(FG, yf, other), hidden_share_partners=solve(FG, yp, other), range_of_ln_over_alpha=[round(float(y.min()), 3), round(float(y.max()), 3)], range_over_hidden_weak=[round(float(yf.min()), 3), round(float(yf.max()), 3)], tie=round(shift, 4))
                d["the pairs as read, with " + ("Newton" if h == "N" else "the law")] = dict(alpha_weak=solve(AG, y, r), hidden_share_weak=solve(FG, yf, r))
            J["wrong guess"]["%s %s" % (z, f)] = d

    # ---- pull or separation
    J["pull or separation"] = {}
    for kind in ("samesep", "samepull"):
        for f in FOOTS:
            m, tot = {}, 0
            for z in "UR":
                l, h = kind + "_light", kind + "_heavy"; r = R[z, f, l][0][4] - R[z, f, h][0][4]; bs = float((R[z, f, l][1][:, 4] - R[z, f, h][1][:, 4]).std(ddof=1)); sk = {q: (K.L(c, z, f, l, g_) - K.L(c, z, f, h, g_))[:, 4] for q, c, g_ in (("Newton", "main", "N"), ("pull", "main", "B"), ("separation", "seponly", "B"))}
                e = max(bs, float(sk["Newton"].std(ddof=1))); m[z] = (r, e, sk); tot += 1 / e ** 2
            w = {z: 1 / m[z][1] ** 2 / tot for z in m}; r = sum(w[z] * m[z][0] for z in m); e = tot ** -.5; t = {q: float(sum(w[z] * m[z][2][q].mean() for z in m)) for q in ("Newton", "pull", "separation")}; zz = {q: round((r - x) / e, 2) for q, x in t.items()}
            a, b = abs(zz["pull"]), abs(zz["separation"]); J["pull or separation"]["%s %s" % (kind, f)] = dict(T=round(r, 4), error=round(e, 4), skies={q: round(x, 4) for q, x in t.items()}, z=zz, near=[round(m["U"][0], 3), round(m["U"][1], 3)], far=[round(m["R"][0], 3), round(m["R"][1], 3)], word="FOLLOWS THE PULL" if a < 2 <= b else "FOLLOWS THE SEPARATION" if b < 2 <= a else "CANNOT TELL")
    json.dump(J, open(os.path.join(HERE, "wbm5.json") if fake is None else os.path.join(out, "fake_%s_%d.json" % fake), "w"), indent=1)

    line = lambda k, x: print("  %-32s %-20s" % (k, x.get("word", x.get("ok"))) + "   ".join("%s ln %+.4f sky %+.4f/%+.4f zN %+.2f zB %+.2f A %+.2f+-%.2f" % (f[:3], x[f]["ln"], x[f]["skyN"], x[f]["skyB"], x[f]["zN"], x[f]["zB"], x[f]["A"], x[f]["eA"]) for f in FOOTS))
    print("checks before", J["checks before"]); print("tests (statistics and shapes only)"); [line(k, x) for k, x in J["tests"].items()]; line("MAIN", J["main"]); print("   ", J["main"]["canonical"], "\n   ", J["main"]["alt"])
    print("voting rows"); [line(k, x) for k, x in J["vote"].items()]; print("shown, no vote"); [line(k, x) for k, x in J["shown"].items()]
    for q in ("deciles", "wrong guess", "pull or separation"):
        print(q); [print("  ", k, x) for k, x in J[q].items()]
    print("WORD:", J["word"])
