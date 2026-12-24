#!/usr/bin/env python3
"""WBM6 part B: what do the clean and the dirty pairs say about the pull (rules: FROZEN_CRITERIA.md)? Written before gamma of either half was read.
  python3 -B wbm6_clean.py known OUT           K1 (skies), K3, K4 from made-up skies only      -> wbm6_clean_known.json
  python3 -B wbm6_clean.py real SHARED OUT     the real pairs                                  -> wbm6_clean.json
Fixed here: a sample votes only if its speed scale lies in 0.95 to 1.05 (WBM2's rule); the error of D holds the scatter of the made-up skies and the systematic error once.
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
import wbm6_sky as K
X, V, W, T3 = K.X, K.V, K.W, K.T3; FOOTS, SYS = X.FOOTS, X.SYS; HERE = K.HERE; ENDS = ("none", "all")


def skies(out, case):
    J = json.load(open(os.path.join(out, "skyB_%s.json" % case.replace(" ", "_")))); G = {}
    for k, v in J.items():
        s, g = k.split("|"); v = sorted(v, key=lambda x: x["k"])
        for h in v[0]["g"]:
            for f in v[0]["g"][h]:
                a = np.array([x["g"][h][f] for x in v]); G[s, g[0] if f != "fast" else g, h, f] = a if f == "fast" else a[:, 0]
    return G


def side(g, S, half, f, votes, k=1.0):
    """distance from Newton's and from the law's skies in errors, and the share of the boost with its error."""
    (rn, en, sn), (rb, eb, sb) = (V.joint({s: g[s] for s in votes}, {s: S[s, h, half, f] for s in votes}, f, votes, k) for h in "NB"); gap = rn - rb; return dict(zN=round(float(rn / en), 2), zB=round(float(rb / eb), 2), share=round(float(rn / gap), 3), error=round(float(en / abs(gap)), 3), apart=round(float(gap / max(en, eb)), 2))


def one(z):
    a, b = abs(z["zN"]), abs(z["zB"]); return V.word({f: z for f in FOOTS})


def merge(words):
    a, b = words
    if a == b:
        return a
    d = lambda w: "N" if "NEWTON" in w else "B" if "BOOST" in w else "-"
    if d(a) == d(b) != "-":
        return a if a.startswith("LEANS") else b
    return "CANNOT TELL"


def known(out):
    J = {}; ref = json.load(open(os.path.join(T3.HERE, "wbm3_sky.json")))["a: measured law, measured shapes"]["skies"]; S = {c: skies(out, c) for c in ("mix none", "mix all 2", "test none", "test all 2")}; d = {k: round(float(S["mix none"][k.split()[0], k.split()[1], "everything", k.split()[2]].mean() - v), 4) for k, v in ref.items()}
    J["K1 skies against WBM3"] = dict(differences=d, ok=all(abs(v) < .02 for v in d.values())); J["K3"] = {}; ok = True
    for e, c in (("none", "mix none"), ("all", "mix all 2")):
        for h, zz in (("N", "zN"), ("B", "zB")):
            for f in FOOTS:
                T = {s: S["test " + c[4:]][s, h, "2 clean", f] for s in "UR"}; z = [side({s: T[s][i] for s in "UR"}, S[c], "2 clean", f, "UR") for i in range(len(T["U"]))]; m = float(np.mean([q[zz] for q in z])); J["K3"]["removes %s, true %s, %s" % (e, {"N": "Newton", "B": "law"}[h], f)] = dict(mean=round(m, 2), scatter=round(float(np.std([q[zz] for q in z], ddof=1)), 2), share=round(float(np.mean([q["share"] for q in z])), 3)); ok &= abs(m) < .5
                J.setdefault("K4 apart", {})["%s %s" % (e, f)] = z[0]["apart"]
    J["K3 ok"] = bool(ok); J["K4 ok"] = all(v >= 2 for v in J["K4 apart"].values()); json.dump(J, open(os.path.join(HERE, "wbm6_clean_known.json"), "w"), indent=1); print(json.dumps(J, indent=1))


def real(shared, out):
    Z = np.load(os.path.join(shared, "pairs.npz")); D = np.load(os.path.join(out, "signs.npz")); X.H.models(); G, FC, J = {}, {}, {}
    for s in "UR":
        gN, vt = W.arr({k: Z["%s_main|%s" % (s, k)] for k in W.COLS}); d = {c: D["%s_dirty_%s" % (s, c)] for c in K.CUTS}; parts = {"everything": np.ones(len(vt), bool)}
        for c in K.CUTS:
            parts[c + " clean"], parts[c + " dirty"] = ~d[c], d[c]
        for h, m in parts.items():
            G[s, h] = X.gammas(gN[m], vt[m], 32); FC[s, h] = int((vt[m] > K.FAST).sum()); print("%s %-11s %6d pairs, %4d fast   " % (s, h, m.sum(), FC[s, h]) + "   ".join("%s %.4f (scale %.3f)" % (f, *G[s, h][f]) for f in FOOTS))
        J["values " + s] = {h: dict(pairs=int(m.sum()), fast=FC[s, h], **{f: [round(x, 4) for x in G[s, h][f]] for f in FOOTS}) for h, m in parts.items()}
    want = {"U": (1.0710, 1.1033), "R": (1.0437, 1.0310)}; J["K1"] = all(abs(G[s, "everything"][f][0] - w) < .003 for s in want for f, w in zip(FOOTS, want[s])); print("K1, known values of all pairs come back:", J["K1"]); S = {c: skies(out, c) for c in K.BC}

    def read(half, kind="mix", cut="2", only="UR", k=1.0):
        r = {}
        for e in ENDS:
            c = "f0" if kind == "f0" else "%s none" % kind if e == "none" else "%s all %s" % (kind, cut); h = cut + " " + half; r[e] = {}
            for f in FOOTS:
                v = [s for s in only if .95 <= G[s, h][f][1] <= 1.05]; r[e][f] = dict(votes="".join(v), **side({s: G[s, h][f][0] for s in v}, S[c], h, f, v, k)) if v else dict(votes="", zN=np.nan, zB=np.nan, share=np.nan, error=np.nan, apart=0)
        q = {e: V.word(r[e]) for e in ENDS}; pf = {f: merge([one(r[e][f]) for e in ENDS]) for f in FOOTS}; return dict(word=merge(list(q.values())), ends=q, by_footing=pf, **r)

    def line(nm, r):
        print("  %-36s %-18s" % (nm, r["word"]) + " | ".join("removes %-4s " % e + "  ".join("%s zN %+.2f zB %+.2f share %+.2f +- %.2f" % (f[:3], r[e][f]["zN"], r[e][f]["zB"], r[e][f]["share"], r[e][f]["error"]) for f in FOOTS) for e in ENDS))
    rows = {"near alone": dict(only="U"), "far alone": dict(only="R"), "published shapes": dict(kind="published"), "orbit sizes one error steeper": dict(kind="steeper"), "hidden stars 0.373": dict(kind="373"), "slow hidden stars": dict(kind="slow"), "no hidden stars": dict(kind="f0"),
            "cut at 1.5 widths": dict(cut="1.5"), "cut at 3 widths": dict(cut="3"), "RUWE above 1.1 alone": dict(cut="ruwe"), "systematic errors doubled": dict(k=2.0)}
    for half in ("clean", "dirty"):
        J[half] = dict(main=read(half), rows={k: read(half, **v) for k, v in rows.items()}); print("\n%s pairs" % half); line("MAIN", J[half]["main"]); [line(k, v) for k, v in J[half]["rows"].items()]
    m = J["clean"]["main"]; K4 = all(m[e][f]["apart"] >= 2 for e in ENDS for f in FOOTS); fr = [k for k, v in J["clean"]["rows"].items() if v["word"] != m["word"]]; J["K4"], J["fragile_by"] = K4, fr; J["word"] = (m["word"] if K4 else "NO WORD (K4)") + ("; FRAGILE by " + ", ".join(fr) if fr else ""); print("\nWORD:", J["word"], "  by footing", m["by_footing"])
    # the comparison of the halves, against skies with no hidden stars
    J["comparison"] = {}
    for cut in K.CUTS:
        for f in FOOTS:
            q = {}; h = lambda x: cut + " " + x
            for s in "UR":
                F = S["f0"]; mN, mB = ({x: F[s, g, h(x), f].mean() for x in ("clean", "dirty")} for g in "NB"); sh = lambda x, g: (g - mN[x]) / (mB[x] - mN[x]); d = sh("dirty", G[s, h("dirty")][f][0]) - sh("clean", G[s, h("clean")][f][0]); sk = sh("dirty", F[s, "N", h("dirty"), f]) - sh("clean", F[s, "N", h("clean"), f])
                sy = SYS[s][f] / (mB["clean"] - mN["clean"]); pr = {k: float(sh("dirty", S[k][s, "N", h("dirty"), f].mean()) - sh("clean", S[k][s, "N", h("clean"), f].mean())) for k in (("mix all " + cut,) + (("373 all 2", "slow all 2") if cut == "2" else ()))}
                q[s] = dict(clean=float(sh("clean", G[s, h("clean")][f][0])), dirty=float(sh("dirty", G[s, h("dirty")][f][0])), D=float(d), stat=float(sk.std(ddof=1)), sys=float(sy), made=pr)
            w = {s: 1 / (q[s]["stat"] ** 2 + q[s]["sys"] ** 2) for s in q}; t = sum(w.values()); w = {s: v / t for s, v in w.items()}; D_ = sum(w[s] * q[s]["D"] for s in q); st = np.sqrt(sum((w[s] * q[s]["stat"]) ** 2 for s in q)); e = np.hypot(st, sum(w[s] * q[s]["sys"] for s in q)); mk = {k: round(sum(w[s] * q[s]["made"][k] for s in q), 2) for k in q["U"]["made"]}
            wd = "DIRTY FASTER" if D_ > 2 * e else "CLEAN FASTER" if D_ < -2 * e else "NO DIFFERENCE SEEN"; J["comparison"]["cut %s, %s" % (cut, f)] = dict(word=wd, D=round(float(D_), 2), error=round(float(e), 2), statistical=round(float(st), 2), made_if_hidden_all_in_dirty=mk, could_show={k: bool(v > 2 * e) for k, v in mk.items()}, near={k: v if k == "made" else round(v, 2) for k, v in q["U"].items()}, far={k: v if k == "made" else round(v, 2) for k, v in q["R"].items()}); print("cut %-4s %-9s %-20s D = %+.2f +- %.2f (statistical %.2f)   made-up, all hidden stars in the dirty pairs: %s   near %.2f / %.2f, far %.2f / %.2f (clean / dirty)" % (cut, f, wd, D_, e, st, mk, q["U"]["clean"], q["U"]["dirty"], q["R"]["clean"], q["R"]["dirty"]))
    print("\nfast pairs (above 1.2): real, and in made-up skies without hidden stars (Newton / canonical law / alt law), with all of the mix or of the slow ones in the dirty pairs (Newton)"); J["fast"] = {}
    for s in "UR":
        for h in ("2 clean", "2 dirty"):
            r = dict(real=FC[s, h], **{g: round(float(S["f0"][s, g, h, "fast"].mean()), 1) for g in X.GRAV}, **{k: round(float(S[k][s, "N", h, "fast"].mean()), 1) for k in ("mix none", "mix all 2", "slow none", "slow all 2")}); n = J["values " + s][h]["pairs"]; r["real_per_cent"] = round(100 * r["real"] / n, 2); J["fast"]["%s %s" % (s, h)] = r; print("  ", s, h, r)
    json.dump(J, open(os.path.join(HERE, "wbm6_clean.json"), "w"), indent=1)


if __name__ == "__main__":
    {"known": known, "real": real}[sys.argv[1]](*sys.argv[2:])
