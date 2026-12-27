"""WBM25 step 2: do the two readings of the weak pairs (the fit of the pull curve; the comparison with the 3 most alike strong pairs) agree in the world of WBM21 A1?
The real pairs' numbers are NOT formed again: they are taken back from WBM13's record (share x scale + zero of its own skies), list by list. Only what they are compared with is new.
argv: values WORLD LIST FOOT CUT     the two readings of every made-up sky -> val_*.npz
      foretell                       gaps in one world read with another world's skies, no real number
      read                           the recorded real numbers against each world, words
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, glob; sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
H25 = Path(__file__).resolve().parent; R_ = H25.parents[1]; O25 = R_ / "_external_data" / "wbm25"; H13_ = R_ / "closure_2026_12_24" / "WBM13_without_the_double_looking_stars"; sys.path.insert(0, str(H13_)); ARG = sys.argv[1:]
import wbm13_lib as Q
FT = {"can": "canonical", "alt": "alt"}; CUTS = ("all", "p20", "p20ruwe"); LS = ("U", "R", "N"); GR = (("old", ("U", "R")), ("never used", ("N",)), ("all", ("U", "R", "N")))


def keepof(z, cu): Z, C = np.load(Q.O13 + "/showing.npz"), np.load(Q.O13 + "/red.npz"); p = Z[z + "any"]; return {"all": p < 2, "p20": p < .2, "p20ruwe": (p < .2) & (C[z + "_ruwe"] < 1.05)}[cu]


def okof(z):
    f = O25 / ("ok_%s.npy" % z)
    if not f.exists(): import wbm25_world as WW; np.save(f, WW.lists(z)[1])
    return np.load(f)


def val(w, f, cu): return {z: {k[2:]: v for k, v in np.load(O25 / ("val_%s_%s_%s_%s.npz" % (w, z, f, cu))).items() for _ in (0,)} for z in LS} if w != "WBM13" else {z: {"%s|%s" % (h, s): np.load(Q.O13 + "/val_%s_main_%s.npz" % (FT[f], cu))["%s|%s|%s" % (z, h, s)] for h in "NB" for s in Q.STEPS} for z in LS}


def recorded(f, cu):
    """WBM13's real numbers, list by list, from its shares"""
    J = json.load(open(H13_ / ("wbm13_weak_%s_main_%s.json" % (FT[f], cu)))); v = val("WBM13", f, cu); return {z: {s: J[g][s]["A"] * (v[z]["B|" + s].mean() - v[z]["N|" + s].mean()) + v[z]["N|" + s].mean() for s in Q.STEPS} for z, g in (("U", "near"), ("R", "far"), ("N", "new"))}


def two(f, r, v, zs):
    S = {s: Q.share(FT[f], {z: r[z][s] for z in zs}, {z: v[z]["N|" + s] for z in zs}, {z: v[z]["B|" + s] for z in zs}, s, zs) for s in Q.STEPS}; return S, Q.gap(S)


if __name__ == "__main__":
    if ARG[0] == "values":
        w, z, f, cu = ARG[1:]; Q.W.H.models(); p = Q.M5.props(Q.FILES[z], z); ok = okof(z); k = ok & keepof(z, cu); p = {a: p[a][k] for a in Q.PCOL}; s = Q.sets(p, z, FT[f]); o = {}
        for h, t in (("N", 0), ("B", 1)):
            V = np.concatenate([np.load(x) for x in sorted(glob.glob(str(O25 / ("sky_%s_%s_%s%d_*.npy" % (w, z, f, t)))))])[:, k[ok]].astype(float); bad = np.isnan(V); V[bad] = np.nanmedian(V)
            for st, x in Q.values(p, s, V, FT[f]).items(): o["  %s|%s" % (h, st)] = x
        np.savez(O25 / ("val_%s_%s_%s_%s.npz" % (w, z, f, cu)), **o); print(w, z, f, cu, "weak %d, strong %d, partners in effect %.0f, skies %d" % (len(s["all"]), len(s["b"]), s["eff"], len(V)), {h: {st: round(float(o["  %s|%s" % (h, st)].mean()), 4) for st in ("fit", "matched")} for h in "NB"}, flush=True)
    if ARG[0] == "foretell":
        for f in ("can", "alt"):
            for w in ("colours", "heavy", "signs", "flat", "none"):
                if not glob.glob(str(O25 / ("val_%s_N_%s_all.npz" % (w, f)))): continue
                for truth in "NB":
                    v0, v1 = val("colours" if w != "colours" else "WBM13", f, "all"), val(w, f, "all"); r = {z: {s: v1[z][truth + "|" + s].mean() for s in Q.STEPS} for z in LS}; print("%s: world `%s`, truth %s, read with the skies `%s`:" % (f, w, {"N": "Newton", "B": "the law"}[truth], "colours" if w != "colours" else "WBM13"), "  ".join("%s fit %+.2f matched %+.2f gap %+.2f" % (g, S["fit"]["A"], S["matched"]["A"], S["matched"]["A"] - S["fit"]["A"]) for g, zs in GR for S in [two(f, r, v0, zs)[0]]))
    if ARG[0] == "read":
        out = {}
        for cu in CUTS:
            for w in ("WBM13", "none", "flat", "signs", "colours", "heavy"):
                G = {}
                for f in ("can", "alt"):
                    try: v = val(w, f, cu)
                    except FileNotFoundError: continue
                    r = recorded(f, cu)
                    for g, zs in GR: S, gp = two(f, r, v, zs); G[f, g] = (S["fit"]["A"], S["fit"]["err"], S["matched"]["A"], S["matched"]["err"], *gp)
                if G: out["%s|%s" % (cu, w)] = {"%s %s" % k: np.round(x, 3).tolist() for k, x in G.items()}; print("%-8s world %-8s" % (cu, w), " || ".join("%s %s: fit %+.2f +- %.2f matched %+.2f +- %.2f gap %+.2f +- %.2f" % (*k, *x) for k, x in G.items() if k[1] == "all"), "| gap old", " / ".join("%+.2f" % G[f, "old"][4] for f in ("can", "alt") if (f, "old") in G), "never used", " / ".join("%+.2f" % G[f, "never used"][4] for f in ("can", "alt") if (f, "never used") in G), flush=True)
        def word(cu, w, g):
            x = [out["%s|%s" % (cu, w)]["%s %s" % (f, g)][4:] for f in ("can", "alt")]; o = [out["%s|WBM13" % cu]["%s %s" % (f, g)][4] for f in ("can", "alt")]; z = [abs(a / b) for a, b in x]; fell = [1 - abs(a[0]) / b for a, b in zip(x, o)]
            return ("THEY AGREE" if max(z) < 1.5 and min(fell) >= .5 else "THEY STILL DISAGREE" if min(z) >= 2.5 else "PARTLY EXPLAINED" if min(fell) >= 1 / 3 else "CANNOT TELL"), z, fell
        W0, z, fell = word("all", "colours", "all"); rows = {"heavy world": word("all", "heavy", "all"), "without double-looking pairs": word("p20", "colours", "all"), "these with RUWE under 1.05": word("p20ruwe", "colours", "all"), "old lists alone": word("all", "colours", "old"), "never-used list alone": word("all", "colours", "never used")}
        print("WORD:", W0 + (", FRAGILE" if any(r[0] != W0 for r in rows.values()) else ""), "| gap in errors", np.round(z, 1), "| part of the old gap that went", np.round(fell, 2)); [print("   row %-32s %-20s errors %s went %s" % (k, r[0], np.round(r[1], 1), np.round(r[2], 2))) for k, r in rows.items()]; json.dump(out, open(H25 / "wbm25_read.json", "w"), indent=1)
