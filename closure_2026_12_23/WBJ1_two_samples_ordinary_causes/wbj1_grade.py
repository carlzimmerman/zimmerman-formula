#!/usr/bin/env python3
"""WBJ1 grading (rules: FROZEN_CRITERIA.md, 9bd5cd9fed). Written before any sky of the main case was made.
  python3 -B wbj1_grade.py collect OUT     gathers the parts of `wbj1.py sky` into wbj1_skies.json
  python3 -B wbj1_grade.py                 grades wbj1_data.json and wbj1_skies.json, prints, writes wbj1_grade.json
  WBJ1_TAG=_A before either: the same with wbj1_skies_A.json and wbj1_grade_A.json (ADDENDUM_A)
Two readings the page leaves open, fixed here beforehand:
 (a) SAMPLES DISAGREE: the error of the difference has the two scatters independent and the systematic errors fully shared, so they
     enter as |s_U - s_R|;
 (b) K4 / K5 read every U sky i with every R sky j != i (the two samples share seeds), kappa_fit rule included.
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import glob, json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); FOOTS = ("canonical", "alt")
SYS = {"U": {"canonical": .0412, "alt": .0300}, "R": {"canonical": .0200, "alt": .0279}}
K1 = {"U_cor": {"canonical": 1.1100, "alt": 1.1450}, "R_raw": {"canonical": 1.0525, "alt": 1.0450}}
K2 = {"U": {"canonical": .9931, "alt": .9971}, "R": {"canonical": .9793, "alt": .9788}}
LO, HI = .95, 1.05
TAG = os.environ.get("WBJ1_TAG", "")


def collect(out):
    J = {}
    for p in sorted(glob.glob(os.path.join(out, "sky_*.json"))):
        s, name, tag = os.path.basename(p)[4:-5].split("_", 2); R = json.load(open(p))
        J["%s|%s|%s" % (s, name, tag)] = dict(left=max(r["left"] for r in R), hidden=round(float(np.mean([r["hidden"] for r in R])), 4),
            **{f: {sub: [[round(r[f][sub][0], 4), round(r[f][sub][2], 4)] for r in R] for sub in R[0][f]} for f in FOOTS if f in R[0]})
    json.dump(J, open(os.path.join(HERE, "wbj1_skies%s.json" % TAG), "w")); print(len(J), "parts")


def word(zn, zb, disagree=False):
    if disagree:
        return "THE SAMPLES DISAGREE"
    if abs(zn) < 2 and abs(zb) < 2:
        return "CANNOT TELL"
    if abs(zn) < 2:
        return "NEWTON SIDE" if zb <= -3 else "LEANS NEWTON" if zb <= -2 else "ODD: near Newton, above the boost"
    if abs(zb) < 2:
        return "BOOST SIDE" if zn >= 3 else "LEANS BOOST" if zn >= 2 else "ODD: near the boost, below Newton"
    return "NEITHER"


def joint(g, sk, f, votes, k=1.0):
    """g: values; sk[s] = (mean, scatter). Returns the joint residual and its error."""
    e2 = {s: sk[s][1] ** 2 + (k * SYS[s][f]) ** 2 for s in votes}; W = {s: 1 / e2[s] for s in votes}; T = sum(W.values())
    r = sum(W[s] * (g[s] - sk[s][0]) for s in votes) / T
    return r, float(np.sqrt(sum((W[s] / T * sk[s][1]) ** 2 for s in votes) + sum(W[s] / T * k * SYS[s][f] for s in votes) ** 2))


def read(g, kap, N, B, f, k=1.0, rule=True, only=None):
    votes = [s for s in ("U", "R") if (only is None or s in only) and (not rule or LO <= kap[s] <= HI)]
    if not votes:
        return dict(word="NO VOTE", votes="", zN=None, zB=None)
    (rn, en), (rb, eb) = joint(g, N, f, votes, k), joint(g, B, f, votes, k); dis, dz = False, None
    if len(votes) == 2:
        dz = [((g["U"] - S["U"][0]) - (g["R"] - S["R"][0])) / np.sqrt(S["U"][1] ** 2 + S["R"][1] ** 2 + (k * (SYS["U"][f] - SYS["R"][f])) ** 2) for S in (N, B)]
        dis = min(abs(x) for x in dz) >= 3
    return dict(word=word(rn / en, rb / eb, dis), votes="+".join(votes), zN=round(rn / en, 2), zB=round(rb / eb, 2), rN=round(rn, 4), eN=round(en, 4),
                rB=round(rb, 4), eB=round(eb, 4), diff=None if dz is None else [round(float(x), 2) for x in dz])


def main():
    D = json.load(open(os.path.join(HERE, "wbj1_data.json"))); S = json.load(open(os.path.join(HERE, "wbj1_skies%s.json" % TAG))); fits = D["fits"]
    arr = lambda s, name, tag, f, sub="all": np.array(S["%s|%s|%s" % (s, name, tag)][f][sub])
    ms = lambda a: (float(a[:, 0].mean()), float(a[:, 0].std(ddof=1)))
    J = dict(checks={}, main={}, rows={}, shown={}, per_sample={}, final={})
    ck = J["checks"]
    ck["K1"] = all(abs(fits[c][f]["g"] - K1[c][f]) < 1e-6 for c in K1 for f in FOOTS)
    k2 = {s: {f: round(ms(arr(s, "k2", "N", f))[0], 4) for f in FOOTS} for s in "UR"}
    ck["K2"] = all(abs(k2[s][f] - K2[s][f]) <= .01 for s in "UR" for f in FOOTS); ck["K2_values"] = k2
    ck["K3"] = all(abs(fits["U_pred"][f]["g"] - fits["U_cor"][f]["g"]) <= .01 + 1e-9 for f in FOOTS)
    k6 = {s: {f: round(ms(arr(s, "k6", "N", f))[0] - k2[s][f], 4) for f in FOOTS} for s in "UR"}
    ck["K6"] = all(k6[s][f] >= .05 for s in "UR" for f in FOOTS); ck["K6_rise"] = k6
    print("K1 %s   K2 %s %s   K3 %s   K6 %s %s" % (ck["K1"], ck["K2"], k2, ck["K3"], ck["K6"], k6))
    for f in FOOTS:
        def case(nu, nr=None, data="cor", top=False, **kw):
            nr = nr or nu; nm = {"U": nu, "R": nr}
            g = {s: fits["%s_%s" % (s, data)][f]["g"] for s in "UR"}; kap = {s: fits["%s_%s" % (s, data)][f]["kap"] for s in "UR"}
            N = {s: ms(arr(s, nm[s], "N", f)) for s in "UR"}; B = {s: ms(arr(s, "top" if top else nm[s], "B_" + f, f)) for s in "UR"}
            return read(g, kap, N, B, f, **kw)
        J["main"][f] = m = case("f179")
        rows = {"no hidden stars": case("f0"), "share 0.06": case("f06"), "share 0.373": case("f373"), "share 0.373 in R only": case("f179", "f373"),
                "hidden stars in both members": case("both"), "eccentricities flat": case("flat"), "eccentricities e^1.3": case("e13"),
                "systematic errors doubled": case("f179", k=2.0), "no parallax correction": case("nocor", data="raw")}
        rv = "R" in m["votes"]
        rows["U alone" if rv else "R without the kappa_fit rule"] = case("f179", only="U") if rv else case("f179", rule=False)
        J["rows"][f] = rows
        sh = {"R alone": case("f179", only="R", rule=False), "upper band edge": case("f179", top=True)}
        for h in ("near", "far"):
            g = {"R": D["halves"]["R_cor_" + h][f][0]}; kap = {"R": D["halves"]["R_cor_" + h][f][2]}
            sh["R " + h + " half"] = read(g, kap, {"R": ms(arr("R", "f179", "N", f, h))}, {"R": ms(arr("R", "f179", "B_" + f, f, h))}, f, rule=False, only="R")
        J["shown"][f] = sh
        J["per_sample"][f] = {s: dict(value=fits[s + "_cor"][f]["g"], kappa_fit=fits[s + "_cor"][f]["kap"],
                                      newton=[round(x, 4) for x in ms(arr(s, "f179", "N", f))], newton_kappa_fit=round(float(arr(s, "f179", "N", f)[:, 1].mean()), 3),
                                      boosted=[round(x, 4) for x in ms(arr(s, "f179", "B_" + f, f))], boosted_kappa_fit=round(float(arr(s, "f179", "B_" + f, f)[:, 1].mean()), 3)) for s in "UR"}
        N, B = ({s: ms(arr(s, "f179", t, f)) for s in "UR"} for t in ("N", "B_" + f)); cnt = {}
        for t in ("N", "B_" + f):
            u, r = arr("U", "f179", t, f), arr("R", "f179", t, f); c = {}
            for i in range(len(u)):
                for j in range(len(r)):
                    if i != j:
                        w = read({"U": u[i, 0], "R": r[j, 0]}, {"U": u[i, 1], "R": r[j, 1]}, N, B, f)["word"]; c[w] = c.get(w, 0) + 1
            T = sum(c.values()); cnt["Newton skies" if t == "N" else "boosted skies"] = {w: round(v / T, 3) for w, v in sorted(c.items(), key=lambda x: -x[1])}
        ck["K4_K5_" + f] = cnt
        ck["K4_" + f] = cnt["Newton skies"].get("BOOST SIDE", 0) <= .02 and cnt["boosted skies"].get("NEWTON SIDE", 0) <= .02
        fr = [n for n, r in rows.items() if r["word"] != m["word"]]; ok = ck["K1"] and ck["K2"] and ck["K3"] and ck["K6"]
        J["final"][f] = dict(word=m["word"] if ok else "NO WORD (a check failed)", fragile=fr)
        print("\n" + f)
        for s in "UR":
            print("  %s  %s" % (s, J["per_sample"][f][s]))
        show = lambda n, r: print("  %-30s %-22s %-4s z_N %s  z_B %s  diff %s" % (n, r["word"], r["votes"], r["zN"], r["zB"], r.get("diff")))
        show("MAIN", m)
        for n, r in rows.items():
            show(n, r)
        print("  shown, no vote")
        for n, r in sh.items():
            show(n, r)
        print("  K4 %s; words of mock skies read as data: %s" % (ck["K4_" + f], cnt))
        print("  WORD: %s%s" % (J["final"][f]["word"], "; FRAGILE by " + ", ".join(fr) if fr else ""))
    json.dump(J, open(os.path.join(HERE, "wbj1_grade%s.json" % TAG), "w"), indent=1)


if __name__ == "__main__":
    collect(os.path.abspath(sys.argv[2])) if sys.argv[1:2] == ["collect"] else main()
