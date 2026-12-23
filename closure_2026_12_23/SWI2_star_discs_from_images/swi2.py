#!/usr/bin/env python3
"""SWI2: SWI1 again with star discs measured on images: how the star mass is spread over each disc comes from its own colours, not from a size and a guess.
python3 -B swi2.py layout | check | power           star discs and made-up speeds only
python3 -B swi2.py run | row N,N | word | mutate    real speeds; refuses unless FROZEN_CRITERIA.md is committed
Information only. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, csv, json, math, subprocess
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "SWI1_stars_weighed_inside"))
import swi1 as S
import numpy as np

E, A, P, D, L10, A0, TAIL = S.E, S.A, S.P, S.D, S.L10, S.A0, S.TAIL
SM = ("fresh", "sparc")
T = list(csv.DictReader(open(os.path.join(HERE, "swi2_targets.csv"))))
WHERE = {(q["sample"], q["name"]): k for k, q in enumerate(T)}
MAIN = dict(c1=0.755, k36=0.2, sky=0, band="r", edge=0.0)      # star mass per r light: 0.755 dex per mag of g - r (GSH1); per 3.6 micron light: 0.2
ARC = 1e3 / 206264.8
_mk = E.mk
E.mk = lambda n, D_, a, *r: dict(_mk(n, D_, a, *r), D=D_)
_base = {}


def light():
    return dict(np.load(os.path.join(HERE, "swi2_light.npz")))


def base(w):
    if w not in _base:
        mt = P.meta()
        _base[w] = [dict(g, D=g["D"] if "D" in g else mt[g["n"]]["D"]) for g in S.sample(w)]
    return _base[w]


def disc(g, k, L, slope, sky=0, band="r"):
    """V^2 of the star disc seen in the image, at the rings of the curve, with the listed star mass in all; and its surface density"""
    t = "_sky" if sky else ""
    I, c, rz = L["I" + t][k], L["col" + t][k], L["rz" + t][k]
    m = I * 10 ** (slope * c) if band == "r" else I * 10 ** (0.4 * rz + (slope - 0.28) * c)
    v, tot = P.disc_v2(g["r"], L["mid"] * L["sma"][k] * g["D"] * ARC, m, 0.1)
    return v * g["Ms"] / tot, m


def half_mass(m, L, k, g):
    c = np.cumsum(m * np.diff(L["edges"] ** 2))
    return float(np.interp(0.5 * c[-1], np.r_[0, c], L["edges"])) * L["sma"][k] * g["D"] * ARC


def dress(w, L, H=MAIN, infrared=True):
    """SWI1's galaxies with star discs from images. fresh: the image itself. sparc: its own infrared disc, corrected for its colour gradient where there is an image.
    infrared=False: the image in place of the infrared disc, only galaxies that have one"""
    o = []
    for g in base(w):
        k = WHERE.get((w, g["n"]))
        ok = k is not None and bool(L["ok"][k])
        if w == "fresh" or not infrared:
            if not ok:
                continue
            st, m = disc(g, k, L, H["c1"], H["sky"], H["band"])
            g = dict(g, st=st, Rd=half_mass(m, L, k, g) / 1.678)
        elif ok:
            g = dict(g, st=g["st"] * disc(g, k, L, H["c1"] + H["k36"])[0] / disc(g, k, L, H["c1"])[0])
        if H["edge"]:
            g = dict(g, st=np.r_[g["st"][:-1], g["st"][-1] * 10 ** H["edge"]])
        o.append(g)
    return o


def fake(G, rng, a0, truth="law", **k):
    """SWI1's made-up galaxies. The star disc is now measured, so its shape is wrong by little: edge against inside by 0.03 dex at random. Star mass wrong by 0.15 dex (fresh), 0.10 (sparc)"""
    o = S.fake([dict(g, src="SPARC") for g in G], rng, a0, truth, **k)
    r = []
    for q, g in zip(o, G):
        t = np.clip((g["r"] / g["r"][-1] - 0.25) / 0.75, 0, 1)
        more = 0.0 if g["src"] == "SPARC" else 0.11 * rng.normal()
        mb = L10(q["Ms"] * 10 ** more + q["Mg"])
        r.append(dict(q, src=g["src"], st=q["st"] * 10 ** (more + 0.03 * rng.normal() * t), Ms=q["Ms"] * 10 ** more, mb=mb, x=L10(q["Mg"] / q["Ms"]) - more - A.mid(np.clip(mb, 8.5, 11.5))))
    return r


def slopes(G, a0, S_=None, draws=None):
    """slope of the edge miss with gas share, and the same with star size in the fit; chance errors from redraws"""
    S_ = S_ or {}
    y, u, q = S.go(S.pack(G), a0, S_)
    b = np.array(S.fit(None, a0, S_, None, y, q))
    c = None if draws is None else np.array([S.fit(None, a0, S_, w, y, q) for w in S.draws(len(y), draws, 300)]).std(0)
    return b, c, (y, u, q)


def shifted(w, L):
    return dict(colour=dress(w, L, dict(MAIN, c1=1.155, k36=0.4)), sky=dress(w, L, dict(MAIN, sky=1)), edge=dress(w, L, dict(MAIN, edge=-0.03)), gas=S.shifted(dress(w, L), "gas"), distance=S.shifted(dress(w, L), "distance"))


def image_test(L, a0, rng):
    """star discs from images against infrared ones on the same SPARC galaxies: how much the slope of the edge miss changes. Speeds cancel to first order; only the change is given"""
    I = dress("sparc", L, infrared=False)
    n = {g["n"] for g in I}
    R = [g for g in dress("sparc", L) if g["n"] in n]
    q = S.pack(R)
    return I, R, q


def join(R):
    """both samples joined; an error shared by both moves both"""
    e = {w: math.hypot(R[w]["chance"][0], math.sqrt(sum(v[0] ** 2 for v in R[w]["shift"].values()))) for w in SM}
    wt = np.array([e[w] ** -2 for w in SM])
    wt = wt / wt.sum()
    o = {}
    for i, k in enumerate(("b", "bs")):
        c = math.hypot(*(wt * [R[w]["chance"][i] for w in SM]))
        s = {n: float(wt @ [R[w]["shift"][n][i] for w in SM]) for n in R["fresh"]["shift"]}
        o[k] = float(wt @ [R[w]["b"][i] for w in SM])
        o["e" + k] = math.sqrt(c * c + sum(v * v for v in s.values()))
        o["c" + k] = c
        o["s" + k] = s
    o["h"] = float(wt @ [R[w]["halo"] for w in SM])
    o["each"] = {w: (float(R[w]["b"][0]), e[w]) for w in SM}
    return o


def word(o):
    z, zs = o["b"] / o["eb"], o["bs"] / o["ebs"]
    if z <= -3 and zs <= -2 and all(v[0] < 0 for v in o["each"].values()):
        return "THE LAW BREAKS ON MEASURED STAR DISCS"
    if z <= -2:
        return "THE LAW IS STRAINED"
    if abs(z) <= 2 and o["b"] - o["h"] > 2 * o["eb"]:
        return "THE LAW HOLDS"
    return "CANNOT TELL"


def frozen():
    q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip()
    assert q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md") and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md"), "the criteria are not committed: nothing is run"


def lean(v, x, mb, rng):
    o = dict(x=x, mb=mb)
    return S.slope(v, o)[0], float(np.std([S.slope(v, o, w)[0] for w in S.draws(len(v), rng, 300)]))


def against_inside(g, h):
    """pull of the star disc of g over that of h, edge against inside, dex"""
    d = L10(np.maximum(g["st"], 1) / np.maximum(h["st"], 1))
    return d[-1] - np.median(d[g["i"]])


if __name__ == "__main__" and sys.argv[1:] == ["layout"]:
    L = light()
    rng = np.random.default_rng(1)
    for w in SM:
        G = dress(w, L)
        old = {g["n"]: g for g in base(w)}
        v = np.array([against_inside(g, old[g["n"]]) for g in G])
        x, mb = np.array([g["x"] for g in G]), np.array([g["mb"] for g in G])
        b, e = lean(v, x, mb, rng)
        print("[%s] %d of %d galaxies. Stars' pull, edge against inside, measured less SWI1's assumed: middle %+.3f dex, spread %.3f, slope with gas share %+.3f +- %.3f" % (w, len(G), len(old), np.median(v), np.std(v), b, e))
    I, R, _ = image_test(L, A0["canonical"], rng)
    v = np.array([against_inside(a, b) for a, b in zip(I, R)])
    b, e = lean(v, np.array([g["x"] for g in R]), np.array([g["mb"] for g in R]), rng)
    print("images against infrared discs, %d SPARC galaxies: edge against inside %+.3f dex, spread %.3f, slope with gas share %+.3f +- %.3f" % (len(v), np.median(v), 1.4826 * np.median(abs(v - np.median(v))), b, e))
    print(TAIL)


TRUTH = dict(law=("law", {}), stars_wrong=("law", dict(lean=0.35)), gas0=("gas0", {}), lensing=("lensing", {}), moster=("moster", {}))
ROWS = {1: "star mass per light rises twice as fast with colour (1.5; 0.4 at 3.6 micron)", 2: "star discs from z light", 3: "colours ignored, light alone", 4: "all rings up to half the last radius weigh the stars",
        5: "last ring but one as the edge", 6: "above 10^10.25", 7: "below 10^10.25", 8: "mass steps of 0.25", 9: "gas share and mass from the weighed stars", 10: "at least three weighing rings",
        11: "SPARC: images in place of infrared, only galaxies with one", 12: "without star factors beyond 0.5 dex", 13: "fresh: Apertif alone", 14: "without galaxies whose total light is off the atlas by 0.2 mag"}
OLD = {4: 1, 5: 4, 6: 6, 7: 7, 8: 8, 9: 9, 10: 10, 12: 11}      # the same row in SWI1


def ld(f):
    return json.load(open(os.path.join(HERE, f)))


def sv(o, f):
    json.dump(o, open(os.path.join(HERE, f), "w"), indent=0, default=float)


def sample_of(w, L, k, H=MAIN):
    """galaxies and settings of a row"""
    H = dict(H)
    if k == 1:
        H.update(c1=H["c1"] + 0.745, k36=H["k36"] + 0.2)
    if k == 2:
        H.update(band="z")
    if k == 3:
        H.update(c1=H["c1"] - 0.755, k36=H["k36"] - 0.2)
    G = dress(w, L, H, infrared=not (k == 11 and w == "sparc"))
    if k == 13 and w == "fresh":
        G = [g for g in G if g["src"] == "Apertif"]
    if k == 14:
        G = [g for g in G if (w, g["n"]) not in WHERE or not abs(L["dmag"][WHERE[(w, g["n"])]]) > 0.2]
    return S.rows_of(G, OLD[k]) if k in OLD else (G, {})


def full(w, L, k, a0, rng, halo, M=40, speeds=None):
    """slopes with all their errors. speeds: made-up galaxies to put in place of the real speeds (power)"""
    put = (lambda G: G) if speeds is None else (lambda G: [dict(g, V=speeds[g["n"]]["V"], eV=speeds[g["n"]]["eV"]) for g in G])
    cut = lambda H=MAIN: sample_of(w, L, k, H)
    G, S_ = cut()
    if speeds is not None:
        G = put(G)
    b, c, (y, u, q) = slopes(G, a0, S_, rng)
    m0 = np.mean([slopes(fake(G, rng, a0), a0, S_)[0] for _ in range(M)], 0)
    sh = {}
    for n, H in dict(colour=dict(MAIN, c1=1.155, k36=0.4), sky=dict(MAIN, sky=1), edge=dict(MAIN, edge=-0.03)).items():
        sh[n] = slopes(put(cut(H)[0]), a0, S_)[0] - b
    for n in ("gas", "distance"):
        sh[n] = slopes(S.shifted(G, n), a0, S_)[0] - b
    sh["ring error"] = slopes(G, a0, dict(S_, own=0.05))[0] - b
    sh["image"] = np.zeros(2)
    if w == "fresh":
        I, R, qq = image_test(L, a0, rng)
        if speeds is None:
            yi, yr = S.edge(S.pack(I), a0)[0], S.edge(S.pack(R), a0)[0]
        else:
            z = [fake(R, rng, a0)]
            V = {g["n"]: h["V"] for g, h in zip(R, z[0])}
            yi, yr = (S.edge(S.pack([dict(g, V=V[g["n"]]) for g in X]), a0)[0] for X in (I, R))
        d, W = yi - yr, S.draws(len(yi), rng, 200)
        for i, cols in enumerate(((), (L10(qq["Rd"]),))):
            p, e = S.slope(d, qq, None, cols)[0], np.std([S.slope(d, qq, v, cols)[0] for v in W])
            sh["image"][i] = max(abs(p), e)
    return dict(n=len(y), b=(b - m0).tolist(), chance=c.tolist(), false=m0.tolist(), shift={k_: np.asarray(v).tolist() for k_, v in sh.items()}, halo=halo, level=float(np.median(y)), spread=float(1.4826 * np.median(abs(y - np.median(y)))), star=float(np.median(u)))


def say(w, r):
    e = math.hypot(r["chance"][0], math.sqrt(sum(v[0] ** 2 for v in r["shift"].values())))
    return "%-6s n %3d: b %+.3f +- %.3f (chance %.3f), beside size %+.3f; false trend taken off %+.3f; level %+.3f, spread %.3f, star factor %+.2f | shifts %s" % (w, r["n"], r["b"][0], e, r["chance"][0], r["b"][1], r["false"][0], r["level"], r["spread"], r["star"], ", ".join("%s %+.3f" % (k, v[0]) for k, v in r["shift"].items()))


if __name__ == "__main__" and sys.argv[1] == "check":
    w = sys.argv[2]
    L = light()
    G = dress(w, L)
    a0 = A0["canonical"]
    rng = np.random.default_rng(5501 + len(w))
    base_ = np.mean([slopes(fake(G, rng, a0), a0)[0] for _ in range(40)], 0)
    ok, H = {}, {}
    for t, (tr, k) in TRUTH.items():
        R = []
        for _ in range(40):
            f = fake(G, rng, a0, tr, **k)
            R.append((*(slopes(f, a0)[0] - base_), S.slope(S.edge(S.pack(f), a0, weigh=False)[0], S.pack(f))[0]))
        m, s = np.mean(R, 0), np.std(R, 0)
        H[t] = m.tolist() + s.tolist()
        g = {"law": abs(m[0]) < 0.010, "stars_wrong": abs(m[0]) < 0.015 and m[2] <= -0.04, "gas0": m[0] <= -0.045}.get(t)
        if g is not None:
            ok[t] = bool(g)
        print("control [%s, n %d] truth %-12s: weighed inside %+.3f (one sample scatters by %.3f), beside size %+.3f, with listed stars %+.3f %s" % (w, len(G), t, m[0], s[0], m[1], m[2], "" if g is None else "PASSED" if g else "FAILED"), flush=True)
    sv(dict(ok=ok, halo=0.5 * (H["lensing"][0] + H["moster"][0]), table=H), "swi2_check_%s.json" % w)
    print(TAIL)
if __name__ == "__main__" and sys.argv[1] == "power":
    L = light()
    a0 = A0["canonical"]
    rng = np.random.default_rng(77)
    C = {w: ld("swi2_check_%s.json" % w) for w in SM}
    R = {}
    for w in SM:
        G = dress(w, L)
        sp = {g["n"]: h for g, h in zip(G, fake(G, rng, a0, "lensing"))}
        R[w] = full(w, L, 0, a0, rng, C[w]["halo"], M=10, speeds=sp)
        print("made-up speeds, " + say(w, R[w]))
    j = join(R)
    print("expected error of the joined slope: %.4f (chance %.4f, shared %s); beside size %.4f; halos tied to stars expect %+.3f" % (j["eb"], j["cb"], {k: round(v, 4) for k, v in j["sb"].items()}, j["ebs"], j["h"]))
    wt = np.array([j["each"][w][1] ** -2 for w in SM])
    wt = wt / wt.sum()
    sysb, sysbs = math.sqrt(j["eb"] ** 2 - j["cb"] ** 2), math.sqrt(j["ebs"] ** 2 - j["cbs"] ** 2)
    for t in ("law", "lensing", "moster", "gas0"):
        n = {}
        for _ in range(4000):
            z, o = rng.normal(), dict(j)
            e = {w: rng.normal() for w in SM}
            v = {w: C[w]["table"][t][0] + C[w]["table"][t][3] * e[w] for w in SM}
            vs = {w: C[w]["table"][t][1] + C[w]["table"][t][4] * e[w] for w in SM}
            o.update(b=float(wt @ [v[w] for w in SM]) + sysb * z, bs=float(wt @ [vs[w] for w in SM]) + sysbs * z, each={w: (v[w] + sysb * z, 0) for w in SM})
            k = word(o)
            n[k] = n.get(k, 0) + 1
        print("if the truth is %-8s: " % t + ", ".join("%s %.0f%%" % (k, v / 40) for k, v in sorted(n.items(), key=lambda q: -q[1])))
    print(TAIL)
if __name__ == "__main__" and sys.argv[1] in ("run", "row"):
    frozen()
    L = light()
    C = {w: ld("swi2_check_%s.json" % w) for w in SM}
    for k in [0] if sys.argv[1] == "run" else [int(v) for v in sys.argv[2].split(",")]:
        out = {}
        for i, (ft, a0) in enumerate(A0.items()):
            R = {w: full(w, L, k, a0, np.random.default_rng(9000 + 10 * k + i), C[w]["halo"]) for w in SM}
            out[ft] = R
            for w in SM:
                print("[%s] t%d %s" % (ft, k, say(w, R[w])), flush=True)
        sv(out, "swi2_t%d.json" % k)
    print(TAIL)
if __name__ == "__main__" and sys.argv[1] == "word":
    C = {w: ld("swi2_check_%s.json" % w) for w in SM}
    good = all(all(c["ok"].values()) for c in C.values())
    print("controls passed:", {w: C[w]["ok"] for w in SM})
    for ft in A0:
        J = {k: join(ld("swi2_t%d.json" % k)[ft]) for k in [0] + list(ROWS)}
        W = {k: word(o) if good else "CANNOT TELL" for k, o in J.items()}
        odd = ["t%d" % k for k in ROWS if W[k] != W[0]]
        o = J[0]
        print("LANE WORD [%s]: %s%s\n   joined b %+.3f +- %.3f (%+.1f errors; chance %.3f), beside size %+.3f +- %.3f (%+.1f); halos tied to stars expect %+.3f; shared errors %s" % (ft, W[0], ", FRAGILE (" + ", ".join(odd) + ")" if odd else "", o["b"], o["eb"], o["b"] / o["eb"], o["cb"], o["bs"], o["ebs"], o["bs"] / o["ebs"], o["h"], ", ".join("%s %.3f" % kv for kv in o["sb"].items())))
        for k in ROWS:
            q = J[k]
            print("   t%-2d %-72s b %+.3f +- %.3f (%+.1f), beside size %+.3f (%+.1f) | %s" % (k, ROWS[k], q["b"], q["eb"], q["b"] / q["eb"], q["bs"], q["bs"] / q["ebs"], W[k]))
    print(TAIL)
if __name__ == "__main__" and sys.argv[1] == "mutate":
    frozen()
    L = light()
    bad = False
    for w in SM:
        y, u, q = slopes(dress(w, L), A0["canonical"])[2]
        rng = np.random.default_rng(66)
        k = np.argsort(q["mb"])
        Z = []
        for _ in range(60):
            x = q["x"][k].copy()
            for a in range(0, len(k), 12):
                x[a:a + 12] = rng.permutation(x[a:a + 12])
            z = np.empty(len(k))
            z[k] = x
            Z.append(S.slope(y, dict(q, x=z))[0])
        s = np.std(Z)
        bad |= bool(abs(np.mean(Z)) > 3 * s)
        print("MUTATE [%s]: slope before the false trend %+.3f with its own gas shares, %+.3f on the mean with shuffled ones (one shuffle scatters by %.3f)" % (w, S.slope(y, q)[0], np.mean(Z), s))
    print("SHUFFLED SHARES STILL LEAN" if bad else "the effect is gone with shuffled gas shares: exit 1 as intended")
    print(TAIL)
    sys.exit(2 if bad else 1)
