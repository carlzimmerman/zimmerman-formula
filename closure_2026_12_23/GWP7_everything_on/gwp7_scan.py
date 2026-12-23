"""GWP7 step A, section 2 of FROZEN_CRITERIA.md (47f31e6a84): three settings of the switch, GWP4's programs unchanged, no vote. s_c = x v*(z).
  python3 -W ignore -B gwp7_scan.py run N [near]     near: the chosen x times 0.9 and 1.1, only after step B's first word
  python3 -W ignore -B gwp7_scan.py grade            -> gwp7_scan.out / .json
Runs lie in _external_data/gwp7/scan. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys, time, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "GWP4_switch_from_an_action"))
import gwp4_follow as Z; from gwp4_lib import *; HERE = os.path.dirname(os.path.abspath(__file__)); import gwp_groups as GG, gwp_grid as G; from concurrent.futures import ProcessPoolExecutor
XS, EE, KD, BIG7 = (.577, .5, .4), (.4, .25, .6), ("xcop", "clash"), T.ROOT + "/_external_data/gwp7/scan"; os.makedirs(BIG7, exist_ok=True); LG = []
END = "GWP7; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def P(s=""): print(s, flush=True); LG.append(s)
def path(a): return BIG7 + "/" + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a) + ".json"
def jobs(f, x): return [("c", f, x, k, e) for e in EE for k in ("group1", "group2")] + [("g", f, x, M, i) for M in (1e11, 3e11) for i in range(12)] + [("c", f, x, k, e) for e in EE for k in KD]
def one(a):
    p = path(a); t = time.time(); f, x = a[1], a[2] * math.sqrt(2)
    if os.path.exists(p): return p
    if a[0] == "c": o = cluster(GG.body(int(a[3][-1])) if a[3].startswith("group") else a[3], f, a[4], "OWN", x=x)
    else: rr, R, d, g, B = galaxy(f, a[3], a[4], "OWN", x=x); y, w, at = L.on_law(rr, R, d); o = dict(on=y, worst=w, at=at, R=R, rr=rr.tolist(), d=d.tolist(), band=B)
    o["sec"] = time.time() - t; json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return p
ld = lambda *a: json.load(open(path(a))); F_ = lambda v: " ".join("%+5.1f" % x for x in v)
def read(f, x, load=None):
    """(what fails, line) for one setting by section 2's lines"""
    ld_ = load or (lambda *a: ld(a[0], f, x, *a[1:])); gm = [sorted(GG.miss(f, ld_("c", "group%d" % st, e)["q"], st) for st in (1, 2)) for e in EE]; ga = [a <= .1 and b >= -.1 for a, b in gm]; w = G.word(f, lambda k, e: ld_("c", k, e), 100., .2); q = [[ld_("g", M, i) for i in range(12)] for M in (1e11, 3e11)]; n = [sum(a["on"] for a in y) for y in q]
    bad = ["groups miss"] * (not (ga[0] and (ga[1] or ga[2]))) + ["clusters %s" % w[0]] * (w[0] != "FITS") + ["galaxies of %.0e Msun, %d of 12" % (M, k) for M, k in zip((1e11, 3e11), n) if k < 10]
    return bad, "groups, measured over model in dex %s: %s | clusters C %s | %s: %s | galaxies at 1e11 and 3e11 %s of 12, worst %s" % ("  ".join("%+.2f to %+.2f" % tuple(a) for a in gm), " ".join("agree" if a else "miss" for a in ga), F_(w[1]), F_(w[2]), w[0], n, " ".join("%+.3f" % max((a["worst"] for a in y), key=abs) for y in q))
if __name__ == "__main__":
    near = sys.argv[-1] == "near"; CH_ = json.load(open(HERE + "/gwp7_scan.json"))["chosen"] if near or (sys.argv[1] == "grade" and os.path.exists(HERE + "/gwp7_scan.json")) else {}
    if sys.argv[1] == "run":
        J = [a for x in ((0,) if near else XS) for f in FT for y in (([CH_[f] * .9, CH_[f] * 1.1] if CH_.get(f) else []) if near else [x]) for a in jobs(f, y) if not os.path.exists(path(a))]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for i, p in enumerate(ex.map(one, J)):
                if (i + 1) % 18 == 0: print("scan", i + 1, "of", len(J), "%.0f s" % (time.time() - t), flush=True)
        print("done scan", len(J), "%.0f s" % (time.time() - t)); sys.exit()
    OUT = {}
    for f in FT:
        P("%s: s_c = x v*(z), v* = %.1f km/s today" % (f, SC["OWN", f] * math.sqrt(2))); good = []
        for x in XS + tuple(CH_[f] * k for k in (.9, 1.1) if CH_.get(f) and os.path.exists(path(jobs(f, CH_[f] * k)[-1]))):
            bad, s = read(f, x); good += [x] * (not bad and x in XS); P("  x %.3f, %.0f km/s today: %s: %s" % (x, SC["OWN", f] * math.sqrt(2) * x, s, "GOOD" if not bad else "; ".join(bad).upper()))
        OUT[f] = max(good) if good else None; P("  CHOSEN for step B: %s" % ("x = %g" % OUT[f] if good else "none: NO SETTING CARRIES ALL THREE"))
    P(END); json.dump(dict(chosen=OUT), open(HERE + "/gwp7_scan.json", "w")); open(HERE + "/gwp7_scan.out", "w").write("\n".join(LG) + "\n")
