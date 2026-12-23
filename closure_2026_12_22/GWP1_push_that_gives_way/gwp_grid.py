"""GWP1 runs and grade, sections 2 to 4 of FROZEN_CRITERIA.md.
  python3 -W ignore -B gwp_grid.py clusters N [part of parts]   528 voting runs, 44 without a loss (no vote)
  python3 -W ignore -B gwp_grid.py galaxies N [part of parts]   only settings that clusters do not shut
  python3 -W ignore -B gwp_grid.py gal N SETTING ...            the same for named settings (B250_t2_L2); big: 3e11 Msun, section 5
  python3 -W ignore -B gwp_grid.py grade | MUTATE               -> gwp_grade.out / .json, gwp_MUTATE.out (exit 1)
Runs lie in _external_data/gwp1. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from gwp_lib import *
from concurrent.futures import ProcessPoolExecutor
import tcl1 as T1, tcl1_a1 as A1
EC, SC, TAU, FORM, EE, KD, MG = (1, 1.5, 2, 3, 4, 6, 10), (150, 250, 350, 500), (2., 4.), (1, 2), (.4, .25, .6), ("xcop", "clash"), (1e9, 1e10, 1e11); LG = []
RULES = [("A", x) for x in EC] + [("B", x) for x in SC]; SET = [(r, x, t, fo) for r, x in RULES for t in TAU for fo in FORM]
kw_ = lambda s: dict(Ec=float(s[1]) if s[0] == "A" else 1e30, sc=float(s[1]) if s[0] == "B" else 1e30, form=s[3])
nm = lambda s: "%s%g_t%g_L%d" % s
def P(s=""): print(s, flush=True); LG.append(s)
def cpath(k, f, s, e, j=.35, tag=""): return BIG + "/cl/%s_%s_%s_e%g_j%g%s.json" % (k, f, nm(s), e, j, tag)
def cjob(a):
    k, f, s, e, j, tag, more = a; p = cpath(k, f, s, e, j, tag)
    if not os.path.exists(p): t = time.time(); o = cluster(k, f, s[2], j, e, **{**kw_(s), **more}); o["sec"] = time.time() - t; json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    return json.load(open(p))
def gpath(f, M, i, s, j=.35, tag=""): return BIG + "/gal/%s_%.0e_%02d_%s_j%g%s.json" % (f, M, i, nm(s), j, tag)
def gjob(a):
    f, M, i, s, j, tag, more = a; p = gpath(f, M, i, s, j, tag)
    if not os.path.exists(p):
        t = time.time(); rr, R, d, g, S = galaxy(f, M, i, s[2], j=j, **{**kw_(s), **more}); y, w, at = on_law(rr, R, d); json.dump(dict(on=y, worst=w, at=at, R=R, rr=rr.tolist(), d=d.tolist(), sec=time.time() - t), open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    return json.load(open(p))
OBS = {}
def obs(f, key):
    if (f, key) not in OBS:
        if "C" not in OBS: OBS["C"], OBS["T"] = T1.O.load(), T1.O.clash()
        r, a0 = (key, T.A0[f]) if not isinstance(key, str) else (100., T.A0[f]); x, c = dict(low=(dict(mf=.8), dict(mf=.8)), stars=(dict(st=2.), dict(st=1.2))).get(key, ({}, {})); OBS[f, key] = (A1.xcop(OBS["C"], a0, r, **x), A1.clash(OBS["T"], a0, r, **c))
    return OBS[f, key]
def score(f, ox, oc, key=100., ce=.2):
    """C with its sign (plus: the run is too light), and each way of weighing alone, in errors"""
    r = key if not isinstance(key, str) else 100.; i = list(T.RAD).index(r); x, c = [np.array(z).copy() for z in obs(f, key)]; x[0] -= math.log(max(ox["q"][i], 1e-3)); c[0] -= math.log(max(oc["q"][i], 1e-3)); a, b = T1.method(x, ce), T1.method(c, ce); return T1.joint(a, b)[0], a[0] / a[3], b[0] / b[3]
def word(f, get, key=100., ce=.2):
    """get(kind, history) -> run. The word of section 2, and C at 100 kpc for the histories 0.4, 0.25, 0.6"""
    z = [score(f, get("xcop", e), get("clash", e), key, ce) for e in EE]; z3 = [score(f, get("xcop", e), get("clash", e), 300., ce) for e in EE]; good = [abs(a[0]) < 3 and abs(a[1]) < 3 and abs(a[2]) < 3 and abs(b[0]) < 3 for a, b in zip(z, z3)]
    return ("FITS" if good[0] and (good[1] or good[2]) else "SHUT" if all(abs(a[0]) >= 5 for a in z) else "CANNOT TELL"), [a[0] for a in z], [b[0] for b in z3], z[0]
def run(fn, J, n):
    t = time.time()
    with ProcessPoolExecutor(n) as ex:
        for i, _ in enumerate(ex.map(fn, J)):
            if (i + 1) % 40 == 0: print(i + 1, "of", len(J), "%.0f s" % (time.time() - t), flush=True)
    print("done", len(J), "%.0f s" % (time.time() - t), flush=True)
CJ = sorted([(k, f, s, e, .35, "", {}) for e in EE for s in SET for k in KD for f in FT], key=lambda a: (a[2][3] == 1, a[2][0] == "A", EE.index(a[3]))) + [(k, f, (r, x, 0, 1), .4, .35, "", {}) for r, x in RULES for k in KD for f in FT]  # order only: rule B with L2 first, the rows without a loss last
def cw(f, s): return word(f, lambda k, e: json.load(open(cpath(k, f, s, e))))
if __name__ == "__main__":
    md = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 8; pt = slice(int(sys.argv[3]), None, int(sys.argv[4])) if len(sys.argv) > 4 and md not in ("gal", "big") else slice(None)
    if md != "grade": assert "ALL PASS" in open(HERE + "/gwp_check.out").read()
    if md == "clusters": run(cjob, CJ[pt], n); sys.exit()
    if md in ("gal", "big"): J = [(f, M, i, (x[0], float(x[1:].split("_")[0]), float(x.split("_t")[1].split("_")[0]), int(x[-1])), .35, "", {}) for x in sys.argv[3:] for M in ((3e11,) if md == "big" else (1e10, 1e9, 1e11)) for f in FT for i in range(12)]; run(gjob, J, n); sys.exit() # settings already known not to be SHUT (history 0.4 alone decides that)
    if md == "galaxies": J = [(f, M, i, s, .35, "", {}) for M in (1e11, 1e10, 1e9) for f in FT for s in SET if cw(f, s)[0] != "SHUT" for i in range(12)]; run(gjob, J[pt], n); sys.exit()
    ctl = {f: word(f, lambda k, e: json.load(open(T.BIG + "/runs/%s_%s_t0_j0.35_e%g_nopush.json" % (k, f, e)))) for f in FT}
    if md == "MUTATE": w = word("canonical", lambda k, e: json.load(open(T.BIG + "/runs/%s_canonical_t2_j0.35_e%g.json" % (k, e)))); P("the push never gives way (E_c 1e9 = TCL2's own runs, tau 2): C %s: %s; FITS is refused: exit 1" % (" ".join("%.2f" % x for x in w[1]), w[0])); P(END); open(HERE + "/gwp_MUTATE.out", "w").write("\n".join(LG) + "\n"); sys.exit(1 if w[0] != "FITS" else 0)
    OUT = {}; F_ = lambda v: " ".join("%+5.1f" % x for x in v)
    for f in FT:
        P("\n%s\ncontrol, no push: C at 100 kpc (histories 0.4, 0.25, 0.6) %s, at 300 kpc %s: %s" % (f, F_(ctl[f][1]), F_(ctl[f][2]), ctl[f][0])); P("setting (rule and number, tau, loss form): clusters, C at 100 | at 300 kpc (plus: too light) | galaxies on the law, of 12, at 1e9 1e10 1e11, median worst miss in dex")
        for s in SET:
            w = cw(f, s); g = ""; gw = "not asked"
            if w[0] != "SHUT" and all(os.path.exists(gpath(f, M, i, s)) for M in MG for i in range(12)): G = [[json.load(open(gpath(f, M, i, s))) for i in range(12)] for M in MG]; c = [sum(x["on"] for x in q) for q in G]; gw = "HOLDS" if min(c) >= 10 else "FAILS"; g = "%s (%s)" % (" ".join(map(str, c)), " ".join("%+.2f" % np.median([x["worst"] for x in q]) for q in G))
            elif w[0] != "SHUT": gw = "not run"
            OUT[f + "|" + nm(s)] = dict(cluster=w[0], C100=w[1], C300=w[2], galaxies=gw, g=g); P("  %-14s %s | %s  %-11s | %-9s %s" % (nm(s), F_(w[1]), F_(w[2]), w[0], gw, g))
        P("  no loss, history 0.4, no vote: C at 100 kpc " + "; ".join("%s%g %+.1f" % (r, x, score(f, *[json.load(open(cpath(k, f, (r, x, 0, 1), .4))) for k in KD])[0]) for r, x in RULES))
        o = {k: v for k, v in OUT.items() if k.startswith(f)}; win = [k for k, v in o.items() if v["cluster"] == "FITS" and v["galaxies"] == "HOLDS"]; mid = [k for k, v in o.items() if v["cluster"] == "CANNOT TELL" and v["galaxies"] == "HOLDS"]; wd = "NOT EVALUABLE" if ctl[f][0] != "FITS" else "NOT COMPLETE" if any(v["galaxies"] == "not run" for v in o.values()) else "WINDOW" if win else "CANNOT TELL" if mid else "NO WINDOW"
        OUT[f] = dict(word=wd, window=win, mid=mid); P("WORD %s: %s %s" % (f, wd, ", ".join(x.split("|")[1] for x in (win or mid))))
    json.dump(OUT, open(HERE + "/gwp_grade.json", "w"), indent=0); P("\n" + END); open(HERE + "/gwp_grade.out", "w").write("\n".join(LG) + "\n")
