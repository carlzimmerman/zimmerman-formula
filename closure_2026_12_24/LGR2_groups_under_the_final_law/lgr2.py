"""LGR2 runs and grade (FROZEN_CRITERIA.md 5c227e0e34, sections 3 to 5). Starts 21, 31, 32 and the runs without a push are LGR1's, only read.
  python3 -W ignore -B lgr2.py one KIND FOOTING START [ROW]   -> one run, stored; ROW: draw half all, mend (ADDENDUM_A.md) ("" is the voting run)
  python3 -W ignore -B lgr2.py grade                          -> lgr2_grade.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 FITTED; footings never pooled."""
from lgr2_lib import *
LG = []; ROW = {"": {}, "draw": dict(seed=2), "all": dict(fell=0.), "half": {}, "mend": {}}; SEEDS = (21, 31, 32)
def P(s=""): print(s, flush=True); LG.append(s)
known = lambda: all(os.path.exists(HERE + "/" + f) and w in open(HERE + "/" + f).read() for f, w in (("lgr2_check.out", "ALL PASS"), ("lgr2_MUTATE_half.out", "refused, exit 1")))
tag = lambda r: "_" + r if r else ""
def got(k, f, s, r=""): p = path(k, f, s, tag(r)); return json.load(open(p)) if os.path.exists(p) else None
fm = lambda a: " ".join("%+.3f" % z for z in a)
def table(f, W, nm, get):
    O = {(k, s): get(k, s) for k in KD for s in SEEDS}; m = {k: [miss(f, O[k, s]["q"], k) for s in SEEDS] for k in KD}; av = [float(np.mean(m[k])) for k in KD]; S = [side([m[k][i] for k in KD]) for i in range(3)]; W[nm] = av, S, O, m
    P("  %-22s gas alone %s | stars equal to gas %s | averages %s, middle %+.3f: %s; start by start: %s" % (nm, fm(m[KD[0]]), fm(m[KD[1]]), fm(av), np.mean(av), side(av), ", ".join(S)))
def ends(p):
    """place of the body, mean speed within 1 Mpc of it, mean speed of the whole box, at the end"""
    z = np.load(p); x, v, m, b = z["x"].astype(float), z["v"].astype(float), z["m"].astype(float), z["body"]; k = ((x - b[:3]) ** 2).sum(1) < 1e6; return b[:3], (m[k, None] * v[k]).sum(0) / m[k].sum(), ((m[:, None] * v).sum(0) + b[6] * b[3:6]) / (m.sum() + b[6])
def grade():
    J = {}; P("starts 21, 31, 32; miss: measured over model, dex, plus: too light")
    for f in FT:
        P("\n%s" % f); W = {}; table(f, W, "no push (LGR1's)", lambda k, s: nopush(k, f, s)); table(f, W, "the final law", lambda k, s: got(k, f, s)); table(f, W, "beside, GWP13's law", lambda k, s: old(k, f, s, "_fell"))
        av, S, O, m = W["the final law"]; cav = W["no push (LGR1's)"][0]; sd = side(av)
        wd = "NOT EVALUABLE (%s)" % ("known answer" if not known() else "control") if not known() or not agree(cav) else "GROUPS FROM GALAXIES AGREE" + (", WEAK" if abs(av[0] - av[1]) > .3 or abs(np.mean(av)) > .1 else "") if agree(av) and S.count("agree") >= 2 else "GROUPS FROM GALAXIES MISS, " + sd[6:].upper() if not agree(av) and S.count(sd) >= 2 else "CANNOT TELL"
        fr, out = [], []; D = {(k, s): dense(O[k, s], k, f, s) for k in KD for s in SEEDS}
        def row(nm, a, b): t = agree(a) != agree(b); fr.extend([nm] * t); P("    %-46s %s: %s%s (main %s)" % (nm, fm(a), side(a), ", TURNS IT" if t else "", fm(b)))
        for nm, r in (("(a) another draw", "draw"), ("(b) points of half the weight", "half")):
            z = [got(k, f, 21, r) for k in KD]
            if all(z): row(nm + ", start 21", [miss(f, o["q"], k) for o, k in zip(z, KD)], [m[k][0] for k in KD])
            else: out.append(nm)
        row("(c) round the densest cold place", [float(np.mean([miss(f, D[k, s][0], k) for s in SEEDS])) for k in KD], av); row("(d) the last 1 Gyr", [float(np.mean([miss(f, O[k, s]["qlast"], k) for s in SEEDS])) for k in KD], av); row("(e) groups 20 per cent lighter", [z + math.log10(.8) for z in av], av)
        z = [got(k, f, 21, "all") for k in KD]
        if all(z): row("(f) all charge meets, start 21", [miss(f, o["q"], k) for o, k in zip(z, KD)], [m[k][0] for k in KD])
        else: out.append("(f) all charge meets")
        P("    rows not run: %s" % ("; ".join(out) or "none"))
        for r in ("half", "all"):
            for k in KD:
                o = got(k, f, 21, r)
                if o and not all(got(j, f, 21, r) for j in KD): P("    beside, start 21, %s, one body only, no row: %s %+.3f (main %+.3f)" % (r, k, miss(f, o["q"], k), m[k][0]))
        o = got(KD[0], f, 21, "mend")
        if o:
            A, B, C = (ends(q) for q in (OLDRUNS + "/group1_canonical_s21_nopush_end.npz", path(KD[0], f, 21)[:-5] + "_end.npz", path(KD[0], f, 21, "_mend")[:-5] + "_end.npz")); N = np.linalg.norm
            P("    beside, ADDENDUM_A, gas alone, start 21, each body's own push taken off: miss %+.3f (main %+.3f)" % (miss(f, o["q"], KD[0]), m[KD[0]][0]))
            for nm, Z in (("voting run", B), ("mended", C)): P("      %-10s against no push: body %.0f kpc away, speed within 1 Mpc differs %.0f km/s, mean speed of the box differs %.1f km/s" % (nm, N(Z[0] - A[0]), N(Z[1] - A[1]), N(Z[2] - A[2])))
        for k in KD:
            z = nopush(k, f, 21, "_half"); P("    beside, no push with points of half the weight, start 21, %s: %+.3f" % (k, miss(f, z["q"], k)))
        for s in (31, 32):
            for r in ("draw", "half"):
                z = [got(k, f, s, r) for k in KD]
                for k, o in zip(KD, z):
                    if o: P("    beside, start %d, %s, %s: %+.3f (main %+.3f)" % (s, r, k, miss(f, o["q"], k), m[k][SEEDS.index(s)]))
        e = [got(k, f, "e0.4") for k in KD]; e = [miss(f, o["q"], k) if o else math.nan for o, k in zip(e, KD)]; P("    beside, round start, history 0.4: %s (LGR1, GWP13's law %s); lumps make the groups lighter by %s" % (fm(e), fm([miss(f, old(k, f, "e0.4")["q"], k) for k in KD]), fm([a - b for a, b in zip(av, e)])))
        for r in ("", "half", "draw", "all", "mend"):
            for s in SEEDS + ("e0.4",):
                for k in KD:
                    o = got(k, f, s, r)
                    if o: a = o["meetings"]; P("    %s %s%s: miss %+.3f | q %s | free share %s | body %.2f, M200 %.2e, heavy %.3f, %d galaxies fell in%s | touches %d, breakings %d, passed %d; drawn over asked %.4f, 2 x meetings over asked %.3f, largest odds in a round %.2f, most cuts %d" % (s, k, tag(r), miss(f, o["q"], k), " ".join("%.2f" % z for z in o["q"]), " ".join("%.2f" % (1 - z) for z in o["calm"]), o["body"], o["M200"], o["heavy"], len(o["fell"]), "; densest %.0f kpc off" % D[k, s][1] if (k, s) in D and not r else "", a["soft"], a["broke"], a["passed"], a["drew"] / a["odds"], 2 * (a["soft"] + a["broke"] + a["passed"]) / a["odds"], a["most"], a["cut"]))
        P("  WORD %s: %s%s, one program" % (f, wd, ", FRAGILE (%s)" % "; ".join(fr) if fr else "")); J[f] = dict(word=wd, fragile=fr, mean=av, seeds=m, control=cav, control_seeds=W["no push (LGR1's)"][3], not_run=out)
    P("radii 50 100 150 200 300 500 700 1000 kpc"); P("\n" + END); json.dump(J, open(HERE + "/lgr2_grade.json", "w"), indent=0); open(HERE + "/lgr2_grade.out", "w").write("\n".join(LG) + "\n")
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "one":
        assert known(), "known answers first"; k, f, s = a[1:4]; r = a[4] if len(a) > 4 else ""; s = s if s[0] == "e" else int(s); usemend() if r == "mend" else None; go(k, f, s, tag(r), law=ROW[r], n=M.FINE if r == "half" else 128)
    if a[0] == "grade": grade()
