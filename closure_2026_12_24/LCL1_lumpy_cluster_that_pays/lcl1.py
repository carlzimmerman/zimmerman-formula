"""LCL1 runs and grade (FROZEN_CRITERIA.md 6bc93a939c, sections 2 to 4).
  python3 -W ignore -B lcl1.py run TAG [FOOTING]   -> the runs of that tag, stored. TAG: law (part one's vote), price (part two's vote); rows: law_draw, price_draw, price_a24, price_line3, price_A
  python3 -W ignore -B lcl1.py grade               -> lcl1_grade.out / .json (part two only where it was run)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from lcl1_lib import *
TAGS = dict(law={}, price=dict(alpha=3.), law_draw=dict(seed=2), price_draw=dict(alpha=3., seed=2), price_a24=dict(alpha=2.4), price_line3=dict(alpha=3., line=1 / 3), price_A=dict(alpha=3., reading="A")); FIRST = dict(xcop=(12,), clash=(12,)); LG = []; POOR = 4.0e12
def P(s=""): print(s, flush=True); LG.append(s)
known = lambda: all(os.path.exists(HERE + "/" + f) and w in open(HERE + "/" + f).read() for f, w in (("lcl1_check.out", "ALL PASS"), ("lcl1_MUTATE.out", "refused, exit 1")))
def got(k, f, s, tag): p = path(k, f, s, tag) + ".json"; return Q4.read(json.load(open(p)), f) if os.path.exists(p) else None
ctl = lambda k, f, s: T4.get(k, f, 0, s, "_nopush"); ln = Q4.ln; J3 = list(RAD).index(300.)
d100, b100, b300 = (lambda o: ln(o["qd"].mean())), (lambda o: ln(o["qt"][:, 1].mean())), (lambda o: ln(o["qt"][:, J3].mean())); late = lambda o: ln(o["qd"][len(o["qd"]) // 2:].mean())
def C(ob, f, O, fn, key=100., pick=np.mean, **kw):
    """TCL4's C: O[kind] the runs; pick: mean of the starts, or max, the kindest"""
    return T4.score(ob, f, *[float(pick([fn(o) for o in O[k]])) for k in KD], key=key, **kw)
near = lambda c, c0: abs(c) < 3 or abs(c) <= abs(c0) + .5
def word(ob, f, O, W, fn=d100, key=100., heavy=None):
    """section 4. O: the runs, W: the control on the same starts"""
    a, a0 = C(ob, f, O, fn, key)[0], C(ob, f, W, fn, key)[0]; b, b0 = C(ob, f, O, b300, 300.)[0], C(ob, f, W, b300, 300.)[0]; z = C(ob, f, O, fn, key, np.max); top = max(o["heaviest"][0] for k in KD for o in O[k])
    return ("LUMPY CLUSTERS COME OUT" if near(a, a0) and near(b, b0) else "THEY DO NOT" if z[0] >= 5 and min(z[2], z[3]) >= 3 and top < POOR else "IN DOUBT"), a, b, z, top, a0, b0
def grade():
    ob = T4.observed(); J = {}; P("C: distance to the real clusters in errors at 100 / 300 kpc, plus is too light; line 3, or the control and 0.5\n")
    for f in FT:
        W = {k: [ctl(k, f, s) for s in STARTS[k]] for k in KD}; W1 = {k: W[k][:1] for k in KD}; P("%s. The control, no push: C %+.2f / %+.2f; ln K/K_law at 100 kpc %s; on the law C would be %+.2f" % (f, C(ob, f, W, d100)[0], C(ob, f, W, b300, 300.)[0], "; ".join("%s %s" % (k, " ".join("%+.2f" % d100(o) for o in W[k])) for k in KD), T4.score(ob, f, 0, 0)[0]))
        for part, name in (("law", "part one, the law on record"), ("price", "part two, leaving a halo has its price")):
            O = {k: [got(k, f, s, part) for s in STARTS[k]] for k in KD}
            if any(o is None for k in KD for o in O[k]): P("  %s: not run, or not finished" % name); continue
            w, a, b, z, top, a0, b0 = word(ob, f, O, W); w = w if known() else "NOT EVALUABLE"; fr, out = [], []
            P("  %s: %s\n    C %+.2f / %+.2f (X-COP alone %+.1f, CLASH alone %+.1f); at the kindest starts %+.2f; heaviest place anywhere %.1e Msun (poorest real cluster %.1e)" % (name, w, a, b, *C(ob, f, O, d100)[2:], z[0], top, POOR))
            for k in KD:
                for s, o in zip(STARTS[k], O[k]): n = o["meetings"]; P("    %s like %d: ln K/K_law %+.2f (body %+.2f; at 300 %+.2f), %.0f kpc off the body, core %d points, heavy %.3f, fine part %d; free share inside 100 300 1000 kpc %s; M200 %.1e, body %.2f; heaviest place %.1e, %.0f kpc off; touches %d, breakings %d, passed %d%s; %.0f min" % (k.upper(), s, d100(o), b100(o), b300(o), np.mean([q["dens"][0] for q in o["last"]]), o["core"]["points"], o["core"]["heavy"], o["wide"], " ".join("%.2f" % (1 - o["calm"][list(RAD).index(r)]) for r in (100., 300., 1000.)), o["M200"], o["body"], *o["heaviest"], n["soft"], n["broke"], n["passed"], "; could not pay %d, of the broken bits %.3f belonged, by N (under 1e11, then half decades) %s, most that belonged to one halo %.1e" % (n["held"], n["own"] / max(n["bits"], 1), n["byN"], n["Nmax"]) if part == "price" else "", o["sec"] / 60))
            def row(nm, x): fr.extend([nm] * (x[0] != w)); P("      %-34s C %+.2f / %+.2f %s%s" % (nm, x[1], x[2], x[0], ", TURNS IT" if x[0] != w else ""))
            row("(d) the body as centre", word(ob, f, O, W, b100)); row("(e) masses 20 per cent lower", word(ob, f, O, W, key="low")); row("(f) the last 1 Gyr", word(ob, f, O, W, late)); O1_ = {k: O[k][:1] for k in KD}; w1 = word(ob, f, O1_, W1); P("      first start of each kind alone     C %+.2f / %+.2f %s" % (w1[1], w1[2], w1[0]))
            for nm, tg in (("(a) another draw", part + "_draw"),) + ((("(b) alpha 2.4", "price_a24"), ("(c) line of rest a third", "price_line3"), ("no vote: reading A", "price_A")) if part == "price" else ()):
                R = {k: [got(k, f, s, tg) for s in FIRST[k]] for k in KD}
                if any(o is None for k in KD for o in R[k]): out.append(nm); continue
                x = word(ob, f, R, W1); t = x[0] != w1[0] and nm[0] == "("; fr.extend([nm] * t); P("      %-34s C %+.2f / %+.2f %s (vote on the same starts %s)%s" % (nm, x[1], x[2], x[0], w1[0], ", TURNS IT" if t else ""))
            P("    rows not run: %s" % ("; ".join(out) or "none")); P("  WORD %s, %s: %s%s, one program" % (f, name, w, ", FRAGILE (%s)" % "; ".join(fr) if fr else "")); J["%s|%s" % (f, part)] = dict(word=w, C100=a, C300=b, kindest=z[0], fragile=fr, not_run=out, heaviest=top)
        P()
    P(END); json.dump(J, open(HERE + "/lcl1_grade.json", "w"), indent=0); open(HERE + "/lcl1_grade.out", "w").write("\n".join(LG) + "\n")
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "run":
        assert known(), "known answers first"
        for f in (a[2],) if len(a) > 2 else FT:
            for i in range(2):
                for k in KD:
                    S = (STARTS if a[1] in ("law", "price") else FIRST)[k]
                    if i < len(S): go(k, f, S[i], a[1], TAGS[a[1]])
    if a[0] == "grade": grade()
