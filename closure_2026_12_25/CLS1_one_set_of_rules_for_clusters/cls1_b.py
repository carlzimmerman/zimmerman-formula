"""CLS1 test B, runs and grade (FROZEN_CRITERIA.md 0d1c74c1dd, section 3B).
  python3 -W ignore -B cls1_b.py run TAG FOOTING [FIRST|SECOND]   TAG: N (the vote), J (a row), N_draw     python3 -W ignore -B cls1_b.py grade -> cls1_b.out / .json
Words, control and C are LCL1's (lcl1.py), not retyped. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from cls1_lib import *
import lcl1 as W1
got = lambda k, f, s, tag: (lambda p: Q4.read(json.load(open(p)), f) if os.path.exists(p) else None)(path(k, f, s, tag) + ".json"); FIRST = {k: STARTS[k][:1] for k in KD}; ln = Q4.ln
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "run":
        assert "ALL PASS" in open(HERE + "/cls1_b_check.out").read(); I = dict(FIRST=(0,), SECOND=(1,)).get(a[3] if len(a) > 3 else "", (0, 1) if a[1] == "N" else (0,))
        for i in I:
            for k in KD: go(k, a[2], STARTS[k][i], a[1])
        print("done"); sys.exit()
    LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); ob = T4.observed(); J = {}; P("Test B. C: distance to the real clusters in errors at 100 / 300 kpc, plus is too light; line 3, or the control and 0.5\n")
    def line(o, k, s):
        n = o["meetings"]; P("    %s like %d: ln K/K_law %+.2f (body %+.2f; at 300 %+.2f), %.0f kpc off the body, core %d points, heavy %.3f; free share inside 100 300 1000 kpc %s; M200 %.1e, body %.2f; heaviest place %.1e; touches %d, between halos held off %d, breakings %d, settled kept from breaking %d, torn loose %d; %.0f min" % (k.upper(), s, W1.d100(o), W1.b100(o), W1.b300(o), np.mean([q["dens"][0] for q in o["last"]]), o["core"]["points"], o["core"]["heavy"], " ".join("%.2f" % (1 - o["calm"][list(RAD).index(r)]) for r in (100., 300., 1000.)), o["M200"], o["body"], o["heaviest"][0], n["soft"], n["strange"], n["broke"], n["kept"], n["torn"], o["sec"] / 60))
    for f in FT:
        W = {k: [W1.ctl(k, f, s) for s in STARTS[k]] for k in KD}; Wf = {k: W[k][:1] for k in KD}; P("%s. The control, ordinary halos: C %+.2f / %+.2f; ln K/K_law %s" % (f, W1.C(ob, f, W, W1.d100)[0], W1.C(ob, f, W, W1.b300, 300.)[0], "; ".join("%s %s" % (k, " ".join("%+.2f" % W1.d100(o) for o in W[k])) for k in KD)))
        O = {k: [got(k, f, s, "N") for s in STARTS[k]] for k in KD}; O1_ = {k: O[k][:1] for k in KD}; have1 = all(O1_[k][0] is not None for k in KD); full = all(o is not None for k in KD for o in O[k])
        for k in KD: [line(o, k, s) for s, o in zip(STARTS[k], O[k]) if o is not None]
        if have1: w1 = W1.word(ob, f, O1_, Wf); P("  first start of each kind alone: C %+.2f / %+.2f (the control there %+.2f / %+.2f) %s" % (w1[1], w1[2], w1[5], w1[6], w1[0]))
        if not full: P("  WORD %s: not finished\n" % f); continue
        w = W1.word(ob, f, O, W); P("  N, the vote: %s, C %+.2f / %+.2f (X-COP alone %+.1f, CLASH alone %+.1f); kindest starts %+.2f; heaviest place %.1e" % (w[0], w[1], w[2], *W1.C(ob, f, O, W1.d100)[2:], w[3][0], w[4])); fr, out = [], []
        def row(nm, x, ref): fr.extend([nm] * (x[0] != ref)); P("      %-34s C %+.2f / %+.2f %s%s" % (nm, x[1], x[2], x[0], ", TURNS IT" if x[0] != ref else ""))
        row("(d) the body as centre", W1.word(ob, f, O, W, W1.b100), w[0]); row("(e) masses 20 per cent lower", W1.word(ob, f, O, W, key="low"), w[0]); row("(f) the last 1 Gyr", W1.word(ob, f, O, W, W1.late), w[0])
        for nm, tg in (("reading J", "J"), ("another draw", "N_draw")):
            R = {k: [got(k, f, s, tg) for s in FIRST[k]] for k in KD}
            if any(o is None for k in KD for o in R[k]): out.append(nm); continue
            [line(R[k][0], k, FIRST[k][0]) for k in KD]; row(nm + ", first starts", W1.word(ob, f, R, Wf), w1[0])
        ok = {k: [i for i, o in enumerate(O[k]) if o["body"] >= .6] for k in KD}; HI = ["LUMPY CLUSTERS COME OUT", "IN DOUBT", "THEY DO NOT"]; last = w[0]      # D11: a start whose body went off with a small group; the row can only lower the word
        if any(len(ok[k]) < len(O[k]) for k in KD):
            if all(ok[k] for k in KD): x = W1.word(ob, f, {k: [O[k][i] for i in ok[k]] for k in KD}, {k: [W[k][i] for i in ok[k]] for k in KD}); row("(D11) only starts with a full body", x, w[0]); last = max((w[0], x[0]), key=HI.index)
            else: P("      (D11) no start of one kind has a full body"); last = max((w[0], "IN DOUBT"), key=HI.index); fr.append("no full body")
        P("      rows not run: %s" % ("; ".join(out) or "none")); P("  WORD %s: %s%s%s, one program\n" % (f, last, ", by the page alone %s" % w[0] if last != w[0] else "", ", FRAGILE (%s)" % "; ".join(fr) if fr else "")); J[f] = dict(word=last, by_the_page=w[0], C100=w[1], C300=w[2], control=[w[5], w[6]], fragile=fr, not_run=out, heaviest=w[4])
    P(END); open(HERE + "/cls1_b.out", "w").write("\n".join(LG) + "\n"); json.dump(J, open(HERE + "/cls1_b.json", "w"), indent=1)
