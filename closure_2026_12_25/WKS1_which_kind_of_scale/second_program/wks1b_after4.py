"""WKS1, second program, after the word, no votes: the sealed program blows up the errors of all measured curves by one factor (1.54). By itself SPARC asks for 1.64, Apertif for 1.03, WALLABY for 1.19. Here each survey gets its own
python3 -W ignore -B wks1b_after4.py FOOT
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os
foot = sys.argv[1]; sys.argv = ["x", "none"]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, wks1b as W
I = W.load(); T = W.tab("base", foot); Y = W.sealed(); k = W.masks(I); src = I["curd_src"][I["cur_id"]]; mb = I["cur_mb"][I["cur_id"]]; full = {w: W.gram(I, T, w, Y[w], k[w]) for w in W.WIT}
def add(parts): return dict(parts[0], M=sum(p["M"] for p in parts))
def line(n, R): lo = R["S"].min(); W.say("  %-44s %-32s above the best: " % (n, R["word"]) + " ".join("%s %.1f" % (a, s - lo) for (a, _), s in zip(W.KINDS, R["S"])) + " constant %.1f | miss %.1f | Moster %+.1f lensing %+.1f Behroozi %+.1f" % (R["S"][-1] - lo, R["miss"], *(R["hal"] - lo)))
W.say("== %s" % foot); line("as sealed, one factor", W.judge(T, full))
for name, m in (("each survey its own factor", src > -1), ("the same, discs below 10^9 out of the curves", mb >= 9), ("the same, last ring only", I["cur_u"] >= .93), ("the same, rings beyond 0.6", I["cur_u"] >= .6)):
    P = [W.gram(I, T, "cur", Y["cur"], m & (src == c)) for c in range(3)]; G = dict(full, cur=add(P)); R = W.judge(T, G); line(name, R); line("   only straight slopes speak", W.judge(T, G, None, True))
    if m.all(): W.say("   factors: " + " ".join("%.2f" % p["note"]["own"] for p in P)); line("   all widths out", W.judge(T, dict(cur=G["cur"], com=full["com"]))); line("   companions out", W.judge(T, dict(cur=G["cur"], wid=full["wid"]))); line("   the curves alone", W.judge(T, dict(cur=G["cur"])))
W.fin("after4_%s" % foot)
