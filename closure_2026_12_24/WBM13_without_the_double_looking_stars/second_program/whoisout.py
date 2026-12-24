"""Second program, no speeds: whom do the cuts leave out?   python3 -B whoisout.py -> whoisout.out"""
from readings import *
from stats import keeps
Z = np.load(os.path.join(TMP, "sign.npz")); print("mirror = my sign, chance above 0.2;  weights = the rule's wording (a hidden star reddens a star by more than 0.03, chance above 0.2), from my skies' weights;  before = the same chance when the colours are not asked")
for l in WIDE:
    L = List(l); K, q, s = keeps(L); B = np.load(os.path.join(TMP, "post_blind_%s.npz" % l))["show"]; b = 1 - (1 - B[0]) * (1 - B[1]); f = L.p["MG"].max(0); r, w = Z[l + "|r"], Z[l + "|w"]; quiet = (abs(r) < w).all(0)
    print("\n%s: left out by mirror %.3f, by weights %.3f, by both %.3f; no star 0.05 too red leaves out %.3f; chance before the colours are asked above 0.2: %.3f of the pairs" % (NAME[l], (q > .2).mean(), (s > .2).mean(), ((q > .2) & (s > .2)).mean(), 1 - K["red05"].mean(), (b > .2).mean()))
    for c in FOOTS: y = L.y[c]; print("   %-9s left out of the weak / of the strong: mirror %.3f / %.3f  weights %.3f / %.3f; weak pairs left: %d of %d" % (c, (q[y < 1] > .2).mean(), (q[y > 4] > .2).mean(), (s[y < 1] > .2).mean(), (s[y > 4] > .2).mean(), (s[y < 1] <= .2).sum() if 0 else (q[y < 1] <= .2).sum(), (y < 1).sum()))
    for a, z in ((0, 6), (6, 8), (8, 9), (9, 10), (10, 13)):
        k = (f >= a) & (f < z)
        if k.sum() > 50: print("   fainter star MG %2d-%-2d n %5d  chance before %.2f | left out: mirror %.2f weights %.2f | of the pairs where both stars stand within one width of the line: mirror %.2f weights %.2f (share of such pairs %.2f)" % (a, z, k.sum(), np.median(b[k]), (q[k] > .2).mean(), (s[k] > .2).mean(), (q[k & quiet] > .2).mean(), (s[k & quiet] > .2).mean(), quiet[k].mean()))
