"""WLS1, after the reading: no rule for alone at all. Every star-forming galaxy of the list, plain random points; company can only add light"""
import wls1_grade as g; from wls1_grade import *; F = Field(reps=(("main", range(4), True),)); m = F.tm(); d = F.d; A = (0, 1, 2, 3); O_ = open(os.path.join(H, "wls1_all.out"), "w"); sat = d.sat.values
def P(s): print(s, flush=True); O_.write(s + "\n")
for ft in FT:
    for nm, cut in (("every galaxy", None), ("those the group list calls centrals", ~sat), ("new ones", ~d.old.values), ("LSP1's range", d.old.values)):
        B = F.sums(names(ft), cut=cut); e = [(m * B.sum(0)[..., 2])[:, :, slice(*r)].sum() / (m * B.sum(0)[..., 7])[:, :, slice(*r)].sum() for r in (NEAR, OUT)]
        for t, b in (("company left in", 0.), ("company at the group list's halo masses", 1.), ("company as measured", None)): r = main(B, m, A, b=b); P(f"[{ft}] {nm}, {t}: near {r['near']:.3f} +- {r['en']:.3f} far {r['far']:.3f} +- {r['ef']:.3f} Q {r['Q']:.2f} +- {r['eQ']:.2f}, from the law's 1 {r['L']:+.1f}, from the ordinary halo's {r['h']:.2f} {r['H']:+.1f}" + (f"; company, b = 1, near {e[0]:+.2f} far {e[1]:+.2f}" if b == 0 else f"; b {r['b']:.2f} +- {r['eb']:.2f}" if b is None else ""))
        v, s, _ = jack(lambda x: heights(x, m, A, 0., 0, ALL, [(q, q + 1) for q in range(2, NR)]), B); P("      by ring " + " ".join(f"{a:.2f}({b:.2f})" for a, b in zip(v, s)))
