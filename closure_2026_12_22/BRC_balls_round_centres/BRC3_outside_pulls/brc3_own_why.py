"""BRC3 question 4, after the line was missed: which discs miss it, and why. Reads own_0.npz. nice -n 10 python3 -W ignore -B brc3_own_why.py -> brc3_own_why.out. Post hoc: changes no word. Information only; footings never pooled."""
from brc3_pull import *
OUT = []
def P(*a): print(*a, flush=True); OUT.append(" ".join(str(q) for q in a))
Z = np.load(os.path.join(B.SC, "own_0.npz")); pk, o = Z["pick"], Z["o"]; N = len(pk); near = np.full((N, 3), np.nan); S = np.load(ED + "/sources.npz"); cn = cnt[gid[own[pk]]]
for a, i in enumerate(pk):
    X, J = neighbours(i)
    if len(J) == 0: continue
    d = np.linalg.norm(X[:, 0], axis=1) * 1e3; m = Mb[J] / Mb[own[i]]; k = np.argmax(m ** .5 / d); near[a] = d[k] / (1.678 * RD[i]), m[k], d[k]
for f, ft in enumerate(B.FEET):
    al, wi = o[:, 0, 0, f], o[:, 0, 1, f]; c = wi.sum(1) / al.sum(1) - 1; bad = np.abs(c) >= .05; pn, p1, p2 = ((wi[:, q] - al[:, q]) / al.sum(1) for q in range(3)); P(f"[{ft}] {bad.sum()} of {N} discs change by 5 per cent or more at 10 R_e; weaker {int((c <= -.05).sum())}, stronger {int((c >= .05).sum())}. Parts of the change among them (median): Newton's mass inside {np.median(pn[bad]):+.3f}, T1 {np.median(p1[bad]):+.3f}, T2 {np.median(p2[bad]):+.3f}; alone T1 / T2 are {np.median(al[:, 1] / al.sum(1)):.3f} / {np.median(al[:, 2] / al.sum(1)):.3f} of the pull (median), {np.percentile(al[:, 1:].sum(1) / al.sum(1), 84):.3f} together at the 84th per cent")
    P("   by the neighbour that pulls hardest (sqrt mass over distance): " + "; ".join(f"within {hi} R_e {100*bad[(near[:, 0] >= lo) & (near[:, 0] < hi)].mean():.0f} per cent miss ({int(((near[:, 0] >= lo) & (near[:, 0] < hi)).sum())} discs)" for lo, hi in ((0, 30), (30, 60), (60, 120), (120, 300), (300, 1e9))))
    P("   by company: " + "; ".join(f"{nm} {100*bad[s].mean():.0f} per cent miss ({s.sum()})" for nm, s in (("alone", cn == 1), ("pairs to 4", (cn > 1) & (cn < 5)), ("groups of 5 or more", cn >= 5))) + f"; the line without discs that have a neighbour inside the 10 R_e sphere: {100*(~bad)[~(near[:, 0] < 10)].mean():.1f} per cent hold")
    nw = o[:, 0, 1, f, 0] / o[:, 0, 0, f, 0] - 1; P(f"   for comparison, Newton with the same halos and no T1, T2: change below 5 per cent for {100*(np.abs(nw)<.05).mean():.1f} per cent of discs")
    P("   other lines: change below 10 per cent for " + f"{100*(np.abs(c)<.1).mean():.1f}, below 20 for {100*(np.abs(c)<.2).mean():.1f} per cent of discs; speed is half of that")
open(os.path.join(B.HERE, "brc3_own_why.out"), "w").write("\n".join(OUT) + "\n")
