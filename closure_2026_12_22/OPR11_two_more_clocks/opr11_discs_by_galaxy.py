"""OPR11, after the blind program: the price in discs counted galaxy by galaxy, not point by point; and the law's own miss at the same places. Filled = g_N + D0 a0 (halo goes on past every measured point); a halo that ends sooner pulls less. python3 -B opr11_discs_by_galaxy.py -> .out. Information only; kappa = 1/2, 5.41 and L* FITTED."""
import io, contextlib, os
H = os.path.dirname(os.path.abspath(__file__)); src = open(H + "/opr11_discs.py").read().split('P("T3:')[0].replace("os.path.dirname(os.path.abspath(__file__))", "H")
with contextlib.redirect_stdout(io.StringIO()): exec(src)
L = []; out_ = H + "/opr11_discs_by_galaxy.out"; md = np.median
for f, a in A0.items():
    law = lambda gb: (gb + np.sqrt(gb ** 2 + 4 * a * gb)) / 2; al = np.array([np.log10(g[3][-1] / law(g[2][-1])) for g in G]); P(f"{f}: all {len(G)} last points over the law: median {md(al):+.3f}, spread {np.percentile(al, 84) - np.percentile(al, 16):.2f} between the 16th and 84th per cent")
    for y0 in (.10, .13, .14, .15, .16):
        D0 = y0 / (1 + y0); q = []
        for n, r, gb, go, e in G:
            m = law(gb) < y0 * a
            if m[-1]: q.append((n, np.log10(go[-1] / (gb[-1] + D0 * a)), 2 * e[-1] / np.log(10), np.log10(go[-1] / law(gb[-1])), md(np.log10(go[m] / (gb[m] + D0 * a))), md(np.log10(go[m] / law(gb[m]))), r[-1]))
        x = np.array([k[1:] for k in q]); P(f"  y0 {y0:g}: {len(q)} galaxies; last points, median: over filled {md(x[:, 0]):+.3f}, over the law {md(x[:, 2]):+.3f}; each galaxy's points beyond the rim, median of medians: over filled {md(x[:, 3]):+.3f}, over the law {md(x[:, 4]):+.3f}")
        if y0 == .13:
            for k in q: P("      %-9s last point at %5.1f kpc: over filled %+.3f, over the law %+.3f, speed error %.3f" % (k[0], k[6], k[1], k[3], k[2]))
open(out_, "w").write("\n".join(L) + "\n")
