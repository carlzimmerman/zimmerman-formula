"""KWH1B: the curve of halos in kpc for a few galaxies, for the page. No data. python3 -B kwh1b_curve.py -> kwh1b_curve.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from kwh1b_halos import *
L = []
def P(s=""): print(s, flush=True); L.append(s)
P("KWH1B: one curve of halos per galaxy, footing and stiffness. depth: extra constant C - C* beyond the largest core alone, in units a0 r_M; radii in kpc; dip: pull at the end of the gap over the law's")
for t, mu in ((.8, 6.3), (.8, 10.), (.5, 3.5), (.5, 5.), (.5, 6.3)):
    use(t)
    for ft in FT:
        for M in (3e10, 1e11, 3e11):
            r = float(rM(M, ft)); m = (mu / 1e3 * r) ** 2; S, inf = solve(m, [10., 15., 20., 30., 60., 100., 150.]); xs, Cs = largest_core(m)
            P(f"theta {t:g} mu {mu:g} {ft} M_b {M:.0e}: largest core alone {xs*r:.0f} kpc, share {inf['Xb']:.1f}; jumps in the share " + (", ".join(f"{a:.1f} to {b:.1f}" for a, b in inf["jumps"]) or "none"))
            P("    " + "; ".join(f"X {s[3]:.0f}: " + ("core alone" if s[1] is None else f"depth +{s[0]-Cs:.2f}, core {s[1][0]*r:.0f}, shell {s[1][1]*r:.0f} to {math.exp(s[2][0])/mu*1e3:.0f}, dip {ell0(s[1][0])/ell0(s[1][1]):.2f}, share in the core {ell0(s[1][0])-1:.1f}") for s in S))
P(END); open(os.path.join(HERE, "kwh1b_curve.out"), "w").write("\n".join(L) + "\n")
