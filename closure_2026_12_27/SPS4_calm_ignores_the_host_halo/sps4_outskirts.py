"""SPS4, by hand: host outskirts under SPS1 and under the reworked actions (a1 and a3 give the same static pull).

Round host of total mass M, ordinary share M_b = M/6.41 (cosmic ratio 5.41, FITTED), stirred M_s = M - M_b
inside its splashback radius r_sp (set by hand, as SPS1's table). Outside r_sp the calm share S = 1.
  SPS1:   g = law(G M/r^2)                      (calm answers the total, stirred included)
  SPS4:   g = law(G M_b/r^2) + G M_s/r^2        (calm answers ordinary matter only; stirred pulls as Newton)
  law_b:  g = law(G M_b/r^2)                    (the law from ordinary matter alone, nothing else)
law(y) = (y + sqrt(y^2 + 4 a0 y))/2, simple mu, a0 = 1.2e-10 m/s^2 (nominal). No data, no vote.
Last columns: the share of the pull on stars that a STIRRED clump at that place does not feel in SPS4
(reciprocity: stirred ignores the calm mass), h(G M_b/r^2)/g_SPS4.
Run: python3 sps4_outskirts.py > sps4_outskirts.out
"""
import math
G, a0, Msun, Mpc, kpc = 6.674e-11, 1.2e-10, 1.989e30, 3.0857e22, 3.0857e19
law = lambda y: 0.5 * (y + math.sqrt(y * y + 4 * a0 * y))
fb = 1 / 6.41
print("host M [Msun] | r [Mpc] | SPS1/law_b | SPS4/law_b | SPS1/SPS4 | M_eff(<r)/M SPS1 | SPS4 | law_b | missed by a stirred clump")
for M, rsp in [(1e15, 2.0), (1e14, 1.2), (1e13, 0.6), (1e12, 0.3)]:
    m = M * Msun
    for lab, rr in [("r_sp", rsp), ("2 r_sp", 2 * rsp), ("5 Mpc", 5.0)]:
        if rr < rsp:
            continue
        r = rr * Mpc
        yt, yb = G * m / r**2, G * m * fb / r**2
        g1, gb = law(yt), law(yb)
        g4 = gb + (yt - yb)
        miss = (gb - yb) / g4
        me = lambda g: r**2 * g / G / m
        print(f"{M:.0e} | {rr:.1f} ({lab}) | {g1/gb:.2f} | {g4/gb:.2f} | {g1/g4:.2f} | {me(g1):.2f} | {me(g4):.2f} | {me(gb):.2f} | {miss:.2f}")
print("large radius: SPS1/law_b -> sqrt(6.41) = %.3f ; SPS4/law_b -> 1" % math.sqrt(6.41))
print()
print("A stirred satellite of a calm lone galaxy (no stirred host halo), ordinary mass 6e10 Msun:")
for rk in (50, 100, 250):
    r = rk * kpc
    yb = G * 6e10 * Msun / r**2
    print(f"  r = {rk} kpc: law's extra / whole pull on its stars = {(law(yb)-yb)/law(yb):.2f} (its stirred halo misses this share)")
