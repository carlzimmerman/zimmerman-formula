"""SPS1 D12, by hand: where the law is added on top of a full (stirred) halo.

Outside a host's splashback radius r_sp the calm fluid answers the TOTAL pull, which includes the
host's stirred halo. Round, simple mu: inside r_sp S = 0 (Newton), outside S = 1:
    mu(g/a0) g = G M / r^2,  M = host total mass (ordinary + stirred), held fixed outside r_sp.
Effective mass r^2 g / G. The calm layer at r_sp is r_sp^2 g(r_sp+)/G - M.
Numbers: a0 = 1.2e-10 m/s^2 (nominal), r_sp chosen by hand. No data. No vote.
Run: python3 sps1_outskirts.py > sps1_outskirts.out
"""
import math
G, a0, Msun, Mpc = 6.674e-11, 1.2e-10, 1.989e30, 3.0857e22

def g_law(gN):
    return 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0))

print("host M [Msun] | r_sp [Mpc] | gN(r_sp)/a0 | layer/M | v_flat [km/s] | M_eff(<2 r_sp)/M | M_eff(<5 Mpc)/M")
for M, rsp in [(1e15, 2.0), (1e14, 1.2), (1e13, 0.6), (1e12, 0.3)]:
    m = M * Msun; r = rsp * Mpc
    gN = G * m / r**2
    layer = r**2 * g_law(gN) / G / m - 1
    vflat = (G * m * a0) ** 0.25 / 1e3
    r2 = 2 * r; r5 = 5 * Mpc
    me2 = r2**2 * g_law(G * m / r2**2) / G / m
    me5 = r5**2 * g_law(G * m / r5**2) / G / m if r5 > r else float('nan')
    print(f"{M:.0e} | {rsp:.1f} | {gN/a0:.3f} | {layer:.2f} | {vflat:.0f} | {me2:.2f} | {me5:.2f}")
print("Lone galaxy (no stirred core): the calm fluid answers ordinary matter alone; nothing on top.")
