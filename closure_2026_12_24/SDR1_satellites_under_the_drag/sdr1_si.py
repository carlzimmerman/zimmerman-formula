"""SDR1: the deciding numbers once more, by hand, in SI, with none of the lane's programs. python3 -B sdr1_si.py -> sdr1_si.out. Information only; adopts nothing."""
from math import sqrt, pi, exp
G, Ms, kpc, Gyr = 6.6743e-11, 1.98841e30, 3.0856776e19, 3.15576e16; L = []
def say(s): print(s); L.append(s)
for foot, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    Mb = 6.6e10 * Ms; gc_edge = .0741 * a0; g_edge = .0741 / (1 - .0741) * a0; gN = g_edge ** 2 / (a0 + g_edge)
    say("%s: edge of the host: pull there %.2e m/s2, ordinary pull %.2e, radius %.0f kpc (point mass)" % (foot, g_edge, gN, sqrt(G * Mb / gN) / kpc))
    r = 50 * kpc; gN = G * Mb / r ** 2; g = gN / 2 + sqrt(gN ** 2 / 4 + a0 * gN); d = lambda r: (lambda n: a0 * n / (a0 + n) * r * r / G)((lambda q: q / 2 + sqrt(q * q / 4 + a0 * q))(G * Mb / r ** 2))
    rho = (d(1.001 * r) - d(.999 * r)) / (.002 * r) / (4 * pi * r * r); n = 500 * .1 * 2e5 * rho * Gyr   # 1 cm2/g = 0.1 m2/kg
    say("  at 50 kpc: pull %.2e m/s2, calm charge %.2e kg/m3, meetings %.1f per charge and Gyr, loss of speed %.2f per Gyr; one touch at 250 km/s: %.1f km/s" % (g, rho, n, n * .075, .075 * 250))
    M = 5e5 * Ms; R = .256 * 1.3048 * kpc; hold = (a0 * .0741 * 1.0) ; hv = 3 * 9550. ** 2 / (R * 1.0)
    r = 82 * kpc; gN = G * Mb / r ** 2; g = gN / 2 + sqrt(gN ** 2 / 4 + a0 * gN)
    say("  Draco at 82 kpc: the Galaxy's pull on its stars %.2e m/s2; pull that its measured spread asks for at the half-light radius (3 s^2/r) %.2e; what the theory's own calm charge can give there, about D0 a0 to 0.1 a0: %.1e to %.1e" % (g, hv, .0741 * a0, .1 * a0))
    say("  so with the host's push the stars and the charge part by the half-light radius in %.0f million years (r = g t^2 / 2)" % (sqrt(2 * R / g) / Gyr * 1000))
    D = a0 * g / (a0 + g) / a0; say("  and the charge pushes itself apart: at the host's D = %.2f its push on itself is %.2f to %.2f times its own pull on itself" % (D, 1 / (1 - D), 1 / (1 - D) ** 2))
open("sdr1_si.out", "w").write("\n".join(L) + "\n")
