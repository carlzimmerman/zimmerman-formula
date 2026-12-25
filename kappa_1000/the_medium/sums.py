"""Hand sums for the other two kinds. No fit."""
import math
G, a0, Ms, Mpc, yr, c = 6.6743e-11, 9.3603e-11, 1.989e30, 3.0857e22, 3.15576e7, 299792458.
print('PAIRS THAT BREAK ONE BY ONE AND HEAL TWO BY TWO: broken share x with x^2/(1 - x) = u is form B itself')
for u in (1e-6, 1e-4, 1e-2, 1., 100.): x = (-u + math.sqrt(u * u + 4 * u)) / 2; print(f'   u = {u:g}: x = {x:.5f}, x^2/(1-x)/u - 1 = {x*x/(1-x)/u-1:.0e}')
rb = .0493 * 3 * (67.4e3 / Mpc)**2 / (8 * math.pi * G)
print(f'(a) broken by something that streams out of ordinary matter: the sum from all galaxies out to a distance D is u = 4 pi G rho_b D/a0 = {4*math.pi*G*rb*Mpc/a0:.1e} per Mpc')
for u, n in ((5e-4, 'law wanted at 300 kpc'), (5e-5, 'at 1 Mpc')): print(f'    below u = {u:g} ({n}) only if the stream dies out within {u*a0/(4*math.pi*G*rb)/Mpc:.1f} Mpc; out to 4000 Mpc it would be {4*math.pi*G*rb*4000*Mpc/a0:.2f}')
E = a0**2 / (4 * math.pi * G); M = 6e10 * Ms; R = .3 * Mpc; x = .1; tau = 2 * x * 50e6 * yr
P = E / tau * 4 * math.pi * G * M / a0 * R
print(f'(b) its bill: each healing gives up at least the work of the lean, {E:.2e} J/m^3 for all pairs; settling in 50 Myr where x = 0.1; out to 300 kpc: {P:.1e} W for 6e10 Msun, {P/M:.1e} W/kg, {P/M/c**2*yr:.1e} of the mass per year')
print('    the Sun loses about 1e-13 of its mass per year, light and wind together, and the planets\' orbits agree')
print('SUPERCONDUCTOR AT ITS CRITICAL TEMPERATURE: free energy + b B^(3/2) (Prange 1970), b > 0. A pull works on a medium as -P.g, so P = -dF/dg = -(3/2) b g^(1/2): the lean is against the pull and takes away from it. Right root, wrong sign.')
print('DARK ENERGY AS THE HEAT OF THE WAVES: s = 1.5 x 0.5135 x 3.00 c^3 =', round(1.5 * 1.3414872572509171 / 2.6123753486854883 * 1.7317**2, 2), 'c^3, so kappa = sqrt(4 pi/s) =', round(math.sqrt(4 * math.pi / (1.5 * 1.3414872572509171 / 2.6123753486854883 * 1.7317**2)), 2), 'c^-1.5')
