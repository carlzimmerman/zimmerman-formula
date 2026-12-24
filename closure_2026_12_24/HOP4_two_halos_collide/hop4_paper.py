"""HOP4, on paper: what one push costs against two in the same place, beside what a merger of two equal halos sets free. Finished round halos on the law, no simulation.
python3 -B hop4_paper.py -> hop4_paper.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os
import numpy as np
I = lambda f, r: float(np.sum((f[1:] + f[:-1]) * np.diff(r)) / 2)
G = 4.49852e-6; D0 = .08 / 1.08; EPS = .003; OUT = []
def say(s): print(s); OUT.append(s)
def halo(M, a0):
    a = {1e10: 2., 5e9: 1.5, 1e11: 4., 5e10: 3.2, 3e11: 6., 1.5e11: 4.7}[M]          # Hernquist length (kpc): only shapes the middle
    r = np.geomspace(.02, 2000, 40001); Mb = M * (r / (r + a)) ** 2; gN = G * Mb / r ** 2; g = (gN + np.sqrt(gN ** 2 + 4 * a0 * gN)) / 2; D = (g - gN) / a0; k = D >= D0
    r, Mb, D = r[k], Mb[k], D[k]; Mc = D * a0 * r * r / G; Mt = Mb + Mc; F = lambda D: -np.log(1 - D) - D + EPS * D * D / 2; u = a0 ** 2 / (4 * np.pi * G) * 4 * np.pi * r * r
    grav = I(G * Mt * np.gradient(Mt, r) / r, r); one = I(F(D) * u, r); two = 2 * I(F(D / 2) * u, r); return dict(R=r[-1], calm=Mc[-1] / M, grav=grav, one=one, two=two, B=grav - one)
for f, a0 in (('canonical', 9.3603e-11), ('alt', 1.1312e-10)):
    a0 *= (3.15576e16) ** 2 / 3.0857e19
    for M in (1e10, 1e11, 3e11):
        J, H = halo(M, a0), halo(M / 2, a0); free = 1 - 2 * H['B'] / J['B']; price = (J['one'] - J['two']) / J['B']; purse = free + price
        say('%-9s %.0e Msun: R %.0f kpc, calm/ordinary %.1f, push energy %.3f of |gravity|. Per binding of the joined halo: a merger sets free %.3f; one push costs %.3f more than two in the same place; so the pair has %.3f to spend while still two and keeps %.3f once one. Warmth falls to %.2f of what it was; if warmth counts like a simple gas, a mark must carry at least %.1f k of order per bit' % (f, M, J['R'], J['calm'], J['one'] / J['grav'], free, price, purse, free, free / purse, 1.5 * np.log(purse / free) + np.log(2)))
say('Two marks: equal halves, mixed, and no threshold for the halves (with it the price is larger). Purse: all energy counted as warmth, none as motion, own warmth of the halos left out. HOP4; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled')
open(os.path.dirname(os.path.abspath(__file__)) + '/hop4_paper.out', 'w').write('\n'.join(OUT) + '\n')
