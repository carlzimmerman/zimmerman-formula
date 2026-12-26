"""Hand sums for the five other reasons. No fit. python3 sums.py"""
import math, sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / 'campaign_fresh_gravity'))
import CFG4_common as C4
G, R, K = C4.G_SI, C4.RHO_LAMBDA, C4.KPC
for f in C4.FOOTS:
    a0 = C4.A0[f]; o = []
    for q in C4.load_sparc():
        r = q['R'][-1] * K; g = (np.sign(q['Vgas'][-1]) * q['Vgas'][-1]**2 + .6 * q['Vdisk'][-1]**2 + .84 * q['Vbul'][-1]**2) * 1e6 / r / a0
        if g > 0: x = (-g + math.sqrt(g * g + 4 * g)) / 2; o.append((x * a0 / (4 * math.pi * G * r) / R, x / g))
    o = np.array(o); arm = a0 / (4 * math.pi * G * R); u = G * 1e11 * 1.989e30 / (300 * K)**2 / a0; M = (-u + math.sqrt(u * u + 4 * u)) / 2 * a0 * (300 * K)**2 / G
    print(f'{f}: extra weight at disc edges over dark energy: middle {np.median(o[:,0]):.0f}, least {o[:,0].min():.0f}; pressure can at most make 4 times the weight, and for a body at rest its total is nothing')
    print(f'   pairs of positive and negative mass, or a charge as in electricity: arms of 1 kpc need {arm/K:.1e} times the density or charge, of 1 parsec {arm/K*1e3:.1e}')
    print(f'   a charge does not bend light: whole pull over ordinary pull at disc edges is {1+np.median(o[:,1]):.1f}, and light is seen to bend by the whole')
    print(f'   gathering: the extra weight of 1e11 Msun inside 300 kpc is {M/1.989e30:.1e} Msun, all the dark energy in a ball of {(3*M/(4*math.pi*R))**(1/3)/K/1e3:.1f} Mpc')
