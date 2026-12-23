"""OPC1: the law's speed at the fibre's radius of each DESI disc (DTF1's published set-up: Bell star masses, xGASS gas, thin discs), and S = how much log speed moves with log a0."""
import numpy as np; from scipy.special import i0e, i1e, k0e, k1e; GG = 4.30091e-6; KM = 3.0856775814913673e13
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); GF = (3.2085, -.3772)
def gas(ms):
    import os, json, glob; HERE = os.path.dirname(os.path.abspath(__file__)); j = json.load(open(os.path.join(HERE, "..", "..", "closure_2026_11_19", "DTF1_desi_dr1_tully_fisher", "dtf1_canonical.json")))["gas_relations"]["G1"]; return 1.33 * 10 ** (np.minimum(j["a"] + j["b"] * ms, 1.) + ms)
def disc(r, M, h): y = r / 2 / h; return 2 * GG * M / h * y * y * (i0e(y) * k0e(y) - i1e(y) * k1e(y))
def speed(r, ms, h, a0): a = a0 / 1e3 * 3.0856775814913673e19 / 1e3; g = (disc(r, 10 ** ms, h) + disc(r, gas(ms), 2 * h)) / r; return np.sqrt(r * .5 * g * (1 + np.sqrt(1 + 4 * a / g)))
def miss(t, ft): r = t["at"] * 10 ** t["size"]; h = 10 ** t["hl"] / 1.678; a = A0[ft]; v = np.log10(speed(r, t["ms"], h, a)); return np.log10(t["V"]) - v, (np.log10(speed(r, t["ms"], h, a * 10 ** .1)) - np.log10(speed(r, t["ms"], h, a * 10 ** -.1))) / .2
