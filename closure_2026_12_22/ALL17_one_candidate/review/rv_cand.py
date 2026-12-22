#!/usr/bin/env python3
"""Reviewer's own code for the candidate (static form), written from the task text only; not the lane's library.
M(<r) = M_law(<r) + M_cold(<r). Lengths in kpc, masses in Msun, a0 in m/s^2. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
if not os.path.isdir(os.path.join(REPO, "closure_2026_12_21")): REPO = os.environ["RV_REPO"]
G, MSUN, KPC = 6.6743e-11, 1.98847e30, 3.0857e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; COLD = 5.41 / 6.41
UP = {"canonical": (0.19375, 8.360105, 4.311537), "alt": (0.1875, 8.381980, 6.230406)}
CURVES = {"C1": ("canonical", (1.000, 1.201, 3.614, 0.000)), "C2": ("canonical", (0.920, 0.704, 13.457, 3.002)), "A1": ("alt", (1.000, 2.878, 4.824, 0.965)),
          "law_can": ("canonical", None), "law_alt": ("alt", None)}
_c = json.load(open(os.path.join(REPO, "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT33_wanted_share/nwt33_count.json")))
_lb, _lm = np.array(_c["gal_lgMb"]), np.array(_c["gal_lgM200"])
m = lambda x: np.log1p(x) - x / (1 + x)


def M200_of(Mb):
    l = np.log10(np.asarray(Mb, float)); return 10 ** (l + np.interp(l, _lb, _lm - _lb))


def rhoc(z, H0=70.0, om=0.315):                                                    # Msun / kpc^3
    H = H0 * 1e3 / (1e3 * KPC) * math.sqrt(om * (1 + z) ** 3 + 1 - om); return 3 * H * H / (8 * math.pi * G) * KPC ** 3 / MSUN


def cR(M200, z):
    M200 = np.asarray(M200, float); return 5.71 * (M200 / (2e12 / 0.7)) ** -0.084 * (1 + z) ** -0.47, (M200 / (4 / 3 * math.pi * 200 * rhoc(z))) ** (1 / 3)


def vesc(M200, z):                                                                 # km/s
    c, R = cR(M200, z); return np.sqrt(2 * G * M200 * MSUN / (R * KPC) * c * c / ((1 + c) * m(c))) / 1e3


def share_puff(v, foot, q):
    v = np.asarray(v, float); s0, ks, p0, kp = q; b, x0, n = UP[foot]
    lo_s = lambda w: np.minimum(1.0, s0 * (w / 500.0) ** -ks); lo_p = lambda w: np.maximum(1.0, p0 * (w / 500.0) ** -kp)
    up_s = lambda w: b + (1 - b) / (1 + np.exp(n * (x0 - np.log(w))))
    t = np.clip(np.log(v / 1000.0) / math.log(1.7), 0, 1); s1, p1, s2 = lo_s(1000.0), lo_p(1000.0), up_s(1700.0)
    s = np.where(v < 1000, lo_s(v), np.where(v > 1700, up_s(v), s1 + (s2 - s1) * t)); p = np.where(v < 1000, lo_p(v), np.where(v > 1700, 1.0, p1 + (1.0 - p1) * t)); return s, p


def M_cold(r, Mb, z, foot, q, M200=None):
    if q is None: return np.zeros(np.broadcast(np.asarray(r, float), np.asarray(Mb, float)).shape)
    M2 = M200_of(Mb) if M200 is None else np.asarray(M200, float); c, R = cR(M2, z); s, p = share_puff(vesc(M2, z), foot, q)
    return s * COLD * M2 * m(np.minimum(np.asarray(r, float) / (p * R), 1.0) * c) / m(c)


def M_law(r, Mb, foot): return 0.5 * Mb + np.sqrt(0.25 * Mb * Mb + Mb * A0[foot] * (np.asarray(r, float) * KPC) ** 2 / G / MSUN)


def M_tot(r, Mb, z, foot, q): return M_law(r, Mb, foot) + M_cold(r, Mb, z, foot, q)


if __name__ == "__main__":
    print("M_b, M200, R200 (kpc), c, v_esc, then s and p per curve; galaxies at z 0 and 0.3")
    for z in (0.0, 0.3):
        for lb in (8.0, 9.0, 9.5, 10.0, 10.5, 10.85, 11.0, 11.2, 11.5, 12.0):
            M2 = float(M200_of(10 ** lb)); c, R = cR(M2, z); v = float(vesc(M2, z))
            print(f"z {z} lgMb {lb:5.2f} lgM200 {math.log10(M2):6.3f} R200 {float(R):6.1f} c {float(c):5.2f} v {v:6.0f} | " + " | ".join(f"{k} s {float(share_puff(v, f, q)[0]):.3f} p {float(share_puff(v, f, q)[1]):.3f} Mc(<50)/Mb {float(M_cold(50.0, 10 ** lb, z, f, q)) / 10 ** lb:.2f}" for k, (f, q) in CURVES.items() if q))
