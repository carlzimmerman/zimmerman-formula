#!/usr/bin/env python3
"""FPP2 departure D1 (POST RESULT, not graded; changes no frozen word): is O6a's net self-force (R6 = 0.021 / 0.022 on the
frozen 200 kpc grid) real, or phantom density cut off at the box edge?
Identity used: the force of the phantom on the baryons equals minus the force of the baryons on the phantom (Newton's third
law for the Newtonian kernel), so F_net = -int rho_ph g_N d^3x. g_N of two Plummer spheres is analytic, so the integral can
be taken over nested cubes far beyond the FFT box with no Poisson solve. rho_ph = -div[(nu - 1) g_N] / (4 pi G) by finite
differences on each cube. Same bodies, softening, separation and footings as fpp2.py."""
import json
import numpy as np

G, MSUN, KPC = 6.674e-11, 1.98847e30, 3.0856775814913673e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
nu = lambda y: 0.5 + np.sqrt(0.25 + 1.0 / y)
MA, MB, D, EPS = 5e10 * MSUN, 5e9 * MSUN, 40 * KPC, 2 * KPC
xA, xB = -D * MB / (MA + MB), D * MA / (MA + MB)

def gN(X, Y, Z):
    out = [0, 0, 0]
    for M, x0 in ((MA, xA), (MB, xB)):
        dx = X - x0; r2 = dx**2 + Y**2 + Z**2
        f = -G * M / (r2 + EPS**2)**1.5
        out = [out[0] + f * dx, out[1] + f * Y, out[2] + f * Z]
    return out

def shell(L, N, inner, a0):
    h = L / N
    ax = (np.arange(N) - N / 2 + 0.5) * h
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    g = gN(X, Y, Z)
    mag = np.sqrt(g[0]**2 + g[1]**2 + g[2]**2)
    W = [(nu(mag / a0) - 1) * c for c in g]
    rph = -sum(np.gradient(W[i], h, axis=i) for i in range(3)) / (4 * np.pi * G)
    mask = np.ones_like(rph, bool)
    if inner:
        mask = ~((np.abs(X) < inner / 2) & (np.abs(Y) < inner / 2) & (np.abs(Z) < inner / 2))
    Fx = -np.sum((rph * g[0])[mask]) * h**3
    return Fx, np.sum(rph[mask]) * h**3

main = json.load(open("fpp2.json"))
OUT = {}
for fo, a0 in A0.items():
    FA = main["O6"][f"O6a_{fo}"]["FA_x"]
    rows = {}
    for N0 in (128, 192):
        F0, m0 = shell(200 * KPC, N0, None, a0)
        rows[f"box200_N{N0}"] = {"R6_box_only": abs(F0) / abs(FA)}
    F, L, cum = shell(200 * KPC, 192, None, a0)[0], 200 * KPC, []
    cum.append((200, abs(F) / abs(FA)))
    for k in range(1, 7):
        Lk = 200 * KPC * 2**k
        dF, _ = shell(Lk, 128, Lk / 2, a0)
        F += dF
        cum.append((int(round(Lk / KPC)), abs(F) / abs(FA)))
    rows["cumulative_R6_vs_cube_side_kpc"] = cum
    OUT[fo] = rows
    print(fo, json.dumps(rows))
json.dump(OUT, open("fpp2_d1.json", "w"), indent=1)
