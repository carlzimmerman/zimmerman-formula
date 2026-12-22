#!/usr/bin/env python3
"""NWT3: second route to the hang of E5-L (eta 0.7, no smoothing, 6e10 Msun, canonical). Euler-Lagrange form with s'' kept, own RK4, closed-form law
energy, no cosmic-mean subtraction; no code shared with nwt3_gates.py (which uses the momentum form and LSODA). Prints the turnaround time."""
import math
G, MS, KPC, GYR = 6.6743e-11, 1.98892e30, 3.0856775814913673e19, 3.15576e16
a0 = 9.3603e-11; H0 = .674e5 / 3.0856775814913673e22; OL = .685; M = 6e10 * 6.41 * MS; w = .05; ts = .7 * 3 * H0 * math.sqrt(OL)
def e(g):
    u = g + 2 * a0; r = math.sqrt(g * g + 4 * a0 * g); return (u * r / 4 - a0 * a0 * math.acosh(u / (2 * a0))) - g * g / 4 if g > 1e-6 * a0 else 2 / 3 * math.sqrt(a0) * g ** 1.5
t2 = 3.27 * GYR; Rta = (8 * G * M * t2 ** 2 / math.pi ** 2) ** (1 / 3); RO = 2 * Rta; n = 40; sw = [1 if i in (0, n) else (4 if i % 2 else 2) for i in range(n + 1)]
def E(R):
    L = math.log(RO / R); I = sum(c * e(G * M / R ** 2 * i / n) * (i / n) ** 2 for i, c in enumerate(sw)) / n / 3 * R ** 3
    J = sum(c * e(G * M / (R * math.exp(L * i / n)) ** 2) * (R * math.exp(L * i / n)) ** 3 for i, c in enumerate(sw)) / n / 3 * L; return (I + J) / G
sg = lambda x: 1 / (1 + math.exp(max(min((x - 1) / w, 700), -700))); s0 = w * math.log1p(math.exp(1 / w)); s = lambda x: w * math.log1p(math.exp(min((1 - x) / w, 700))) / s0
def acc(R, V):
    x = 3 * V / R / ts; S1 = -sg(x) / s0; S2 = sg(x) * (1 - sg(x)) / w / s0; d = 1e-4 * R; Ev = E(R); Ed = (E(R + d) - E(R - d)) / 2 / d; k = 3 / ts
    dLdR = .6 * M * (-G * M / R ** 2 + H0 ** 2 * OL * R) + s(x) * Ed - S1 * x / R * Ev; mix = S2 * (-x / R) * k / R * Ev - S1 * k / R ** 2 * Ev + S1 * k / R * Ed
    return (dLdR - V * mix) / (.6 * M + S2 * k * k / R ** 2 * Ev)
th = .8; t = t2 / math.pi * (th - math.sin(th)); R = Rta / 2 * (1 - math.cos(th)); V = math.sqrt(2 * G * M * (1 / R - 1 / Rta)); dt = .002 * GYR
while V > 0 and t < 40 * GYR:
    a1 = acc(R, V); v2 = V + dt / 2 * a1; a2 = acc(R + dt / 2 * V, v2); v3 = V + dt / 2 * a2; a3 = acc(R + dt / 2 * v2, v3); v4 = V + dt * a3; a4 = acc(R + dt * v3, v4)
    R += dt / 6 * (V + 2 * v2 + 2 * v3 + v4); V += dt / 6 * (a1 + 2 * a2 + 2 * a3 + a4); t += dt
ref = 22.2; print(f"second route: turnaround {t / GYR:.2f} Gyr at {R / KPC:.0f} kpc; nwt3_gates.py prints {ref} Gyr"); raise SystemExit(0 if abs(t / GYR / ref - 1) < 0.02 else 1)
