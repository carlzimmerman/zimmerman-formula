"""TCL1, no vote: (1) the two halos of the Bullet exactly as lane CXC2 builds them (its own function), against the ceiling; (2) the fall that brings a thin cold sheet to the ceiling.
  python3 -W ignore -B tcl1_extras.py   -> tcl1_extras.out.   Information only; adopts nothing; footings never pooled."""
import sys, math, os; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../CXC1_clocks_cannot_cross")
import numpy as np, cxc1_core as C
G = 4.301969083190199e-06; A0 = {"canonical": 2888.307771, "alt": 3490.54384}; L = []
def P(s): print(s); L.append(s)
for lab, ML, rc in (("big half", 3.5e14, .15), ("small half", 2.3e14, .10)):
    H = C.halo_lens(1.0, .5, ML, rc, fgas=.17); r = np.asarray(H["r"]) * 1e3; M = np.cumsum(np.asarray(H["rho"]) * np.asarray(H["vol"]))
    for f, a0 in A0.items(): K = G * M / (a0 * r * r); i = K.argmax(); P(f"{f}: the Bullet's {lab} (n = 1, 0.5 Mpc, light sees {ML:.1e} Msun inside 300 kpc; cold {M[-1]:.2e}): largest K {K[i]:.2f} at {r[i]:.0f} kpc; at 100 kpc {np.interp(100, r, K):.2f}, at 200 kpc {np.interp(200, r, K):.2f}")
for f, a0 in A0.items():        # the most a halo at the ceiling can show inside 300 kpc on the sky, if it is filled out to 1 or 2 Mpc
    o = []
    for rm in (1000., 2000.): r = np.linspace(300, rm, 200001); y = 2 * a0 * r / G * (1 - np.sqrt(1 - (300 / r) ** 2)); o.append((a0 * 9e4 / G + float(np.sum(.5 * (y[1:] + y[:-1]) * np.diff(r)))) / 1e14)
    P(f"{f}: cold mass that a halo at the ceiling shows inside 300 kpc on the sky: {o[0]:.2f}e14 Msun if filled out to 1 Mpc, {o[1]:.2f}e14 out to 2 Mpc; the light of the Bullet's halves asks for {3.5 / 1.17:.2f}e14 and {2.3 / 1.17:.2f}e14 (total 3.5e14 and 2.3e14, gas 0.17 of the cold mass)")
I = sum(1 / (n * (2 * n - 3)) for n in range(2, 2000000))       # field energy outside a sheet at the ceiling, in a0^2 r^3/G
for f, a0 in A0.items(): P(f"{f}: a thin cold sheet of a0 r^2/G reaches the ceiling at 100 kpc if it falls with {math.sqrt(2 * a0 * 100 * (I - .5)):.0f} km/s (field energy {I:.4f}, own pull 1/2, in a0^2 r^3/G); at 10 kpc with {math.sqrt(2 * a0 * 10 * (I - .5)):.0f}")
P("TCL1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/tcl1_extras.out", "w").write("\n".join(L) + "\n")
