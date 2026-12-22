#!/usr/bin/env python3
"""FRB1: time step of the element runs. Circle at 1.9 kpc, SSC1's galaxy, 1e6 Msun, canonical: friction over H's with the step as graded, half and a quarter. Adopts nothing."""
import os
import numpy as np
from frb1_model import G, SOFT, Gal, drag
from frb1_elements import go
g = Gal("UDG", "canonical"); V = g.at(g.Vc, g.Re); p = 2 * np.pi * g.Re / (0.2 * np.hypot(SOFT, G * 1e6 / V ** 2)); h = drag(g, "H", g.Re, 1e6) / V
s = "step as graded, half, a quarter: " + " ".join(f"{go(g, 1.0, 1e6, n=16000, per=int(p * k))[1] / h:.2f}" for k in (1, 2, 4)); print(s); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "frb1_extra_step.out"), "w").write(s + "\n")
