"""CIRN: which form of the 2014 speed limit do the 44 satellites of the 2014 paper's own table obey? python3 -B cirn_limit_2014.py -> cirn_limit_2014.out
Used here and in both recounts: V(R) = 300 exp(-(R/300 kpc)^0.8) km/s. Printed in the 2014 paper: 300 exp(-(300 kpc/R)^0.8). Distances by the angle on the sky and Hubble's law with 70 km/s/Mpc; 2 per cent of room for that.
Needs ibata2014_table1.csv, a copy of that paper's table. It belongs to its authors and is not in the archive of this paper, which holds the output of this program.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import csv, os
from math import *
H = os.path.dirname(os.path.abspath(__file__)); n = [0, 0, 0]
for q in csv.DictReader(open(os.path.join(H, "..", "CIR1_do_companions_circle", "ibata2014_table1.csv"))):
    f = lambda k: radians(float(q[k])); z = float(q["z_h"]); D = 299792.458 / 70 * z * (1 - .75 * .3 * z) / (1 + z) * 1e3
    for s in ("S1", "S2"): R = 2 * asin(sqrt(sin((f("Dec_h") - f("Dec_" + s)) / 2) ** 2 + cos(f("Dec_h")) * cos(f("Dec_" + s)) * sin((f("RA_h") - f("RA_" + s)) / 2) ** 2)) * D; v = abs(float(q["v_" + s])); n[0] += 1; n[1] += v < 306 * exp(-(R / 300) ** .8); n[2] += v < 300 * exp(-(300 / R) ** .8)
o = "satellites in the 2014 table %d; slower than the limit as used here %d; slower than the limit as printed %d\nCIRN; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled\n" % tuple(n); print(o, end=""); open(os.path.join(H, "cirn_limit_2014.out"), "w").write(o)
