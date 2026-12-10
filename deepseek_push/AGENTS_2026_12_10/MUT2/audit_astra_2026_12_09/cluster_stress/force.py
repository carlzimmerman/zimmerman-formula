import math

import numpy as np

import mut2_core
from mut2_charge import _load13, grade_yukawa_g13

m13 = _load13()
m = 0.4
beta2 = 1.5
r = m13.RG
base_shell = np.r_[r[0], np.sqrt(r[1:]*r[:-1])]
mr = m*r
ms = m*base_shell
positive = np.sinh(ms)/ms
negative = np.exp(-ms)/ms
positive_r = (1+mr)*np.exp(-mr)
negative_r = mr*np.cosh(mr)-np.sinh(mr)
output = {}
for hk in m13.HK:
    g = m13.GLOB[hk]
    masses = np.asarray(g["MB3"])
    actual_stack = []
    for bary, i in zip(masses, m13.IDS):
        shell = np.diff(bary, prepend=0)
        win = np.cumsum(shell*positive)
        wout = np.r_[np.cumsum((shell*negative)[::-1])[::-1][1:], 0.]
        effective_mass = 2*beta2*(positive_r*win-negative_r*wout)
        # Formal counterfactual only. Project even the true nonrelativistic response as optical mass.
        # Use difference of the full projected templates to preserve the signed fifth-force correction.
        modeled = m13.dsig_M((1+m13.CHG)*bary+effective_mass, float(m13.off[i]), float(m13.zc[i]), hk)
        actual_stack.append(modeled)
    full = np.asarray(actual_stack)
    Wm, Pz, S1 = g["Wm"], g["Pz"], g["S1"]
    output[hk] = {}
    for band, jj in (("outer", [6, 7]), ("mid", [3, 4, 5])):
        den = (Wm[:, jj]*Pz[:, jj]).sum()
        base = (Wm[:, jj]*S1[:, jj]).sum()/den
        difference = (Wm[:, jj]*(full[:, jj]-S1[:, jj])).sum()/den
        output[hk][band] = (base, difference)
print(output)
print(grade_yukawa_g13(output))
