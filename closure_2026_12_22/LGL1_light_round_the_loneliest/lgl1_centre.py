#!/usr/bin/env python3
"""LGL1 step 9, after the reading (sets no word): the halo side with every halo 30 kpc (Rayleigh) off its galaxy, factors from lgl1_attack.out; stars stay centred; and with halos weaker or stronger by a fixed factor. python3 -W ignore -B lgl1_centre.py -> lgl1_centre.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from lgl1_real import *; O.clear()
if __name__ == "__main__":
    P(__doc__.split("python3")[0]); t = [l for l in open(os.path.join(HG, "lgl1_attack.out")) if l.startswith("halo centres")][0]; q = np.array([float(x) for x in t.split("times")[1].split()]).reshape(5, 4); q = np.c_[q, np.ones(5)]; s = Set(); e = errors(s); y = s.signal(); h = [halos(s, no=n) for n in HS]; h0 = [halos(s, no=n, stars=0.) for n in HS]; off = [a - b + b * q for a, b in zip(h, h0)]
    for f in FT:
        G = s.law(f, heldof(s, f)); j = judge(y, e, G, off); P(f"[{f}] halos off centre: D {j['D']:+.1f} (halos {j['halo']:.1f}, p {j['ph']:.3f}; law {j['law']:.1f}) -> {j['word']}")
        P(f"[{f}] halos times a fixed factor: " + ", ".join(f"{k}: D {judge(y, e, G, [k * x for x in h])['D']:+.1f}" for k in (.6, .7, .8, .9, 1., 1.1)))
        P(f"[{f}] halos off centre and times a factor: " + ", ".join(f"{k}: D {judge(y, e, G, [k * x for x in off])['D']:+.1f}" for k in (.7, .8, .9, 1.)))
    open(os.path.join(HG, "lgl1_centre.out"), "w").write("\n".join(O) + "\n")
