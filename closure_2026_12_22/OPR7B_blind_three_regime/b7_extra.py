"""OPR7B, for "What the criteria miss"; no vote. python3 -B b7_extra.py. Lone-galaxy lensing (own halo only) with halos of the cosmic share 5.41 M_b, and with constant shares up to the law's need: which charge per baryon would pass the gate at all?"""
from b7_kids import *
O = []; P_ = lambda s: (O.append(s), print(s, flush=True))
for f, a0 in A0.items():
    for X in (5.41, 15.0, 25.0, 35.0, 42.0, 50.0, 60.0): r = grade(a0, lambda q, X=X: np.full(np.shape(q), X)); P_(f"{f} charge {X:g} M_b for every lens: {line(r)}")
open(HERE + "/b7_extra.out", "w").write("\n".join(O) + "\n")
