import sys; sys.argv = [sys.argv[0], "1"]
import twin_step5_raise_pairs as r
for rn in ("none",):
    print("class 1 room", rn, "finer:", " ".join(f"{g:.1f}:{r.p(rn, g):.3f}" for g in (2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8)))
