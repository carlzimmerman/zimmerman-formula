"""OWH9, after the vote and no part of it: how much of the calm charge lies beyond the edge R of the resting halo, under this rule, under OWH10's local energy, and in the control.

    python3 -B owh9_where.py          writes owh9_where.out

Read from the stored places of the runs that voted, mean over the printed times of the last billion years, about the centre stored with each frame. R is where the resting halo of the whole galaxy ends.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.join(HERE, "..", "..", "_external_data")


def beyond(p):
    """share of calm charge beyond R, share of those bits that move outward, their middle place in R"""
    b, o, F = np.memmap(p, dtype="u1", mode="r"), 0, []
    while o + 112 <= len(b):
        h = np.frombuffer(b[o:o + 112].tobytes(), "f8")
        e = o + 112 + int(h[1]) * 32
        if e > len(b):
            break
        F.append((h, o + 112, e))
        o = e
    out = []
    for h, o, e in F:
        if h[0] <= F[-1][0][0] - 1.01:
            continue
        f = np.frombuffer(b[o:e].tobytes(), "f4").reshape(-1, 8)
        f = f[f[:, 7] // 10 == 1]
        x = f[:, :3] - h[8:11]
        r = np.linalg.norm(x, axis=1)
        far = r > h[11]
        out.append((f[far, 6].sum() / f[:, 6].sum(), ((x * f[:, 3:6]).sum(1)[far] > 0).mean() if far.any() else np.nan, np.median(r[far]) / h[11] if far.any() else np.nan))
    out = np.array(out)
    return out[:, 0].mean(), *(np.nanmean(out[:, i]) if (out[:, 0] > 0).any() else 0 for i in (1, 2))


O = ["Calm charge beyond the edge R of the resting halo, last billion years: share of all calm charge (share of those bits that move outward, their middle place in R). After the vote, no part of it. Information only; adopts nothing; footings never pooled",
     "%-32s %-24s %-24s %s" % ("fall", "OWH9, energy of size", "OWH10, local energy", "control, one push")]
for f in ("canonical", "alt"):
    for M in ("1e10", "1e11"):
        for h in ("small", "equal"):
            for q in ("head_on", "tenth_1", "fifth", "rest"):
                k, L = "%s_%s_%s_%s" % (f, M, h, q), []
                for d, w in (("owh9", "size_"), ("owh10", "vol_"), ("owh9", "joint_")):
                    p = os.path.join(B, d, "runs", w + k)
                    z = beyond((p + "_half" if os.path.exists(p + "_half.txt") else p) + ".snap")
                    L.append("%.3f (%.2f, %4.2f R)" % z if z[0] else "none")
                O.append("%-32s %-24s %-24s %s" % (k, *L))
                print(O[-1], flush=True)
open(os.path.join(HERE, "owh9_where.out"), "w").write("\n".join(O) + "\n")
