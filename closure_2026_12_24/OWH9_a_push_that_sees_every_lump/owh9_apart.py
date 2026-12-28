"""OWH9, after the vote and no part of it: do the two GALAXIES end as one? The vote reads the pull about one of them only and does not ask.

    python3 -B owh9_apart.py          writes owh9_apart.out

From the stored places, last frame (6.5 billion years): how far the middles of the two galaxies' ordinary matter (median place) lie apart, how far they were a billion years before, and which share of the calm charge lies within R of the galaxy that is read, within R of the other one and not of the first, and near neither. R is where the resting halo of the whole galaxy ends. ONE GALAXY: closer than 5 kpc.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.join(HERE, "..", "..", "_external_data")
NEAR = 5.


def frames(p):
    b, o, F = np.memmap(p, dtype="u1", mode="r"), 0, []
    while o + 112 <= len(b):
        h = np.frombuffer(b[o:o + 112].tobytes(), "f8")
        e = o + 112 + int(h[1]) * 32
        if e > len(b):
            break
        F.append((h, o + 112, e))
        o = e
    for i in (max(range(len(F)), key=lambda i: -abs(F[i][0][0] - F[-1][0][0] + 1)), -1):
        yield F[i][0], np.frombuffer(b[F[i][1]:F[i][2]].tobytes(), "f4").reshape(-1, 8)


def look(p):
    d = []
    for h, f in frames(p):
        kind, k = f[:, 7] // 10, f[:, 7] % 10
        mid = [np.median(f[(kind == 0) & (k == g), :3], 0) for g in (1, 2)]
        d.append(np.linalg.norm(mid[0] - mid[1]))
    assert h[0] > 6.49, p
    a, b = sorted(mid, key=lambda z: np.linalg.norm(z - h[8:11]))
    c = f[kind == 1]
    near = lambda z: np.linalg.norm(c[:, :3] - z, axis=1) < h[11]
    A, O, m = near(a), near(b), c[:, 6] / c[:, 6].sum()
    return d[1], d[0], m[A].sum(), m[O & ~A].sum(), m[~A & ~O].sum()


def line(z):
    return "%6.0f (%5.0f) %.2f %.2f %.2f" % z


if __name__ == "__main__":
    O = ["Do the two galaxies end as one? Kpc between them at 6.5 billion years (a billion years before), then the calm charge within R of the galaxy that is read / within R of the other only / near neither. After the vote, no part of it. Information only; adopts nothing; footings never pooled",
         "%-30s %-31s %-31s %s" % ("fall", "OWH9, energy of size", "OWH10, local energy", "control, one push")]
    n = {}
    for f in ("canonical", "alt"):
        for M in ("1e10", "1e11"):
            for h in ("small", "equal"):
                for q in ("head_on", "tenth_1", "fifth", "rest"):
                    k, L = "%s_%s_%s_%s" % (f, M, h, q), []
                    for d, w in (("owh9", "size_"), ("owh10", "vol_"), ("owh9", "joint_")):
                        p = os.path.join(B, d, "runs", w + k)
                        z = look((p + "_half" if os.path.exists(p + "_half.txt") else p) + ".snap")
                        L.append(line(z))
                        s = n.setdefault((w, f, M), [0, 0, 0])
                        s[0] += z[0] < NEAR; s[1] += z[0] >= NEAR; s[2] += z[0] >= NEAR and z[0] > z[1]
                    O.append("%-30s %-31s %-31s %s" % (k, *L))
                    print(O[-1], flush=True)
    O.append("one galaxy / two / of these still going apart")
    for w, t in (("size_", "OWH9"), ("vol_", "OWH10"), ("joint_", "control")):
        O.append("  %-8s " % t + "; ".join("%s %s: %d / %d / %d" % (f, M, *n[w, f, M]) for f in ("canonical", "alt") for M in ("1e10", "1e11")))
    O.append("the finer runs after the votes")
    for d in ("owh9", "owh10"):
        for p in sorted(os.listdir(os.path.join(B, d, "runs"))):
            if p.startswith("fine_") and p.endswith(".snap"):
                O.append("  %-5s %-42s %s" % (d.upper(), p[:-5], line(look(os.path.join(B, d, "runs", p)))))
    print("\n".join(O[34:]))
    open(os.path.join(HERE, "owh9_apart.out"), "w").write("\n".join(O) + "\n")
