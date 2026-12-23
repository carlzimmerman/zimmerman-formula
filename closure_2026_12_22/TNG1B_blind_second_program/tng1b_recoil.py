"""TNG1B, second part, after the fact, no vote: is the motion of a centre an answer to the satellite itself (recoil), or motion of its own?
For each class P satellite in groups of at least 3: motion of the satellite and of the centre against the mean of the OTHER satellites. Their product, turned round in sign, is the recoil.
  python3 -W ignore -B tng1b_recoil.py      -> tng1b_recoil.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from tng1b_free import *
LG.clear()
def parts(T, c, live, w, need=3):
    i, g, n = groups(T, live, need); w = w[i]; S1 = np.stack([np.bincount(g, w[:, j]) for j in range(3)], 1)[g]; S2 = np.bincount(g, (w ** 2).sum(1))[g]; m = n - 1.; mean = (S1 - w) / m[:, None]; nz = (S2 - (w ** 2).sum(1) - m * (mean ** 2).sum(1)) / (m - 1) / m
    f = T["u2"][i] / T["vv"][i] / 3; k = cls(T, c)[i]; b = np.digitize(T["x"][i], EDGE) - 1; r = rooms(T["P"][i]); a = [((w - mean) ** 2).sum(1) - nz, (mean ** 2).sum(1) - nz, -2 * (-(mean * (w - mean)).sum(1) - nz)]; return np.stack([cube(b[k], r[k], x) for x in [np.ones(k.sum())] + [(y * f)[k] for y in a]])
def say(nm, Z): v = Z[1:].sum(2) / Z[0].sum(1); J = lno(Z[1:]) / lno(Z[0]); e = jk(J); P(f"   {nm:30s} satellite {f3(v[0])} | centre {f3(v[1])} (+- {f3(e[1])}) | recoil {f3(v[2])} (+- {f3(e[2])}) | sum {f3(v.sum(0))}")
U = um_w(); L = pair(84, 85); cut_ = lambda T, h: {x: (v[:len(v) // 2] if h == 0 else v[len(v) // 2:]) if hasattr(v, "shape") and x not in ("slosh", "lMc", "g") else v for x, v in T.items()}; f = np.where(U["lost"], factor(U), 0.); q = np.where(U["lost"], qnum("main", U["d"]), 1.)
for c in "PA":
    P(f"class {c}, mean squares over the circular speed at the place squared, by bin (the first two in quadrature and the recoil give the square of the speed against the centre)"); say("TNG300, mended", sum(parts(X, c, np.ones(len(X["x"]), bool), X["w"]) for X in (cut_(L, 0), cut_(L, 1))) / 2)
    for t in (0., 1.):
        say(f"UM, t {t:.0f}", sum(parts(U, c, np.random.default_rng(100 + s).random(len(q)) < q, U["w"] * (1 + t * f)[:, None]) for s in range(4)) / 4)
P("TNG1B; after the fact, no vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/tng1b_recoil.out", "w").write("\n".join(LG) + "\n")
