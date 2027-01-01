"""books.py : ONE bit changes its label in a state taken from a fall. What is set free (exact drop of F_1 + F_2) against
the book by the letter, m (H_own - H_other) before the change, and against the mean of the heights before and after.
information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED"""
from lbl2b import *
for name, M, t, zf, za in (("fall_1e10_half_d1", 1e10, 0.5, 43.0, 90.0), ("fall_1e11_half_d1", 1e11, 0.9, 114.0, 265.0)):
    q = np.load(os.path.join(DATA, name + ".npz")); k = np.argmin(abs(q["t"] - t))
    x, v, l, m = q["x"][k].astype(float), q["v"][k].astype(float), q["lab"][k].astype(np.int32), q["m"]
    S = Core(0.4, 8.0, 1.5 * edge(M) + 3, zf, za); L = S.L
    rng = np.random.default_rng(2); r = np.linalg.norm(x, axis=1)
    pick = rng.choice(np.where((l > 0) & (l < 3) & (r < 0.7 * edge(M)))[0], 40, replace=False)
    S.load(x, v, m, l); L.forces(); e = S.energies(); F0 = e[2] + e[3]
    H = [-S.at(x[pick], 3)[0], -S.at(x[pick], 4)[0]]
    let, mid, exa = [], [], []
    for n, i in enumerate(pick):
        o = l[i] - 1; l2 = l.copy(); l2[i] = 3 - l[i]
        S.load(x, v, m, l2); L.forces(); e = S.energies()
        h = [-S.at(x[i], 3)[0][0], -S.at(x[i], 4)[0][0]]
        a = H[o][n] - H[1 - o][n]; b = h[o] - h[1 - o]
        let.append(a); mid.append(0.5 * (a + b)); exa.append((F0 - e[2] - e[3]) / m[i])
    let, mid, exa = map(np.array, (let, mid, exa))
    print("%s at %.1f: one bit of %.3g Msun changes its label, 40 bits one at a time, in (km/s)^2 per mass" % (name, q["t"][k], m[pick[0]]))
    print("   by the letter minus exact: mean %.0f, smallest %.0f, largest %.0f; mean height minus exact: largest size %.1f" % ((let - exa).mean(), (let - exa).min(), (let - exa).max(), abs(mid - exa).max()))
    print("   typical size of the fall itself: %.0f; flips whose letter says fall but whose energy rises: %d of %d" % (np.median(abs(exa)), ((let > 0) & (exa < 0)).sum(), (let > 0).sum()))
