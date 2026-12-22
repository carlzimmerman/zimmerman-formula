#!/usr/bin/env python3
"""PKW5, information only and not part of the word: does the reaction in J1 / J2 make the cold halo of a flattened 1e11 Msun red galaxy flatter or rounder?   nice -n 10 python3 -W ignore -B pkw5_shape.py -> pkw5_shape.out
Stars: five oblate Gaussians of axis ratio 0.7 (half the mass inside about 8 kpc); halo as counted, round, held round. Flattening of a potential at radius r = (Phi on the short axis - Phi in the plane) / (r dPhi/dr of everything); a halo in balance under a potential has density contours of about that shape, and its own answer raises it by up to about two (estimate, not computed). Given as a share of the stars' flattening 0.3. Two grids as a check; no MUTATE run. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from pkw5_lib import *
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
from scipy.special import ive
M, QS = 1e11, .7; STAR = [(.15, 1.), (.25, 2.5), (.28, 6.), (.20, 14.), (.12, 30.)]; RR = np.array([20., 50., 100., 200.]); Mh = m200(M); SH = shells(Mh, 0.)
def gau(R, z, ss):
    b = q = 0.
    for f, g in STAR: u, v = ss + g * g, ss + (QS * g) ** 2; k = f * M * (2 * math.pi) ** -1.5 / u / math.sqrt(v) * np.exp(-R * R / 2 / u - z * z / 2 / v); b = b + k; q = q + k * (R * R / u ** 2 - 2 / u + z * z / v ** 2 - 1 / v)
    return b, q
def newton(R, z): s = np.exp(np.arange(math.log(1e-4), math.log(1e8), .02)); return -4 * math.pi * GK * .02 * sum(s_ * gau(R, z, 2 * s_)[0] for s_ in s)
def cold(F, m, foot, dl, n):
    """extra potential on the cold part in the plane and on the short axis at RR"""
    o = np.zeros((2, len(RR))); t, w = np.polynomial.legendre.leggauss(n)
    for rs in np.exp(np.arange(math.log(max(CUT[foot], .5)) + dl / 2, math.log(6e3), dl)):
        ss = rs * rs; h = min(1.8 * math.sqrt(ss + 900), 12 * rs + 60); x = (t + 1) / 2; R = h * x ** 2; wR = w * h * x; z = h * x ** 2; wz = w * h * x; R_, Z_ = R[:, None], z[None]; b, qb = gau(R_, Z_, ss); b = b + RHOB0; g = np.linspace(0, 1.5 * h, 400); k, qk = smooth(g, SH, rs); r = np.hypot(R_, Z_); _, _, Vk, Vq = vari(F, m, foot, b, qb, np.interp(r, g, k) + X5 * RHOB0, np.interp(r, g, qk), rs)
        for i, (X, Y) in enumerate([(RR, 0 * RR), (0 * RR, RR)]):
            a = X[:, None] * R / ss; i0 = ive(0, a); K = np.exp(-(X[:, None] - R) ** 2 / 2 / ss) * i0 / ss; KL = K * ((X[:, None] ** 2 + R ** 2) / ss ** 2 - 2 / ss - 2 * X[:, None] * R * ive(1, a) / i0 / ss ** 2); N = N2 = 0.
            for sg in (1, -1): d = Y[:, None] - sg * z; e = np.exp(-d * d / 2 / ss) / math.sqrt(2 * math.pi * ss); N = N + e; N2 = N2 + e * (d * d / ss - 1) / ss
            o[i] += -2 * math.pi * GK * 2 * ss * dl * (np.einsum("pi,ij,pj->p", K * R * wR, Vk + 0 * b, N * wz) + np.einsum("pi,ij,pj->p", KL * R * wR, Vq + 0 * b, N * wz) + np.einsum("pi,ij,pj->p", K * R * wR, Vq + 0 * b, N2 * wz))
    return o
den = GK * (M + coldin(Mh, RR, 0.)) / RR; fl = np.array([newton(0., x) - newton(x, 0.) for x in RR]) / den / (1 - QS)
P(f"PKW5 information: flattening the halo is offered, as a share of the stars' own, at {RR.astype(int).tolist()} kpc. Not part of the word; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
P(f"Newton's pull of the stars alone: {fl.round(4).tolist()}")
for f in FEET:
    for F in ("J1", "J2"):
        for m in MS: a, b = (((lambda o: o[1] - o[0])(cold(F, m, f, *g))) / den / (1 - QS) for g in ((.12, 60), (.08, 90))); P(f"[{f}] {F} m {m}: the reaction adds {b.round(4).tolist()} (coarser grid {a.round(4).tolist()}): the halo gets {'rounder' if b[1] < 0 else 'flatter'} at 50 kpc")
open(os.path.join(HERE, "pkw5_shape.out"), "w").write("\n".join(OUT) + "\n")
