"""TIDN, what can be worked out by hand: where the Galaxy's tide opens a star cluster, by Newton and by the galaxies' law; how a stream shows from the side; how large the errors shared by neighbouring stars can be. No star is read. python3 -B -W ignore tidn_hand.py -> tidn_hand.out, tidn_hand.json
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import json, os, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); OUT, J = [], {}
def say(s): print(s, flush=True); OUT.append(s)
A, B = 15.3, -11.9; W = A - B; T = 4 * A * W * 1e-6; G = 4.30091e-3; PC, MYR = 3.0856776e13, 3.15576e13        # km/s per kpc (Bovy 2017); (km/s)^2 per pc^2; pc (km/s)^2 per sun; km per pc; seconds per million years
a0 = {k: v * PC / 1e3 for k, v in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))}                              # m/s^2 -> (km/s)^2 per pc
law = lambda gN, a: .5 * (gN + np.sqrt(gN * gN + 4 * a * gN))                                                     # g^2 / (a0 + g) = gN
say(f"turning of the Galaxy at the Sun {W:.1f} km/s per kpc; the tide pulls outward along the line to the centre by T x, T = 4 A (A - B) = {T:.4e} (km/s)^2 per pc^2, along the turning by nothing; its pace sqrt(T) = {1e3 * T ** .5:.1f} km/s per kpc")
def door(M, a=None):
    f = lambda r: (law(G * M / r ** 2, a) if a else G * M / r ** 2) - T * r; lo, hi = .1, 1e3
    for _ in range(200):
        r = (lo * hi) ** .5; lo, hi = (r, hi) if f(r) > 0 else (lo, r)
    return r
def waist(M, a, r):
    """how far the closed curve through the doors reaches along the turning, where the tide pulls neither way: potential there = potential at the door less T r^2 / 2"""
    s = lambda q: np.geomspace(q, r, 4001); area = lambda y, x: .5 * ((y[1:] + y[:-1]) * np.diff(x)).sum(); pot = lambda q: area(law(G * M / s(q) ** 2, a) if a else G * M / s(q) ** 2, s(q)); lo, hi = .05 * r, r
    for _ in range(80):
        y = .5 * (lo + hi); lo, hi = (y, hi) if pot(y) > .5 * T * r * r else (lo, y)
    return y
for M in (100., 250., 343., 1000.):
    rN = door(M); gN = G * M / rN ** 2; d = {k: door(M, a) for k, a in a0.items()}; J[f"{M:.0f}"] = dict(newton=rN, **d, ratio={k: a / gN for k, a in a0.items()}, more={k: float(law(gN, a) / gN) for k, a in a0.items()}, waistN=waist(M, None, rN), waistL=waist(M, a0["canonical"], d["canonical"]))
    say(f"{M:5.0f} suns: Newton's doors {rN:.1f} pc from the middle (closed curve reaches {J[f'{M:.0f}']['waistN']:.1f} pc along the turning); the law's {d['canonical']:.1f} / {d['alt']:.1f} pc (short form (a0 / (T rN))^(1/4) x rN: {(a0['canonical'] / (T * rN)) ** .25 * rN:.1f} / {(a0['alt'] / (T * rN)) ** .25 * rN:.1f}). At Newton's doors the cluster's own pull is a0 / {a0['canonical'] / gN:.0f} and a0 / {a0['alt'] / gN:.0f}; the law would make it {law(gN, a0['canonical']) / gN:.1f} and {law(gN, a0['alt']) / gN:.1f} times stronger")
    assert abs(gN - T * rN) < 1e-9 * gN and abs(J[f"{M:.0f}"]["waistN"] / rN - 2 / 3) < 2e-3
u = 1e-3 * MYR / PC * 1e2; say(f"1 km/s per kpc = {u:.4f} per cent per million years; 12.4 km/s per kpc = {12.4 * u:.2f} per cent per million years, and {12.4e-3 * 10:.2f} km/s at 10 pc")
# a set of moving stars: slope of speed on place = half the pace at which the sum of the squares of their places grows
g = np.random.default_rng(1); x, v = g.normal(size=500), g.normal(size=500); v += .3 * x; x -= x.mean(); v -= v.mean(); h = 1e-6; s1 = (x * v).sum() / (x * x).sum(); s2 = .5 * (np.log(((x + h * v) ** 2).sum()) - np.log(((x - h * v) ** 2).sum())) / (2 * h); say(f"slope of speed on place {s1:.6f}; half the pace of the log of the sum of squares {s2:.6f}"); assert abs(s1 - s2) < 1e-6
# a straight-line flow seen from the side: slope along a direction at angle f = (gx + gy) / 2 + (gx - gy) / 2 cos 2f + gxy sin 2f
gx, gy, gxy = 12., -4., 1.5; e = max(abs(np.array([np.cos(f), np.sin(f)]) @ np.array([[gx, gxy + 7], [gxy - 7, gy]]) @ np.array([np.cos(f), np.sin(f)]) - ((gx + gy) / 2 + (gx - gy) / 2 * np.cos(2 * f) + gxy * np.sin(2 * f))) for f in np.linspace(0, 3, 50)); say(f"view from the side, a turning of 7 put in as well: largest difference from the short form {e:.1e} (a turning does not show)"); assert e < 1e-12
C, KK = -3.2, -3.3; say(f"strays from the disc share its motion: slope along the line to the centre K + C = {KK + C:+.1f}, along the turning K - C = {KK - C:+.1f}; half the difference {C:+.1f} km/s per kpc, the other way round from a stream; and A = {A} shows at 45 degrees")
k = 4.740470446; n = lambda mu, deg: k * mu / np.radians(deg)
say(f"errors shared by neighbours, Gaia's fourth release (Hernandez et al. 2026, Table 12, proper motion: 4.1 millionths of an arcsecond per year on scales above one degree, less on larger ones; below one degree none is given, so 4.1 is taken over 0.4 degrees): a slope of {n(.0041, .4):.1f} km/s per kpc in one cluster, whatever its distance; over 664 clusters {n(.0041, .4) / 664 ** .5:.2f}; the drift that points to the Galaxy's centre (the Sun's own acceleration, 5 a radian) {k * .005:.3f}")
J["T"], J["shared"], J["shared all"] = T, n(.0041, .4), n(.0041, .4) / 664 ** .5; open(os.path.join(H, "tidn_hand.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(H, "tidn_hand.json"), "w"), indent=1)
