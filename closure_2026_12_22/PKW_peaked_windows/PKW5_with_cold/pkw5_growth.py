#!/usr/bin/env python3
"""PKW5 row growth: J0, J1, J2 in a lumpy box.   nice -n 10 python3 -W ignore -B pkw5_growth.py [canonical|alt | grade | MUTATE] -> cache/gr_*.json, pkw5_growth.out
Lognormal web (128^3, as BLW6), ordinary matter mixed with the cold part, windows from one cell to a quarter box. Two readings of the response of the long waves over Newton's: (i) the long wave of the extra potential, for each kind; (ii) the long wave of the extra force on the matter (density times pull, both kinds summed). Put into the growth equation from z 8. Line: total matter within 2 per cent at z 2 and 0, at k 0.05 (box 120 Mpc) and 0.2 (box 60 Mpc), in both readings.
Left out: windows under a cell, ordinary matter lagging or gathering in galaxies, the web's own change of shape. MUTATE: the weight taken away (w = 1, the plain soft window, J0), so small ripples are no longer silent; growth must FAIL, exit 1. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from pkw5_lib import *
import json, pkw5_lib as LB
from scipy.integrate import solve_ivp
TMP = os.path.join(HERE, "cache"); os.makedirs(TMP, exist_ok=True); Om, OL, Or = .315, .685, 9.2e-5; fb = 1 / (1 + X5); ZZ = (0., .5, 1., 2., 4., 8.); BOX = {120.: (1.2, .05), 60.: (1.6, .2)}
E_ = lambda a: math.sqrt(Or * a ** -4 + Om * a ** -3 + OL)
if MUT: LAW[0] = E(0)                                            # e itself is right in this script's MUTATE; only the weight goes
def coef(x): a = math.exp(x); q = E_(a); return (-4 * Or * a ** -4 - 3 * Om * a ** -3) / (2 * q * q), 1.5 * Om * a ** -3 / q ** 2
def grow(T, zi=8.):
    """[z 2, z 0] of (total, ordinary, cold) over standard; T[z] = (response on ordinary, on cold), the total pulls both"""
    la = -np.log(1 + np.array(ZZ))[::-1]; T = np.array(T, float)[::-1]
    def go(T): f = lambda x, y: (lambda c: [y[1], -(2 + c[0]) * y[1] + c[1] * np.interp(x, la, T[:, 0]) * (fb * y[0] + (1 - fb) * y[2]), y[3], -(2 + c[0]) * y[3] + c[1] * np.interp(x, la, T[:, 1]) * (fb * y[0] + (1 - fb) * y[2])])(coef(x)); s = solve_ivp(f, (la[0], 0), [1e-2] * 4, rtol=1e-8, dense_output=True); return np.array([(lambda y: (fb * y[0] + (1 - fb) * y[2], y[0], y[2]))(s.sol(-math.log(1 + z))) for z in (2., 0.)])
    return go(T) / go(np.ones_like(T)) - 1
def lin(z): s = solve_ivp(lambda x, y: [y[1], -(2 + coef(x)[0]) * y[1] + coef(x)[1] * y[0]], (math.log(1e-3), 0), [1e-3, 1e-3], rtol=1e-8, dense_output=True); return s.sol(-math.log(1 + z))[0] / s.sol(0.)[0]
def web(L, n, sig, seed=3):
    k = 2 * math.pi * np.fft.fftfreq(n, L / n); kz = 2 * math.pi * np.fft.rfftfreq(n, L / n); km = np.sqrt(k[:, None, None] ** 2 + k[None, :, None] ** 2 + kz ** 2); km[0, 0, 0] = 1; g = np.random.default_rng(seed).normal(size=(n,) * 3); h = .674; Q = km / (Om * h * h); Pk = km ** .965 * (np.log(1 + 2.34 * Q) / (2.34 * Q) * (1 + 3.89 * Q + (16.1 * Q) ** 2 + (5.46 * Q) ** 3 + (6.71 * Q) ** 4) ** -.25) ** 2; fk = np.fft.rfftn(g) * np.sqrt(Pk); fk[0, 0, 0] = 0; d = np.fft.irfftn(fk, s=(n,) * 3); d *= sig / d.std(); r = np.exp(d - sig ** 2 / 2); km[0, 0, 0] = 0; return r / r.mean(), km, k, kz
def box(L, sig, z, foot, cands, n=128, dl=.35):
    """physical kpc, Msun; responses {cand: (ordinary, cold, force-weighted total)}; and how much ordinary matter sits in open windows"""
    rho, km, kx, kz = web(L, n, sig * lin(z)); a = 1 / (1 + z); kp = km / (a * 1e3); K = (kx[:, None, None] / (a * 1e3), kx[None, :, None] / (a * 1e3), kz[None, None] / (a * 1e3)); bm = RHOB0 * (1 + z) ** 3; rk = np.fft.rfftn(rho - 1); low = (km < 2.01 * 2 * math.pi / L) & (km > 0); cell = L / n * a * 1e3; inv = lambda f: np.fft.irfftn(f, s=rho.shape); pot = {c: [0., 0.] for c in cands}; F_ = np.float64; opn = {c: 0. for c in cands}
    for rs in np.exp(np.arange(math.log(cell), math.log(L * a * 250), dl)):
        S = np.exp(-kp ** 2 * rs * rs / 2); b = bm * np.maximum(1 + inv(rk * S), 1e-9); q = bm * inv(-kp ** 2 * rk * S); on = q < 0; bo, qo = b[on], q[on]
        for c in cands:
            V = vari(*c, foot, bo, qo, X5 * bo, X5 * qo, rs); opn[c] = max(opn[c], float(bo[V[1] < 0].sum() / b.sum())); fac = -2 * math.pi * GK * 2 * rs * rs * dl
            for i in (0, 1):
                if i and c[0] == "J0": continue
                X = np.zeros(b.shape); Y = np.zeros(b.shape); X[on] = V[2 * i]; Y[on] = V[2 * i + 1]; pot[c][i] = pot[c][i] + fac * S * (np.fft.rfftn(X) - kp ** 2 * np.fft.rfftn(Y))
    M = bm * (1 + X5); k2_ = np.where(kp > 0, kp, 1) ** 2; pN = -4 * math.pi * GK * M * rk / k2_; ref = pN[low]; pr = lambda p: float((p[low] * np.conj(ref)).real.sum() / (abs(ref) ** 2).sum()); out = {}
    def fw(ps):                                                                                     # long wave of i k . (density x force), over that of the smooth medium under Newton
        s = 0.
        for p, share in ps:
            for kk in K: s = s + 1j * kk * np.fft.rfftn(rho * share * inv(-1j * kk * p))
        return s
    base = k2_[low] * ref; prf = lambda s: float((s[low] * np.conj(base)).real.sum() / (abs(base) ** 2).sum())
    for c in cands:
        p = pot[c]
        ps = [(p[0], fb)] + ([(p[1], 1 - fb)] if c[0] != "J0" else []); out[c] = (1 + pr(p[0]), 1 + (pr(p[1]) if c[0] != "J0" else 0.), 1 + prf(fw(ps)), opn[c])
    return out, float(rho.max()), prf(fw([(pN, 1.)]))
if __name__ == "__main__":
    OUT = []
    def P(s=""): print(s, flush=True); OUT.append(str(s))
    ft = [f for f in FEET if f in sys.argv]
    if ft:
        R = {}
        for L, (sig, k) in BOX.items():
            for z in ZZ: o, mx, nn = box(L, sig, z, ft[0], CANDS); R[f"{L:.0f}|{z}"] = {NAME(c): v for c, v in o.items()} | {"max": mx, "newton_fw": nn}; print(L, z, round(mx), {k_: np.round(v, 3).tolist() for k_, v in R[f"{L:.0f}|{z}"].items()}, flush=True)
        json.dump(R, open(os.path.join(TMP, f"gr_{ft[0]}.json"), "w")); sys.exit()
    if MUT:
        v = np.array([box(60., 1.6, z, "canonical", [("J0", 0)], n=64)[0]["J0", 0] for z in ZZ]); g = grow(v[:, :2])[:, 0]; g2 = grow(np.stack([v[:, 2]] * 2, 1))[:, 0]; bad = max(abs(g).max(), abs(g2).max()) > .02; P(f"PKW5 growth MUTATE (no weight, w = 1): matter at k 0.2, z 2 and 0, by potential {(100 * g).round(1).tolist()}, by force {(100 * g2).round(1).tolist()} per cent -> GROWTH {'FAILS: the word changed' if bad else 'HOLDS'}"); open(os.path.join(HERE, "pkw5_growth_MUTATE.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if bad else 0)
    P("PKW5 row growth in a lumpy box. Line: total matter within 2 per cent at z 2 and 0, k 0.05 and 0.2, both readings. Linear ripples: exactly standard (J1, J2: Lean; J0: third order in the ripple, PKW). Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED"); RES = {}
    for f in FEET:
        R = json.load(open(os.path.join(TMP, f"gr_{f}.json")))
        for c in CANDS:
            ok, T = True, []
            for L, (sig, k) in BOX.items():
                v = np.array([R[f"{L:.0f}|{z}"][NAME(c)] for z in ZZ]); g1 = grow(v[:, :2]); g2 = grow(np.stack([v[:, 2]] * 2, 1)); ok &= max(abs(g1[:, 0]).max(), abs(g2[:, 0]).max()) <= .02; RES[f"{f}|{NAME(c)}|{k}"] = [g1.tolist(), g2.tolist()]; T.append(f"k {k}: response z 0 on ordinary {v[0, 0]:.3f}, cold {v[0, 1]:.3f}, force on all {v[0, 2]:.3f} (z 2: {v[3, 0]:.3f}, {v[3, 1]:.3f}, {v[3, 2]:.3f}); matter z 2 / z 0 by potential {100 * g1[0, 0]:+.1f} / {100 * g1[1, 0]:+.1f}, by force {100 * g2[0, 0]:+.1f} / {100 * g2[1, 0]:+.1f} per cent; ordinary alone z 0 {100 * g1[1, 1]:+.0f}; ordinary matter in open windows at most {100 * v[0, 3]:.0f} per cent")
            RES[f"{f}|{NAME(c)}"] = bool(ok); P(f"[{f}] {NAME(c)} -> GROWTH {'HOLDS' if ok else 'FAILS'}\n      " + "\n      ".join(T))
    json.dump(RES, open(os.path.join(HERE, "pkw5_growth.json"), "w"), indent=0); open(os.path.join(HERE, "pkw5_growth.out"), "w").write("\n".join(OUT) + "\n")
