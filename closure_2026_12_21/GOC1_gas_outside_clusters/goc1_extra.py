#!/usr/bin/env python3
"""GOC1, after the result was seen (post hoc, no word): what could make the outer share of light clusters look high?   python3 goc1_extra.py -> goc1_extra.out (10 s)"""
import sys; sys.argv = ["x"]
from goc1 import *
P("Written after goc1.out was read. Post hoc; changes no word.\nSUPERSEDED in part by goc1_edge.py: wherever the zero is taken from random places (2, 7, 8, 9) their profile is subtracted ring by ring, which adds noise as large as the stack's own and is not in the errors printed here. goc1_edge.py measures the zero as one number and cuts the faded map edges.\n1. Outer share against the X-ray gas inside R500 of the same clusters (assumes the X-ray gas is right)"); tot = []
for lab in BINS:
    o = fit(stack("real", lab)); d = o["q"][1] - o["fx"] / CB; e = (o["b"][:, 1] - o["fxb"] / CB).std(); tot.append((d, e)); P(f"   {lab:7s} X-ray inside {o['fx'] / CB:.3f}, outer {o['q'][1]:.3f}: difference {d:+.3f} +- {e:.3f} ({d / e:.1f} sigma); outer / X-ray inside {o['q'][1] / (o['fx'] / CB):.2f}")
P("\n2. The free constant replaced by the mean of the same clusters at random places (the constant and the neighbours' term can trade places)")
def solve0(d, Ci, X): X = X[:-1]; F = X @ Ci @ X.T; a = np.linalg.solve(F, X @ Ci @ d); r = d - a @ X; return np.r_[a, 0.0], float(r @ Ci @ r)
for lab in BINS:
    S, Rn = stack("real", lab), stack("random", lab); D = Stack(C, S.i, S.T - Rn.mean()[None, :], S.w)
    import goc1_lib as L_; keep = L_.solve; L_.solve = solve0; q = fit.__globals__; k2 = q["solve"]; q["solve"] = solve0; s = summary(fit(D)); q["solve"] = k2; L_.solve = keep; P(line(lab, s) + f"   neighbours {b2p(s['neigh'], s['z']):.2f} +- {b2p(s['e_neigh'], s['z']):.2f} meV/cm3")
P("\n3. Fewer or more annuli (the outer limit of the fit), light and middle bins")
for lab in ("light", "middle"):
    for top in (11, 13, 15):
        S = stack("real", lab); o = {}; c5 = c500(S.M, S.z); rs = np.random.default_rng(21); K = [rs.integers(len(S.w), size=len(S.w)) for _ in range(600)]; Bt = np.array([S.mean(k) for k in K])[:, :top]; Ci = np.linalg.inv(np.cov(Bt.T)); E = SHELLS["frozen"]; dm = np.diff(nfwm(np.array(E, float), c5)); rd = lambda a: np.array([(a[:3] * dm[:3]).sum(), a[3]])
        q = rd(solve(S.mean()[:top], Ci, S.design(c5=c5)[:, :top])[0]); b = np.array([rd(solve(Bt[j], Ci, S.design(K[j], c5=c5)[:, :top])[0]) for j in range(600)]); P(f"   {lab:7s} out to x = {XE[top]:.0f}: s_in {q[0]:.3f}, s_out {q[1]:.3f} +- {b[:, 1].std():.3f}, out - in {q[1] - q[0]:+.3f} ({(q[1] - q[0]) / (b[:, 1] - b[:, 0]).std():.1f} sigma)")
P("\n4. Core left out (annuli inside 0.5 R500 dropped: radio sources in the central galaxies), light and middle bins, outer share only")
for lab in ("light", "middle"):
    S = stack("real", lab); c5 = c500(S.M, S.z); rs = np.random.default_rng(21); K = [rs.integers(len(S.w), size=len(S.w)) for _ in range(600)]; Bt = np.array([S.mean(k) for k in K])[:, 2:]; Ci = np.linalg.inv(np.cov(Bt.T)); X = lambda k=slice(None): S.design(k, c5=c5)[2:, 2:]; q = solve(S.mean()[2:], Ci, X())[0]; b = np.array([solve(Bt[j], Ci, X(K[j]))[0] for j in range(600)]); P(f"   {lab:7s} share 0.3-1 R500 {q[0]:.3f} +- {b[:, 0].std():.3f}, 1-2 R500 {q[1]:.3f} +- {b[:, 1].std():.3f}, difference {q[1] - q[0]:+.3f} ({(q[1] - q[0]) / (b[:, 1] - b[:, 0]).std():.1f} sigma)")
P("\n5. Which clusters carry it: the light bin split at random into halves, 200 times: spread of the outer share against sqrt(2) x its error"); S = stack("real", "light"); rs = np.random.default_rng(9); v = []
for _ in range(200):
    p = rs.permutation(len(S.w)); h = []
    for k in (p[: len(p) // 2], p[len(p) // 2:]): Q = Stack(C, S.i[k], S.T[k], S.w[k]); c5 = c500(S.M, S.z); Ci = np.linalg.inv(np.cov(np.array([Q.mean(rs.integers(len(k), size=len(k))) for _ in range(150)]).T)); h.append(solve(Q.mean(), Ci, Q.design(c5=c5))[0][3])
    v.append(h)
v = np.array(v); P(f"   halves: mean {v.mean():.3f}, difference of halves scatter {(v[:, 0] - v[:, 1]).std():.3f} (expected about {2 * .123:.3f})")
P("\n6. Light and middle bins together (0.5 to 2.5e14)"); s = summary(fit(stack("real", "light", lohi=(.5e14, 2.5e14)))); P(line("0.5-2.5e14", s)); s = summary(fit(stack("dust", "light", lohi=(.5e14, 2.5e14)))); P(line("0.5-2.5e14, dust-deprojected", s)); s = summary(fit(stack("real", "light", lohi=(.5e14, 2.5e14)), c5=.7 * 2.65)); P(line("0.5-2.5e14, concentration x 0.7", s))
P("\n7. The neighbours' amplitude held fixed instead of fitted (meV/cm3), zero level free (as frozen) or taken from random places")
def held(lab, amp, zero, n=600):
    S, Rn = stack("real", lab), stack("random", lab); T = S.T - Rn.mean()[None, :] if zero == "random" else S.T; D = Stack(C, S.i, T, S.w); c5 = c500(S.M, S.z); a0 = amp / b2p(1.0, S.z); rs = np.random.default_rng(21); K = [rs.integers(len(S.w), size=len(S.w)) for _ in range(n)]; Bt = np.array([D.mean(k) for k in K]); Ci = np.linalg.inv(np.cov(Bt.T)); dm = np.diff(nfwm(np.array(SHELLS["frozen"], float), c5))
    def one(d, X): Y = X[:-2] if zero == "random" else np.r_[X[:-2], X[-1:]]; a, x2 = solve(d - a0 * X[-2], Ci, Y); return np.array([(a[:3] * dm[:3]).sum(), a[3], a[4]]), x2
    q, x2 = one(D.mean(), D.design(c5=c5)); b = np.array([one(Bt[j], D.design(K[j], c5=c5))[0] for j in range(n)]); e = b.std(0); eD = (b[:, 1] - b[:, 0]).std(); return q, e, eD, x2, 15 - (5 if zero == "random" else 6)
for lab in ("light", "middle"):
    for zero in ("free", "random"):
        for amp in (.3, .6, 1.0, 1.5): q, e, eD, x2, nd = held(lab, amp, zero); P(f"   {lab:7s} zero {zero:6s} amplitude {amp:.1f}: s_in {q[0]:.3f} +- {e[0]:.3f}, s_out {q[1]:.3f} +- {e[1]:.3f}, s_far {q[2]:.2f} +- {e[2]:.2f}, out - in {q[1] - q[0]:+.3f} ({(q[1] - q[0]) / eD:.1f} sigma), chi2 {x2:.1f}/{nd}")
P("\n8. Outer share against the X-ray gas inside R500 (as in 1), with the zero level from random places")
for lab in BINS:
    S, Rn = stack("real", lab), stack("random", lab); D = Stack(C, S.i, S.T - Rn.mean()[None, :], S.w); q_ = fit.__globals__; k2 = q_["solve"]; q_["solve"] = solve0; o = fit(D); q_["solve"] = k2; d = o["q"][1] - o["fx"] / CB; e = (o["b"][:, 1] - o["fxb"] / CB).std(); P(f"   {lab:7s} X-ray inside {o['fx'] / CB:.3f}, outer {o['q'][1]:.3f}: difference {d:+.3f} +- {e:.3f} ({d / e:.1f} sigma)")
P("\n9. The same choice for part 2 (Q: 1 = X-ray gas right, 1.38 = 0.14 dex too low in light clusters) and for light and middle bins together")
def zeroed(lab, **k):
    S, Rn = stack("real", lab, **k), stack("random", lab, **k); D = Stack(C, S.i, S.T - Rn.mean()[None, :], S.w); g = fit.__globals__; keep_ = g["solve"]; g["solve"] = solve0; o = fit(D); g["solve"] = keep_; return o
R9 = {l: zeroed(l) for l in BINS}
for nm, src in (("zero free (as frozen)", {l: fit(stack("real", l)) for l in BINS}), ("zero from random places", R9)):
    r = {l: src[l]["q"][0] / (src[l]["fx"] / CB) for l in BINS}; e_ = {l: (src[l]["b"][:, 0] / (src[l]["fxb"] / CB)).std() for l in BINS}; Q = r["light"] / r["heavy"]; eQ = Q * math.sqrt((e_["light"] / r["light"]) ** 2 + (e_["heavy"] / r["heavy"]) ** 2 + (.05 * math.log(10) * 5 / 3) ** 2); P(f"   {nm:24s} weighed over X-ray gas: " + ", ".join(f"{l} {r[l]:.2f} +- {e_[l]:.2f}" for l in BINS) + f"; Q {Q:.2f} +- {eQ:.2f}: {(1.38 - Q) / eQ:.1f} sigma below 1.38, {(Q - 1) / eQ:+.1f} from 1")
s = summary(zeroed("light", lohi=(.5e14, 2.5e14))); P(line("0.5-2.5e14, zero from random places", s))
S = stack("real", "light", lohi=(.5e14, 2.5e14)); o = fit(S); d = o["q"][1] - o["fx"] / CB; e_ = (o["b"][:, 1] - o["fxb"] / CB).std(); o2 = zeroed("light", lohi=(.5e14, 2.5e14)); d2 = o2["q"][1] - o2["fx"] / CB; e2 = (o2["b"][:, 1] - o2["fxb"] / CB).std(); P(f"   0.5-2.5e14 against its X-ray gas inside: zero free {d:+.3f} +- {e_:.3f} ({d / e_:.1f} sigma), zero from random places {d2:+.3f} +- {e2:.3f} ({d2 / e2:.1f} sigma)")
P("\n10. Budget of a light cluster, by hand (X-ray gas inside, the record's stars, weighed gas outside)")
S = stack("real", "light"); w = S.w / S.w.sum(); M = S.M; fx = float(w @ S.fx) / CB; st = FSTAR["light"] * fx; full = CB * M; P(f"   full share of M500 {M:.2e}: {full:.2e} M_sun; X-ray gas {fx:.2f}, stars {st:.2f}; missing inside {1 - fx - st:.2f} of the full share = {(1 - fx - st) * full:.1e} M_sun")
c5 = c500(S.M, S.z)
for R in (2., 4., 7.9): m = float(nfwm(R, c5)); P(f"   if all of it sat between 1 and {R:.0f} R500, that shell would hold {(1 - .08) + (1 - fx - st) / (m - 1):.2f} of a full share in gas (stars outside 0.08)")
open(os.path.join(HERE, "goc1_extra.out"), "w").write("\n".join(OUT) + "\n")
