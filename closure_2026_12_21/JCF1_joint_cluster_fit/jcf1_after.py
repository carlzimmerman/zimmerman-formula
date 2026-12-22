#!/usr/bin/env python3
"""JCF1, after the fact. (1) The same joint test with the record's tighter eRASS1 gas scale. The frozen criteria named GDC1 (-0.017 +- 0.032, 9 clusters); GS4 had measured the same thing on 45
clusters, +0.005 +- 0.017 (rebuild_2026_10_22/GS4_pointed_gas_offset). (2) The published
shear differences between surveys on shared eRASS1 clusters used as data (arXiv 2402.08456 v1, Sec. 4.1): HSC - KiDS +0.212 +- 0.082 (48 clusters), DES - KiDS -0.117 +- 0.066 (125).
Not graded cells; they set no word.   python3 -I jcf1_after.py -> jcf1_after.out"""
import io, contextlib, os
HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "jcf1.py")).read(); src = src[:src.index('json.dump(RES, open(')]; g = {"__file__": os.path.join(HERE, "jcf1.py"), "__name__": "jcf1_ro"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, "jcf1.py", "exec"), g)
ev, terms, M, CELLS, rival, np, word, share, N, on = (g[k] for k in ("evaluate", "terms", "M", "CELLS", "rival", "np", "word", "share", "N", "on")); L = []
def P(s): print(s); L.append(s)
P("JCF1 after the fact, part 1: the eRASS1 gas scale of GS4 in place of GDC1's. Offsets below are against the catalogue; p, worst h first. kappa = 1/2, 5.41 and L* FITTED; adopts nothing")
# the median's error is GS4's own 0.017; 0.026 = its rms 0.177 / sqrt(45), the error of a mean
for lab, c, s in (("GDC1, 9 clusters (frozen)", -.017, .032), ("GS4, 45 clusters", .005, .017), ("GS4 with the error of a mean", .005, .026), ("GS4, error halved", .005, .0085)):
    kw = dict(ge=(c - .005, s), de=(.053, .033)); a = [ev(*M["canonical", h][:2], terms(M["canonical", h][2], M["canonical", h][3], **kw)) for h in (.672, .686)]; sh = [share(x[3], x[4])[:3] for x in a]
    hs = [ev(*M["canonical", h][:2], terms(M["canonical", h][2], M["canonical", h][3], cen=(.0835, 0), tau=(.029, .010), **kw))[2] for h in (.672, .686)]; kd = [ev(*M["canonical", h][:2], terms(M["canonical", h][2], M["canonical", h][3], cen=(0, -.0835), tau=(.010, .029), **kw))[2] for h in (.672, .686)]; b = []
    for h in (.672, .686): r, S, T, u = rival(h, "own"); b.append(ev(r, S, terms(np.zeros(N), T[10][1], resp=T[7][1], dep=u, **kw))[2])
    P(f"  {lab:30s} {c:+.3f} +- {s:.4f}: form B chi-square {a[0][0]:.1f} / {a[1][0]:.1f} for 17, p {a[0][2]:.3f} / {a[1][2]:.3f}: {word(min(a[0][2], a[1][2]))}; share asked {sh[0][0]:.2f} / {sh[1][0]:.2f}; if KiDS's shear is right p {min(kd):.3f}, if HSC's is right p {min(hs):.3f} | standard cosmology, own distances, p {b[0]:.3f} / {b[1]:.3f}")
for h in (.672, .686):
    r, S, q, st = M["canonical", h][:4]; T = terms(q, st, ge=(0., .017), de=(.053, .033)); rt = r + sum(v * c for _, v, c, _ in T); V = np.array([v * z for _, v, _, z in T]).T; Si = np.linalg.inv(S); y = np.linalg.solve(V.T @ Si @ V + np.eye(len(T)), V.T @ Si @ rt); P(f"  pulls with GS4's value, h {h}: " + ", ".join(f"{n} {v:+.2f}" for (n, *_), v in zip(T, y) if abs(v) >= .5))
P("\npart 2: the shear differences between surveys as data. Each survey's scale error starts at 0 +- 0.059 dex (frozen size); DES has no row here, it only says where the common scale lies")
lg = lambda v, e: (np.log10(1 + v), e / (1 + v) / np.log(10)); dH, eH = lg(.212, .082); dD, eD = lg(-.117, .066); P(f"  HSC - KiDS {dH:+.4f} +- {eH:.4f} dex, DES - KiDS {dD:+.4f} +- {eD:.4f} dex")
def scales(tau, des):
    """posterior mean and covariance of (KiDS, HSC, DES) scale errors, flat true scale"""
    A = np.array([[-1, 1, 0], [-1, 0, 1]])[: 2 if des else 1]; W = np.diag([1 / eH ** 2, 1 / eD ** 2][: 2 if des else 1]); d = np.array([dH, dD])[: 2 if des else 1]; Cv = np.linalg.inv(np.eye(3) / tau ** 2 + A.T @ W @ A); return Cv @ A.T @ W @ d, Cv
B2 = np.array([on(g["K_"]), on(g["HS"])]).T
def joint(r, S, T, m, Cv): T0 = [x for x in T if x[0] not in ("KiDS shear scale", "HSC shear scale")]; return ev(r - B2 @ m[:2], S + B2 @ Cv[:2, :2] @ B2.T, T0)
for tau in (.059, .03, .12):
    for des in (False, True):
        m, Cv = scales(tau, des); e = np.sqrt(np.diag(Cv)); o = []
        for c, s in ((-.017, .032), (.005, .017)):
            kw = dict(ge=(c - .005, s), de=(.053, .033)); o.append([joint(M["canonical", h][0], M["canonical", h][1], terms(M["canonical", h][2], M["canonical", h][3], **kw), m, Cv)[2] for h in (.672, .686)]); q = []
            for h in (.672, .686): r, S, T, u = rival(h, "own"); q.append(joint(r, S, terms(np.zeros(N), T[10][1], resp=T[7][1], dep=u, **kw), m, Cv)[2])
            o.append(q)
        P(f"  scale errors {tau:.3f}, {'three surveys' if des else 'HSC and KiDS '}: KiDS off by {m[0]:+.3f} +- {e[0]:.3f}, HSC by {m[1]:+.3f} +- {e[1]:.3f}" + (f", DES by {m[2]:+.3f}" if des else "") + f" | form B p {o[0][0]:.3f} / {o[0][1]:.3f} (GDC1 gas), {o[2][0]:.3f} / {o[2][1]:.3f} (GS4 gas) | standard cosmology p {o[1][0]:.3f} / {o[1][1]:.3f}, {o[3][0]:.3f} / {o[3][1]:.3f}")
open(os.path.join(HERE, "jcf1_after.out"), "w").write("\n".join(L) + "\n")
