"""Audit of RFS1 and ALS1, 24 December: from scratch, no code shared. Ordinary mass against speed (star mass + 1.33 hydrogen; speed = half of W20 over sin of the tilt), one curve for each set, plain numbers from the two raw tables, no clean-up terms, no levels, no weights by hand.
Streams: the second writer's map file is not used here either: speeds come from a coarse sum over the 2M++ galaxies made below (straight rule, strength 0.43, 5 Mpc/h softening), distances from the same sum. -> audit_scratch.out"""
import numpy as np, pandas as pd, os; H = os.path.dirname(os.path.abspath(__file__)); T = os.path.join(H, "..", ".."); OUT = []
def say(*a): t = " ".join(map(str, a)); print(t, flush=True); OUT.append(t)
def uv(r, d): r, d = np.radians(np.asarray(r, float)), np.radians(np.asarray(d, float)); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
G = np.array([[-.05487556, -.87343709, -.48383502], [.49410943, -.44482963, .74698224], [-.86766615, -.19807637, .45598378]]); g2e = lambda l, b: np.array([np.cos(np.radians(b)) * np.cos(np.radians(l)), np.cos(np.radians(b)) * np.sin(np.radians(l)), np.sin(np.radians(b))]) @ G
rows = [l.rstrip("\n").split("\t") for l in open(T + "/_external_data/snd2/2mpp_vizier.tsv") if l.strip() and l[0] != "#"][3:]; num = lambda i: np.array([float(r[i]) if r[i].strip() else np.nan for r in rows]); K, cz, ra, de = num(1), num(2), num(8), num(9); ok = (cz > 300) & (cz < 16000) & (K < 11.5); K, cz = K[ok], cz[ok]; ug = uv(ra[ok], de[ok]); r = cz / 100; from scipy.special import gammaincc
M = K - 5 * np.log10(r) - 25; keep = M < -19; K, cz, ug, r, M = [q[keep] for q in (K, cz, ug, r, M)]; lim = np.minimum(11.5 - 5 * np.log10(r) - 25, -19.); full = lambda m: np.clip(gammaincc(1.27, 10 ** (-.4 * (m + 23.17))), 1e-3, 1); w = 10 ** (-.4 * (M + 23.17)) * full(-19.) / full(lim); R1 = 125.; inb = r < R1; ug, w, r = ug[inb], w[inb], r[inb]; X = ug * r[:, None]; nbar = w.sum() / (4 / 3 * np.pi * R1 ** 3); EXT = np.array([89., -131., 17.]) @ G
def flow(P):
    """straight rule: 0.43 x 100 / (4 pi) x [sum of light arrows / mean - the arrow of an even ball]"""
    o = np.empty_like(P)
    for i in range(0, len(P), 400): d = X[None] - P[i:i + 400, None]; q = (d ** 2).sum(2) + 25.; o[i:i + 400] = ((w[None] / q ** 1.5)[..., None] * d).sum(1)
    return .43 * 100 / (4 * np.pi) * (o / nbar + 4 / 3 * np.pi * P) + EXT
v0 = flow(np.zeros((1, 3)))[0]; g = G @ v0; say(f"our own motion by this sum: {np.linalg.norm(v0):.0f} km/s towards l {np.degrees(np.arctan2(g[1], g[0])) % 360:.0f} b {np.degrees(np.arcsin(g[2] / np.linalg.norm(g))):.0f}")
d = pd.concat([pd.read_csv(T + "/_external_data/kmp3/fresh.csv"), pd.read_csv(T + "/_external_data/rfs1/old.csv")], ignore_index=True); u = uv(d.ra, d.dec); c = d.cz.values + 369.8 * (u @ uv([167.94], [-6.93])[0]); k = (c > 1400) & (c < 8400) & np.isfinite(d.W20) & np.isfinite(d.lms) & np.isfinite(d.lmhi) & (d.inc > 25); d, u, c = d[k].reset_index(drop=True), u[k], c[k]; rh = c / 100
for _ in range(3): V = flow(u * rh[:, None]); rh = np.maximum(.5 * rh + .5 * (c - (V * u).sum(1)) / 100, 8.)
x = (V ** 2).sum(1) / 3.6e5; D = rh / .7; dl = 2 * np.log10(D / d.D.values); mb = np.log10(10 ** (d.lms + dl) + 1.33 * 10 ** (d.lmhi + dl)); lv = np.log10(d.W20 / 2 / np.sin(np.radians(d.inc))).values; ok = (mb > 9) & (mb < 11.5) & np.isfinite(lv); d, u, x, mb, lv, D = d[ok].reset_index(drop=True), u[ok], x[ok], mb[ok].values, lv[ok], D[ok]; s = pd.factorize(d.set)[0]
say("discs", len(d), "; middle speed", round(float(600 * np.sqrt(np.median(x)))))
def run(cols, w_=None):
    A = [(s == j) * (mb - 10.) ** n for j in range(s.max() + 1) for n in range(3)] + [(s == j) * np.log10(D) for j in range(s.max() + 1)]; A = np.stack(A + cols, 1); W = np.ones(len(lv)) if w_ is None else w_
    h = np.ones(len(lv))
    for _ in range(15): b = np.linalg.lstsq(A * np.sqrt(h * W)[:, None], lv * np.sqrt(h * W), rcond=None)[0]; e = lv - A @ b; t = 1.4826 * np.median(abs(e)); h = np.minimum(1, 1.5 * t / np.maximum(abs(e), 1e-9))
    return b[-len(cols):]
rng = np.random.default_rng(2); cell = np.unique(np.floor(u * D[:, None] / 40. + .3).astype(int), axis=0, return_inverse=True)[1].ravel(); nc = cell.max() + 1
def both(lab, cols, scale, unit): b = run(cols)[0]; B = np.array([run(cols, rng.multinomial(nc, np.full(nc, 1 / nc))[cell].astype(float))[0] for _ in range(60)]); say(f"{lab}: {b / .22 * scale:+.4f} +- {B.std() / .22 * scale:.4f} {unit}")
both("speed, b in log10 a0 for each (speed / 600)^2", [x], 1, "(programs: -0.0033 +- 0.0060)"); both("direction of Zhou 2017, D", [u @ g2e(175.5, -6.5)], np.log(10), "(programs: -0.026; claim 0.37)"); both("direction of Chang 2018, D", [u @ g2e(171.3, -15.4)], np.log(10), "(programs: -0.028; claim 0.25)"); open(H + "/audit_scratch.out", "w").write("\n".join(OUT) + "\n")
