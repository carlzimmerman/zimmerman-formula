#!/usr/bin/env python3
"""GOC2: which pixels count (AMENDMENT_A1.md): more than 100 arcmin from the nearest empty pixel, because the map fades out along its border, and not in a smooth patch, where the release painted over a source.
    python3 goc2_mask.py -> work/mask.npz, work/bad.u1, goc2_mask.out (about 15 s).   No cluster is read."""
from goc2_lib import *; from scipy.ndimage import label, uniform_filter, binary_dilation; from scipy.spatial import cKDTree
FAR = 100.0; OUT = []; P = lambda s: (OUT.append(s), print(s, flush=True))
if __name__ == "__main__":
    F = Field(); dec = F.dec; n = len(dec); step = math.radians(.5 / 60) / math.cos(math.radians(56)); ph = np.arange(math.radians(-55.5), math.radians(52.9), step); G = np.zeros((n, len(ph)), "f4"); lo, hi = np.full(n, np.nan), np.full(n, np.nan)
    for i in range(n):
        y = np.asarray(F.y[F.off[i]:F.off[i] + F.len[i]]); G[i] = y[np.clip(np.round((ph - F.phi0[i]) / F.dphi[i]).astype(int), 0, F.len[i] - 1)]; g = np.nonzero(y)[0]
        if len(g): lo[i], hi[i] = F.phi0[i] + F.dphi[i] * g[0], F.phi0[i] + F.dphi[i] * g[-1]
    v = lambda a, d: np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1); ok = np.isfinite(lo); D = np.radians(dec); f0, f1 = np.where(ok)[0][[0, -1]]; al = np.linspace(-1, 1, 800)
    B = np.concatenate([v(lo[ok], D[ok]), v(hi[ok], D[ok])] + [v((lo[k] + hi[k]) / 2 + al * (hi[k] - lo[k]) / 2, np.full(800, D[k])) for k in (f0, f1)]); K = cKDTree(B); dist = lambda a, i: 2 * np.degrees(np.arcsin(np.clip(K.query(v(a, np.full(len(a), D[i])))[0] / 2, 0, 1))) * 60
    L, H = np.full(n, np.inf), np.full(n, -np.inf); a = np.linspace(math.radians(-55.5), math.radians(52.9), 2170)
    for i in range(0, n, 8):
        if ok[i]:
            g = np.where((dist(a, i) > FAR) & (a > lo[i]) & (a < hi[i]))[0]
            if len(g): L[i], H[i] = a[g[0]], a[g[-1]]
    k = np.where(np.isfinite(L))[0]; j = np.arange(k[0], k[-1] + 1); L[j], H[j] = np.interp(j, k, L[k]), np.interp(j, k, H[k])                  # every 8th ring, in between by interpolation
    m = uniform_filter(G, (5, 5)); s = np.sqrt(np.maximum(uniform_filter((G - m) ** 2, (7, 7)), 0)); mid = abs(ph) < math.radians(45); c = np.arange(0, n, 20); inn = np.interp(np.arange(n), c, [np.median(s[max(i - 60, 0):i + 60][:, mid][::6, ::9]) for i in c]); inside = (ph[None, :] > L[:, None]) & (ph[None, :] < H[:, None]); cell = np.abs(np.gradient(dec)) * 60 * math.degrees(step) * 60 * np.cos(D)
    # the fading border, from the scatter below 2 arcmin
    rs = np.random.default_rng(2); q = np.argwhere(np.isfinite(lo)[:, None] & (ph[None, :] > lo[:, None]) & (ph[None, :] < hi[:, None])); q = q[rs.choice(len(q), 60000)]; dd = 2 * np.degrees(np.arcsin(np.clip(K.query(v(ph[q[:, 1]], D[q[:, 0]]))[0] / 2, 0, 1))) * 60; ref = np.interp(dec[q[:, 0]], [-69.5, -68, -65, -60, -55, -50, -45, -43], [.56, .60, .68, .73, .84, .93, .98, .99]); r = s[q[:, 0], q[:, 1]] / ref
    P("The map fades along its border. Scatter below 2 arcmin over the interior's, by distance from the nearest empty pixel (arcmin): " + ", ".join(f"{b}: {np.median(r[(dd > b - 5) & (dd <= b + 5)]):.2f}" for b in (10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 120, 150)))
    L_, k = label((s < .55 * inn[:, None]) & inside); ar = np.bincount(L_.ravel(), np.repeat(cell, len(ph)))[1:]; big = np.isin(L_, np.where(ar > 10)[0] + 1); wide = binary_dilation(big, iterations=4); A = (cell[:, None] * inside).sum() / 3600
    P(f"Pixels more than {FAR:.0f} arcmin inside: {A:.0f} square degrees. Smooth patches (scatter below 0.55 of the usual, above 10 square arcmin): {(ar > 10).sum()}, widened by 2 arcmin they cover {(cell[:, None] * (wide & inside)).sum() / 3600 / A:.4f} of it")
    bad = np.zeros(int(F.off[-1] + F.len[-1]), "u1")
    for i in range(n):
        f = F.phi0[i] + F.dphi[i] * np.arange(F.len[i]); j = np.clip(np.round((f - ph[0]) / step).astype(int), 0, len(ph) - 1); bad[F.off[i]:F.off[i] + F.len[i]] = wide[i, j] | (f < L[i]) | (f > H[i])
    bad.tofile(os.path.join(WORK, "bad.u1")); P(f"Pixels that count: {(bad == 0).sum() * 4 * math.pi / X2.NPIX * (180 / math.pi) ** 2:.0f} square degrees of {(np.asarray(F.y) != 0).sum() * 4 * math.pi / X2.NPIX * (180 / math.pi) ** 2:.0f} filled"); open(os.path.join(HERE, "goc2_mask.out"), "w").write("\n".join(OUT) + "\n")
