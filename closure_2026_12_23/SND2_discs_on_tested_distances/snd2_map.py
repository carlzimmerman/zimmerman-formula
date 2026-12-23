"""SND2: a map of cosmic streams from the 2M++ galaxies (Lavaux and Hudson 2011, on disk), by the usual linear rule (Carrick and others 2015): v = beta x 100 / (4 pi) x sum of (light over its mean - 1), smoothed over 4 Mpc/h.
beta 0.43 and the outside flow (89, -131, 17) km/s, galactic, are the published ones: nothing here is fitted to supernovae or discs. Lengths in Mpc/h, h = 1, inside this file."""
import numpy as np, os; from scipy.ndimage import map_coordinates; from scipy.spatial import cKDTree; from scipy.special import gammaincc, gamma
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.abspath(os.path.join(HERE, "..", "..")); PUB = os.path.join(TOP, "_external_data/snd2"); N, BOX = 200, 500.; H = BOX / N; AL, MS = -.73, -23.17; BETA = .43; VG = np.array([89., -131., 17.])
unit = lambda ra, dec: np.stack([np.cos(np.radians(dec)) * np.cos(np.radians(ra)), np.cos(np.radians(dec)) * np.sin(np.radians(ra)), np.sin(np.radians(dec))], -1)
# galactic axes in J2000: rows are x, y, z of the galactic frame
GX = np.array([[-.0548755604, -.8734370902, -.4838350155], [.4941094279, -.4448296300, .7469822445], [-.8676661490, -.1980763734, .4559837762]]); VEXT = VG @ GX
share = lambda M: np.clip(gammaincc(AL + 2, 10 ** (-.4 * (M - MS))) , 1e-4, 1)   # share of all light in galaxies brighter than M
def catalogue():
    r = [l.rstrip("\n").split("\t") for l in open(PUB + "/2mpp_vizier.tsv") if l.strip() and not l.startswith("#")][3:]; f = lambda i, z=0.: np.array([float(q[i]) if q[i].strip() else z for q in r]); return dict(K=f(1), cz=f(2), c11=f(3), c12=f(4), deep=(f(5) + f(6)) > 0, zoa=np.array(["zoa" in q[7] for q in r]), u=unit(f(8), f(9)))
def groups(u, cz):
    """fingers of clusters pulled together: mean velocity of the 3 or more galaxies within 1 Mpc/h and 700 km/s"""
    T = cKDTree(u); o = cz.copy()
    for i, l in enumerate(T.query_ball_point(u, np.clip(100. / np.maximum(cz, 1000.), 0, .05))):
        if len(l) >= 3:
            w = cz[l]; q = w[abs(w - cz[i]) < 700]
            if len(q) >= 3: c = np.median(q); q = w[abs(w - c) < 700]; o[i] = q.mean()
    return o
class Map:
    def __init__(s, u, cz, K, deep, comp, beta=BETA, vext=VEXT, R1=125., R2=200., steps=12, sm=4., fog=True, note=print):
        s.beta, s.vext = beta, np.asarray(vext, float); cz = groups(u, cz) if fog else cz; ax = (np.arange(N) + .5) * H - BOX / 2; G = np.stack(np.meshgrid(ax, ax, ax, indexing="ij"), -1).reshape(-1, 3); rg = np.linalg.norm(G, axis=1); dg = deep[cKDTree(u).query(G / rg[:, None], workers=2)[1]]; ins = (rg < np.where(dg, R2, R1)); lim = np.where(deep, 12.5, 11.5); Rm = np.where(deep, R2, R1); k = 2 * np.pi * np.fft.fftfreq(N, H); kz = 2 * np.pi * np.fft.rfftfreq(N, H); KX, KY, KZ = np.meshgrid(k, k, kz, indexing="ij"); k2 = KX ** 2 + KY ** 2 + KZ ** 2; k2[0, 0, 0] = 1; S = np.exp(-.5 * k2 * sm ** 2); r = np.maximum(cz / 100., 1.); s.v = np.zeros((3, N, N, N), np.float32); hist = []
        for it in range(steps):
            b = beta * min(1., (it + 1) / (steps - 3)); M = K - 5 * np.log10(np.maximum(r, .5)) - 25; w = share(-19.) / share(np.minimum(lim - 5 * np.log10(np.maximum(r, .5)) - 25, -19.) ) ; w = np.where(M < -19, w, 0) / comp * 10 ** (-.4 * (M - MS)); ok = (r < Rm) & (r > 1); X = u[ok] * r[ok][:, None]; ij = tuple(np.clip(((X + BOX / 2) / H).astype(int), 0, N - 1).T); rho = np.zeros((N, N, N)); np.add.at(rho, ij, w[ok]); m = rho.reshape(-1)[ins].mean(); d = np.where(ins, rho.reshape(-1) / m - 1, 0).reshape(N, N, N); dk = np.fft.rfftn(d) * S; dk[0, 0, 0] = 0; s.v = np.stack([np.fft.irfftn(1j * q / k2 * dk, s=(N, N, N)) * 100 for q in (KX, KY, KZ)]).astype(np.float32); s.d = np.fft.irfftn(dk, s=(N, N, N)).astype(np.float32); new = (cz - b * s.radial(X=u * r[:, None], u=u) - u @ s.vext * b / beta) / 100.; hist.append(float(np.std(new - r))); r = np.clip(.5 * (r + np.maximum(new, .5)), .5, 400.)
        s.r = r; s.hist = hist
    def at(s, F, X): return map_coordinates(F, ((X + BOX / 2) / H - .5).T, order=1, mode="nearest")
    def radial(s, X, u): return sum(s.at(s.v[i], X) * u[:, i] for i in range(3))
    def distance(s, u, cz, sig=150., beta=None):
        """middle log distance (Mpc/h) of a galaxy at redshift cz (CMB): every place on its line of sight is weighed by how well the stream there gives cz, by the light there and by r^2"""
        b = s.beta if beta is None else beta; cz = np.asarray(cz, float); g = np.linspace(-22, 22, 89); r0 = np.maximum(cz / 100., 3.); R = np.clip(r0[:, None] + g[None], 1., None); X = (u[:, None] * R[..., None]).reshape(-1, 3); uu = np.repeat(u, len(g), 0); v = (b * s.radial(X, uu) + (uu @ s.vext) * b / s.beta).reshape(R.shape); d = np.clip(s.at(s.d, X).reshape(R.shape), -.9, None); w = np.exp(-.5 * ((cz[:, None] - 100 * R - v) / sig) ** 2) * R ** 2 * (1 + d) + 1e-300; return (w * np.log10(R)).sum(1) / w.sum(1)
