"""LSP1: shear sums round every lens and round 24 random points 0.4 to 1.2 degrees from it, on usable sky. python3 -W ignore -B lsp1_sums.py field|own kids|dec_ <part> <parts>. Prints no signal. O[bin, lens, sums, ring] as WFI7's; R the same in two halves"""
from lsp1_lib import *; import wfi21_lib as W21; what, sk, p, n = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); T0 = time.time(); D = pd.read_pickle(S + "/field.pkl") if what == "field" else table(); I = np.flatnonzero(D[sk].values)[p::n]; d = D.iloc[I]; z = d.z.values; LB = SH.ctypes.CDLL(os.path.join(W0.STORE, "wfi7_loop.so")); NRD = 24; g = np.random.default_rng([9, p, what == "own", sk == "kids"]); ra, de = d.ra.values, d["de" if what == "field" else "dec"].values
if sk == "kids":
    G = [SH.kids()]; Z = np.load(os.path.join(E_, "fsk1", "sky.npz")); m = Z["FRESH"] | Z["OLD"]; U = np.unpackbits(Z["U"])[:np.prod(Z["Ushape"])].reshape(Z["Ushape"]).astype(bool); r0, d0, c_ = float(Z["R0"]), float(Z["D0"]), float(Z["c"])
    def good(r, e): a, b = np.floor((r - r0) / .1).astype(int), np.floor((e - d0) / .1).astype(int); o = (a >= 0) & (a < m.shape[0]) & (b >= 0) & (b < m.shape[1]); q = np.flatnonzero(o); o[q] = m[a[q], b[q]]; q = np.flatnonzero(o); o[q] = U[np.minimum(((r[q] - r0) / c_).astype(int), U.shape[0] - 1), np.minimum(((e[q] - d0) / c_).astype(int), U.shape[1] - 1)]; return o
else:
    G = W21.grids(); M, F, D0, A = W21.mask(); ra = N.con(ra)
    def good(r, e): a, b = np.floor((r - N.R0) / .02).astype(int), np.floor((e - D0) / .02).astype(int); o = (a >= 0) & (a < F.shape[0]) & (b >= 0) & (b < F.shape[1]); q = np.flatnonzero(o); o[q] = F[a[q], b[q]]; return o
def points():
    r, e, t = np.zeros(len(z)), np.zeros(len(z)), np.arange(len(z))
    for _ in range(200):
        s, f = np.sqrt(g.uniform(.4 ** 2, 1.2 ** 2, len(t))), g.uniform(0, 2 * np.pi, len(t)); e[t] = de[t] + s * np.sin(f); r[t] = ra[t] + s * np.cos(f) / np.cos(np.radians(e[t])); t = t[~good(r[t], e[t])]
        if not len(t): break
    if len(t): r[t], e[t] = ra[t] + 0., de[t] + 90.      # no usable sky near: no random point (sums stay 0)
    return r, e, len(t)
O = np.array([SH.run(LB, q, ra, de, z, .2 if what == "field" else .15) for q in G]); R = np.zeros((2,) + O.shape); miss = 0
for i in range(NRD): a, b, u = points(); miss += u; R[i % 2] += np.array([SH.run(LB, q, a, b, z, .2 if what == "field" else .15) for q in G])
np.savez(os.path.join(S, f"{what}_{sk}_{p}_{n}.npz"), O=O, R=R, I=I); print(what, sk, p, len(I), "lenses; random points not found", miss, round(time.time() - T0), "s", flush=True)
