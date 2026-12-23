"""WLS1: star-forming galaxies of DESI's catalogue under the maps, log star mass 9.6 to 11.2, z 0.03 to 0.30, alone or not, and the light that the halos of the galaxies round each of them bend. Reads no shear.
python3 -W ignore -B wls1_list.py list | around <part> <parts> | chance <part> <parts>"""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "LSP1_light_against_spin")); from lsp1_lib import *; import wfi21_lib as W21, pickle
SW = os.path.join(E_, "wls1"); EF = np.array([9.6, 9.9, 10.2, 10.4, 10.6, 10.9, 11.2]); ZF = np.array((.10, .13, .16, .18, .20, .25, 0.)); FAR, WV, T0 = 2.5, 1500., time.time()
def halos():
    """centrals with a measured redshift and the halo mass of DESI's group catalogue (its unit Msun/h)"""
    from astropy.io import fits; D = fits.open(os.environ["WFI7_CAT"], memmap=True)[1].data; f = np.asarray(D["Z_ASSIGNED_FLAG"]); k = np.flatnonzero(((f == 0) | (f == -1)) & (np.asarray(D["IS_SAT"]) == 0) & (np.asarray(D["Z"]) > .02) & (np.asarray(D["Z"]) < .32)); return k, np.asarray(D["RA"])[k].astype(float), np.asarray(D["DEC"])[k].astype(float), np.asarray(D["Z"])[k].astype(float), np.asarray(D["M_HALO"])[k].astype(float) / .7
def around(ra, de, z, own):
    """light bent by the halos round each place, own row left out: ring means, Msun/pc^2"""
    K = pickle.load(open(S + "/kernel.pkl", "rb")); k, hr, hd, hz, M = halos(); T = cKDTree(uv(hr, hd)); DA = DC(z) / (1 + z); u = uv(ra, de); out = np.zeros((len(z), len(RM)), "f4")
    for a in range(0, len(z), 5000):
        s = slice(a, a + 5000); v = T.query_ball_point(u[s], FAR / DA[s]); i = np.repeat(np.arange(len(v)), [len(q) for q in v]); j = np.concatenate([np.array(q, int) for q in v]); g = (np.abs(C * (hz[j] - z[s][i]) / (1 + z[s][i])) < WV) & (k[j] != own[s][i]); i, j = i[g], j[g]
        d = np.linalg.norm(u[s][i] - uv(hr[j], hd[j]), axis=1) * DA[s][i] * 1e3; rv = (M[j] / (4 / 3 * np.pi * 200 * 40.8 * (1 + z[s][i]) ** 3)) ** (1 / 3); c = np.clip(8 * (M[j] / 1e12) ** -.1, 3, 20)
        for b in range(0, len(i), 40000): q = slice(b, b + 40000); np.add.at(out[s], i[q], K(M[j][q], rv[q], c[q], np.maximum(d[q], 1.)).astype("f4"))
    return ring(out)
if __name__ == "__main__":
    m_ = sys.argv[1]
    if m_ == "list":
        c = W0.cat(); from astropy.io import fits; D = fits.open(os.environ["WFI7_CAT"], memmap=True)[1].data; ms = (c["fl"] == 0) | (c["fl"] == -1); k = np.digitize(c["lm"], EF) - 1; ok = ms & (c["q"] == 0) & (k >= 0) & (k < 6) & (c["z"] > .03) & (c["z"] < .30)
        m = np.load(os.path.join(W0.STORE, "mask.npz")); dec = N.on(m["M"], float(m["D0"]), c["ra"], c["de"]); f = np.load(os.path.join(E_, "fsk1", "sky.npz")); km = f["FRESH"] | f["OLD"]; i, j = np.floor((c["ra"] - float(f["R0"])) / .1).astype(int), np.floor((c["de"] - float(f["D0"])) / .1).astype(int); g = (i >= 0) & (i < km.shape[0]) & (j >= 0) & (j < km.shape[1]); kid = np.zeros(len(ok), bool); kid[g] = km[i[g], j[g]]
        h = np.flatnonzero(ok & (dec | kid)); h = h[N.edge(c, h)]; d = pd.DataFrame({q: c[q][h] for q in ("ra", "de", "z", "lm", "ap")}); d["cl"], d["dec_"], d["kids"], d["row"] = k[h], dec[h], kid[h], h; d["lone"], d["strict"] = W0.lone(c, h, iso=-.3, rad=.5), W0.lone(c, h); d["old"] = d.z < ZF[d.cl.values]; d["sat"] = np.asarray(D["IS_SAT"])[h] > 0
        d.to_pickle(SW + "/all.pkl"); print(d.groupby(["old", "lone"])[["dec_", "kids", "strict", "sat"]].agg(["sum"]).to_string(), len(d), round(time.time() - T0), "s"); L = pd.read_pickle(S + "/field.pkl"); print("LSP1's list found again:", np.isin(L.row, d.row[d.old & d.lone]).all(), len(L), (d.old & d.lone).sum())
    else:
        d = pd.read_pickle(SW + "/all.pkl"); p, n = int(sys.argv[2]), int(sys.argv[3]); I = np.arange(len(d))[p::n]
        if m_ == "chance":      # one place 0.4 to 1.2 degrees from one lens in four, same redshift, DESI targets on all sides
            I = I[::4]; g = np.random.default_rng([4, p]); r, f = np.sqrt(g.uniform(.4 ** 2, 1.2 ** 2, len(I))), g.uniform(0, 2 * np.pi, len(I)); de = d.de.values[I] + r * np.sin(f); ra = d.ra.values[I] + r * np.cos(f) / np.cos(np.radians(de)); c = W0.cat(); T = cKDTree(uv(c["ra"], c["de"])); ok = np.array([len(q) > 7 and len(np.unique(((np.arctan2(c["de"][q] - y, (c["ra"][q] - x) * np.cos(np.radians(y))) + np.pi) / (np.pi / 4)).astype(int) % 8)) == 8 for q, x, y in zip(T.query_ball_point(uv(ra, de), np.radians(.25)), ra, de)]); I, ra, de = I[ok], ra[ok], de[ok]; e = around(ra, de, d.z.values[I], np.full(len(I), -1))
        else: e = around(d.ra.values[I], d.de.values[I], d.z.values[I], d.row.values[I])
        np.savez(f"{SW}/{m_}_{p}_{n}.npz", I=I, e=e); print(m_, p, len(I), e.mean(0).round(3), round(time.time() - T0), "s")
