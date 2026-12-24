"""CGS1: the same reading on the Simba simulation, where gas, stars, halos and moving companions are known. Made-up skies only.
python3 -W ignore -B cgs1_simba.py -> cgs1_simba.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from cgs1_lib import *; from cgs1_models import lsq; import h5py; LG = []
def P(s=""): print(s, flush=True); LG.append(s)
def load():
    p = os.path.join(S_, "simba.npz")
    if not os.path.exists(p):
        f = h5py.File(os.path.join(E_, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r"); g, h = f["galaxy_data"], f["halo_data"]; j = g["parent_halo_index"][:]; un = lambda d: dict(d.attrs).get("unit", ""); print({k: un(g[k]) for k in ("pos", "vel")}, un(g["dicts"]["masses.HI"]), un(h["dicts"]["virial_quantities.m200c"]) if "virial_quantities.m200c" in h["dicts"] else "no m200c")
        np.savez(p, pos=g["pos"][:], vel=g["vel"][:], ms=L10(g["dicts"]["masses.stellar"][:]), hi=L10(np.maximum(g["dicts"]["masses.HI"][:], 1)), h2=L10(np.maximum(g["dicts"]["masses.H2"][:], 1)), cen=g["central"][:], m200=L10(np.maximum(h["dicts"]["virial_quantities.m200c"][:][j], 1)), halo=j)
    return np.load(p)
A, BOX, Hz = .8389059983807089, 147058.8235, 68 * math.sqrt(.3 / .8389059983807089 ** 3 + .7) / 1e3      # km/s per physical kpc
def sky(z, iso=500., small=.5, R=(30., 300.), W=1000., near=1000., himin=9.2, axes=(0, 1, 2), eg=0., es=0., seed=1, plant=None, limit=8.8, central=None):
    """hosts and companions seen along the box's axes. plant: ratio by which bound companions' speeds are set to another model"""
    rg = np.random.default_rng(seed); L = BOX * A; pos = np.mod(z["pos"] * A, L); vel = z["vel"]; n = len(pos); ms = z["ms"] + es * rg.normal(size=n); mg = z["hi"] + HE + eg * rg.normal(size=n); mb = L10(10 ** ms + 10 ** mg); hs = (z["hi"] > himin) & (mb >= 9.7) & (mb < 11.3); hs = hs if central is None else hs & (z["cen"] == central); h = np.flatnonzero(hs); o = []
    for a in axes:
        b = [k for k in range(3) if k != a]; t = cKDTree(pos[:, b], boxsize=L); nb = t.query_ball_point(pos[h][:, b], max(iso, R[1])); c = np.array([len(q) for q in nb]); i = np.repeat(np.arange(len(h)), c); j = np.concatenate([np.array(q, int) for q in nb]); k = j != h[i]; i, j = i[k], j[k]; w = lambda d: d - L * np.round(d / L); d = w(pos[j] - pos[h[i]]); Rp = np.hypot(*d[:, b].T); dv = vel[j, a] - vel[h[i], a] + Hz * d[:, a]
        big = (abs(dv) < 1000) & (ms[j] > mb[h[i]] - small) & (Rp < iso); lone = np.ones(len(h), bool); lone[i[big]] = False
        if plant is not None: r3 = np.sqrt((d ** 2).sum(1)); q = r3 < 600; dv = np.where(q, dv * plant[h[i]], dv)
        c = lone[i] & (abs(dv) < W) & (Rp >= R[0]) & (Rp < R[1]) & (ms[j] > limit); o.append((i[c] + a * len(h), Rp[c], dv[c], j[c], np.tile(lone, 1), z["halo"][j[c]] == z["halo"][h[i[c]]]))
    i, R_, dv, j = (np.concatenate([q[k] for q in o]) for k in range(4)); same = np.concatenate([q[5] for q in o]); lone = np.concatenate([q[4] for q in o]) if len(axes) == 3 else o[0][4]; r = len(axes); H = dict(ms=np.tile(ms[h], r), mg=np.tile(mg[h], r), mb=np.tile(mb[h], r), m200=np.tile(z["m200"][h], r), cen=np.tile(z["cen"][h], r), lone=lone, row=np.tile(h, r)); return H, dict(i=i, R=R_, dv=dv, j=j, same=same)
def level(H):
    """gas share less its own middle at each ordinary mass, for this simulation"""
    k = H["lone"]; c = np.polyfit(H["mb"][k], (H["mg"] - H["ms"])[k], 3); return H["mg"] - H["ms"] - np.polyval(c, H["mb"])
def read(H, Q, x, sub=None, w=None):
    k = np.ones(len(Q["i"]), bool) if sub is None else sub; i = Q["i"][k]; s0 = sigma(v2("law", H["ms"][i], H["mg"][i]), np.arange(k.sum()), Q["R"][k], KER); m = np.digitize(H["mb"][i], MB); ce = cells(dict(mb=H["mb"], x=x), dict(R=Q["R"][k], i=i)); return fit(Q["dv"][k], s0, x[i], m, ce, 1000., w=w)
def boot(H, Q, x, n=60, sub=None):
    rg = np.random.default_rng(3); u, inv = np.unique(H["row"][Q["i"]], return_inverse=True); o = []
    for _ in range(n): w = np.bincount(rg.integers(0, len(u), len(u)), minlength=len(u))[inv].astype(float) + 1e-9; o.append(read(H, Q, x, sub, w if sub is None else w[sub])[0])
    return np.std(o)
KER = kernel()
if __name__ == "__main__":
    z = load(); P("Simba, 100 Mpc/h box at redshift 0.19: %d galaxies; seen along three axes" % len(z["ms"])); 
    for name, kw in (("as frozen for the sky", {}), ("lone out to 1 Mpc", dict(iso=1000.)), ("lone cut 0.3 dex below", dict(small=.3)), ("centrals only", dict(central=1)), ("true hydrogen above 10^9.5", dict(himin=9.5)), ("hydrogen above 10^8.7", dict(himin=8.7))):
        H, Q = sky(z, **kw); x = level(H); b, a, f, p = read(H, Q, x); i = Q["i"]; e = boot(H, Q, x, 40); true = .5 * L10(nfw(10 ** H["m200"][i])[:, 60] * RR[60] / RR[60] + G * 10 ** H["mb"][i] / RR[60]); c = Q["same"]
        P("%-28s lone hosts %6d, companions %5d, in one halo with the host %.2f; hosts really centrals %.2f | slope read %+.3f +- %.3f | from the true halo masses %+.3f | halo mass itself %+.3f dex per dex | stars' forecast %+.3f, law's %+.3f" % (name, H["lone"].sum(), len(i), c.mean(), (H["cen"][i] == 1).mean(), b, e, lsq(true, x[i], H["mb"][i]), lsq(H["m200"][i], x[i], H["mb"][i]), lsq(.5 * L10(v2("moster", H["ms"][i], H["mg"][i])[:, 60]), x[i], H["mb"][i]), lsq(.5 * L10(v2("law", H["ms"][i], H["mg"][i])[:, 60]), x[i], H["mb"][i])))
    P(END); open(os.path.join(HERE, "cgs1_simba.out"), "w").write("\n".join(LG) + "\n")
