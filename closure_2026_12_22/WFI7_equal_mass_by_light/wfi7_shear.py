"""WFI7 step 3: shear sums round every lone lens and round 60 random points per lens (same redshift, same patch of right ascension). Prints no tangential signal. python3 -W ignore -B wfi7_shear.py kids -> STORE/sums_kids.npz, wfi7_shear_kids.out; ... kids plant: the simulated signal of each lens's star mass put in source by source -> STORE/plant_kids.npz; ... kids loop: the loop check alone
Source table, sky mask and calibration factor: FSK1 (legacy_north.npy, sky.npz) and LVM1 (light.npz); random points as FSK1's randoms(), here own code."""
from wfi7_lib import *; import ctypes, subprocess, time
from concurrent.futures import ThreadPoolExecutor
CL, G_, MSUN, MPC = 2.998e8, 6.674e-11, 1.989e30, 3.0857e22; H0 = 70e3 / MPC; KG = (3.0857e16) ** 2 / MSUN; PREF = 4 * np.pi * G_ / CL ** 2 * MPC; CH = CL / H0 / MPC; CELL = .1; NP, NRD, NT = 20, 60, 3      # GAP1's constants; patches; random points per lens; threads
def lib():
    p = os.path.join(STORE, "wfi7_loop.so"); subprocess.run(["cc", "-O3", "-shared", "-fPIC", "-o", p, os.path.join(HERE, "wfi7_loop.c"), "-lm"], check=True); return ctypes.CDLL(p)
def grid(x):
    """sources sorted into cells of 0.1 degree. x: ra, dec, e1, e2, weight, redshift"""
    r0, d0 = x[0].min() - .01, x[1].min() - .01; nx, ny = int((x[0].max() - r0) / CELL) + 2, int((x[1].max() - d0) / CELL) + 2; q = ((x[1] - d0) / CELL).astype(int) * nx + ((x[0] - r0) / CELL).astype(int); o = np.argsort(q, kind="stable"); return np.ascontiguousarray(x[:, o]), np.searchsorted(q[o], np.arange(nx * ny + 1)).astype(np.int64), nx, ny, r0, d0
def run(L, G, ra, de, z, dz=.2, plant=None):
    """plant: (ln R of the table's first radius, step, table [lens, radius]) in Msun/pc^2"""
    P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p); l_, d_ = ctypes.c_long, ctypes.c_double; n = len(ra); npl = 0 if plant is None else 1; O = np.zeros((n, 5 + npl, NR)); T = np.zeros(1) if plant is None else np.ascontiguousarray(plant[2], "f8"); a = [np.ascontiguousarray(x, "f8") for x in (ra, de, z, DC(z) * CL / 299792458., ED / 1e3)]; ct = np.linspace(0, n, 16 * NT + 1).astype(int)
    f = lambda x: L.loop(l_(int(x[0])), l_(int(x[1])), P_(a[0]), P_(a[1]), P_(a[2]), P_(a[3]), P_(G[0]), l_(G[0].shape[1]), P_(G[1]), l_(G[2]), l_(G[3]), d_(G[4]), d_(G[5]), d_(CELL), P_(a[4]), l_(NR), d_(PREF), d_(CH), d_(dz), d_(0. if plant is None else plant[0]), d_(1. if plant is None else plant[1]), l_(1 if plant is None else T.shape[1]), l_(npl), P_(T), P_(O))
    with ThreadPoolExecutor(NT) as ex: list(ex.map(f, zip(ct[:-1], ct[1:])))
    O[:, :2] *= KG; return O
def patches(ra): q = np.quantile(ra, np.linspace(0, 1, NP + 1)); q[0], q[-1] = 0, 360.001; return q, np.clip(np.searchsorted(q, ra, "right") - 1, 0, NP - 1)
def kids():
    x = np.load(os.path.join(EXT, "fsk1", "legacy_north.npy"), mmap_mode="r"); x = np.array(x[:6]); return grid(x[:, x[4] > 0])
def kids_points(rng, n):
    """n random points on the usable part of the mask"""
    S = np.load(os.path.join(EXT, "fsk1", "sky.npz")); m = S["FRESH"] | S["OLD"]; U = np.unpackbits(S["U"])[:np.prod(S["Ushape"])].reshape(S["Ushape"]).astype(bool); R0, D0, c_ = float(S["R0"]), float(S["D0"]), float(S["c"]); a, b = np.nonzero(m); w = np.cos(np.radians(D0 + (b + .5) * CELL)); t = rng.choice(len(a), n, p=w / w.sum()); r, d = R0 + (a[t] + rng.random(n)) * CELL, D0 + (b[t] + rng.random(n)) * CELL; g = U[((r - R0) / c_).astype(int), ((d - D0) / c_).astype(int)]; return r[g], d[g]
def background(L, G, q, pt, z, pts, rng, dz, half=2):
    """sums round NRD random points per lens, in two halves"""
    r, d = pts; k = np.clip(np.searchsorted(q, r, "right") - 1, 0, NP - 1); O = np.zeros((half, len(z), 5, NR)); pool = [np.flatnonzero(k == p) for p in range(NP)]
    for i in range(NRD):
        t = np.zeros(len(z), int)
        for p in range(NP): w = np.flatnonzero(pt == p); t[w] = rng.choice(pool[p], len(w))
        O[i % half] += run(L, G, r[t], d[t], z, dz)
    return O
def planted(Z):
    """the simulated signal of every lens's star mass, as a table for the loop"""
    import wfi7_grade as W; sim = W.Sim(); lr = np.linspace(np.log(50), np.log(1050), 90); T = np.zeros((len(Z["z"]), 90)); x = np.log(RM)
    for i in range(NC):
        D = sim.C[i]; b = np.clip(((Z["lm"] - EB[i]) / W.LB + 1e-6).astype(int), 0, 39)
        for j in np.unique(b[Z["kl"] == i]): k = D["b"] == j; y = np.log(((D["mult"][k, None] * D["B"].sum(0)[k]).sum(0) / D["mult"][k].sum())); v = np.interp(lr, x, y); v[lr < x[0]] = y[0] + (lr[lr < x[0]] - x[0]) * (y[1] - y[0]) / (x[1] - x[0]); v[lr > x[-1]] = y[-1] + (lr[lr > x[-1]] - x[-1]) * (y[-1] - y[-2]) / (x[-1] - x[-2]); T[(Z["kl"] == i) & (b == j)] = np.exp(v)
    return lr[0], lr[1] - lr[0], T
if __name__ == "__main__":
    nm = sys.argv[1]; mode = sys.argv[2] if len(sys.argv) > 2 else ""; T0 = time.time(); OUT = []
    def P_(s): print(s, flush=True); OUT.append(s)
    L = lib(); Z = np.load(os.path.join(STORE, f"lens_{nm}.npz")); ra, de, z = Z["ra"], Z["de"], Z["z"]; G = kids(); P_(f"{nm}: sources with weight {G[0].shape[1]:,}; lenses {len(z):,} ({time.time() - T0:.0f} s)")
    if nm == "kids":        # known answer: LVM1's stored sums for lenses in both lists, by its own rings
        sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "FSK1_crowding_on_fresh_sky")); import fsk1_shear as F; s = np.random.default_rng(1).choice(len(z), 300, False); LB = ctypes.CDLL(os.path.join(EXT, "fsk1", "loop_0.2.so")); o = F.run(LB, F.legacy(), ra[s], de[s], z[s], F.DC(z[s]), ED=ED / 1e3, NT=3); o[:, :2] *= F.KG2SUN; m = run(L, G, ra[s], de[s], z[s]); dv = [max(np.abs(o[:, i, r] - m[:, i, r]).max() / np.abs(o[:, i, r]).max() for i in range(5)) for r in (slice(0, NR - 1), slice(NR - 1, NR))]; P_(f"check, this loop against FSK1's on 300 lenses: largest difference in the first {NR - 1} rings {dv[0]:.1e} -> {'PASS' if dv[0] < 1e-5 else 'FAIL'}; in the last ring FSK1's loop leaves out the corners (it takes the difference in right ascension without cos(dec)): it holds {o[:, 2, -1].sum() / m[:, 2, -1].sum():.4f} of the weight")
    if mode == "plant":
        np.savez(os.path.join(STORE, f"plant_{nm}.npz"), P=run(L, G, ra, de, z, .2, planted(Z))[:, 5]); P_(f"planted ({time.time() - T0:.0f} s)"); sys.exit()
    if mode == "loop": open(os.path.join(HERE, f"wfi7_shear_{nm}_loop.out"), "w").write("\n".join(OUT) + "\n"); sys.exit()
    q, pt = patches(ra); out = dict(q=q, pt=pt); pts = kids_points(np.random.default_rng(11), 4000000)
    for tag, dz in (("2", .2), ("3", .3)): out["O" + tag] = run(L, G, ra, de, z, dz); out["R" + tag] = background(L, G, q, pt, z, pts, np.random.default_rng(int(12 + 10 * dz)), dz); P_(f"sources behind z + {dz}: per lens within 300 kpc {out['O' + tag][:, 3, :IN].sum(1).mean():.0f} ({time.time() - T0:.0f} s)")
    np.savez(os.path.join(STORE, f"sums_{nm}.npz"), **out); open(os.path.join(HERE, f"wfi7_shear_{nm}.out"), "w").write("\n".join(OUT) + "\n")
