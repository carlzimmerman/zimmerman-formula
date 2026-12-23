"""Shear sums round the lone lenses and round 40 random points each (same sky patch, same redshift), with FSK1's loop compiled into this program's own folder.
b_shear.py check : 200 lenses against a direct sum of my own. b_shear.py run : everything, in pieces that are kept. Prints no tangential signal."""
from b_common import *
import time, ctypes, subprocess
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "FSK1_crowding_on_fresh_sky")); import fsk1_shear as F
NRAN = 40; NPR, NPD = 30, 4; T0 = time.time()
LR = np.linspace(np.log(50), np.log(1050), 120)                    # planted profile: an arbitrary curve, 20 (R / 200 kpc)^-0.9 Msun/pc^2
PLANT = 20 * (np.exp(LR) / 200) ** -.9
def lib(dz):
    s = open(os.path.join(F.GP, "gap1_loop.c")).read(); assert s.count("zl[g]+0.2") == 1; p = os.path.join(W, f"loop_{dz}"); open(p + ".c", "w").write(s.replace("zl[g]+0.2", f"zl[g]+{dz}")); subprocess.run(["cc", "-O2", "-shared", "-fPIC", "-o", p + ".so", p + ".c", "-lm"], check=True); return ctypes.CDLL(p + ".so")
def loop(L, G_, ra, de, z, nt=3):
    """per lens: sum w isc e_t, same for cross, sum w isc^2, count, sum w isc^2 R, sum w isc^2 plant(R)"""
    from concurrent.futures import ThreadPoolExecutor
    P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p); l_, d_ = ctypes.c_long, ctypes.c_double; n = len(ra); e = np.ascontiguousarray(ED / 1e3); nk = len(e) - 1; O = np.zeros((n, 6, nk)); T = np.ascontiguousarray(np.tile(PLANT, (n, 1))); a = [np.ascontiguousarray(x, "f8") for x in (ra, de, z, F.DC(z))]; ct = np.linspace(0, n, 4 * nt + 1).astype(int)
    def f(k): L.loop(l_(int(ct[k])), l_(int(ct[k + 1])), P_(a[0]), P_(a[1]), P_(a[2]), P_(a[3]), P_(G_[0]), l_(G_[0].shape[1]), P_(G_[1]), l_(G_[2]), l_(G_[3]), d_(G_[4]), d_(G_[5]), d_(F.CELL), P_(e), l_(nk), d_(F.PREF * F.Mpc), d_(F.CH), d_(LR[0]), d_(LR[1] - LR[0]), l_(len(LR)), l_(1), P_(T), P_(O))
    with ThreadPoolExecutor(nt) as ex: list(ex.map(f, range(4 * nt)))
    O[:, :2] *= F.KG2SUN; return O
def patches(ra, de):
    qr = np.quantile(ra, np.linspace(0, 1, NPR + 1)); qr[0], qr[-1] = 0, 360; i = np.clip(np.searchsorted(qr, ra, side="right") - 1, 0, NPR - 1); qd = np.array([np.quantile(de[i == k], np.linspace(0, 1, NPD + 1)) for k in range(NPR)]); qd[:, 0], qd[:, -1] = -90, 90; return qr, qd
def patch(q, ra, de):
    i = np.clip(np.searchsorted(q[0], ra, side="right") - 1, 0, NPR - 1); return i * NPD + (de[:, None] >= q[1][i, 1:-1]).sum(1)
def randoms(q, pat, seed):
    S = np.load(os.path.join(EXT, "fsk1", "sky.npz")); H = S["FRESH"] | S["OLD"]; U = np.unpackbits(S["U"])[:np.prod(S["Ushape"])].reshape(S["Ushape"]).astype(bool); a, b = np.nonzero(H); rng = np.random.default_rng(seed); n = 3_000_000; dc = -7 + .1 * (b + .5); pr = np.cos(np.radians(dc)); t = rng.choice(len(a), n, p=pr / pr.sum()); r, d = 120 + .1 * (a[t] + rng.random(n)), -7 + .1 * (b[t] + rng.random(n)); g = U[((r - 120) / .01).astype(int), ((d + 7) / .01).astype(int)]; r, d = r[g], d[g]; k = patch(q, r, d); X = np.zeros((len(pat), NRAN, 2))
    for p in range(NPR * NPD): w = np.flatnonzero(pat == p); pool = np.flatnonzero(k == p); X[w] = np.c_[r, d][rng.choice(pool, len(w) * NRAN, len(pool) < len(w) * NRAN)].reshape(len(w), NRAN, 2)
    return X
def direct(cat, ra, de, z, dz):
    """my own sum: great-circle geometry, own distances, own angles"""
    O = np.zeros((len(ra), 6, len(ED) - 1)); cs = np.interp(cat[5], np.linspace(0, 3, 6001), chi(np.linspace(0, 3, 6001))); zg = chi(z); pref = 4 * np.pi * G / CL ** 2
    o = np.argsort(cat[1]); cat, cs = cat[:, o], cs[o]
    for t in range(len(ra)):
        da = zg[t] / (1 + z[t]); th = 1.0 / da; a, b = np.searchsorted(cat[1], [de[t] - np.degrees(th) * 1.001, de[t] + np.degrees(th) * 1.001]); c = cat[:, a:b]; x = cs[a:b]; k = (np.abs(c[0] - ra[t]) * np.cos(np.radians(de[t])) < np.degrees(th) * 1.02) & (c[5] > z[t] + dz) & (c[4] > 0); c = c[:, k]; x = x[k]; r1, d1, r2, d2 = np.radians(ra[t]), np.radians(de[t]), np.radians(c[0]), np.radians(c[1]); dr = r2 - r1
        s2 = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin(dr / 2) ** 2; R = 2 * np.arcsin(np.sqrt(s2)) * da * 1e3; pa = np.arctan2(np.sin(dr) * np.cos(d2), np.cos(d1) * np.sin(d2) - np.sin(d1) * np.cos(d2) * np.cos(dr))    # position angle, north through east
        # survey frame: x to the west, y to the north; tangential = minus the part along the line to the lens
        ph = np.pi / 2 + pa; et = -(c[2] * np.cos(2 * ph) + c[3] * np.sin(2 * ph)); ex = c[2] * np.sin(2 * ph) - c[3] * np.cos(2 * ph)
        isc = pref * da * (1 - zg[t] / x) * 1e12              # 4 pi G / c^2 * D_l D_ls / D_s, pc^2 / Msun
        j = np.searchsorted(ED, R, side="right") - 1; g = (j >= 0) & (j < len(ED) - 1) & (isc > 0); j, isc_, w, R_ = j[g], isc[g], c[4][g], R[g]
        for m, v in enumerate((w * isc_ * et[g], w * isc_ * ex[g], w * isc_ ** 2, np.ones(g.sum()), w * isc_ ** 2 * R_ / 1e3, w * isc_ ** 2 * 20 * (R_ / 200) ** -.9)): O[t, m] = np.bincount(j, v, len(ED) - 1)
    return O
if __name__ == "__main__":
    Z = np.load(os.path.join(W, "lens.npz")); ra, de, z = Z["ra"], Z["de"], Z["z"]; q = patches(ra, de); pat = patch(q, ra, de)
    G_ = F.legacy(); print(f"sources {G_[0].shape[1]:,}  {time.time() - T0:.0f} s", flush=True)
    if sys.argv[1] == "check":
        k = np.random.default_rng(3).choice(len(ra), 200, False); O = loop(lib(.2), G_, ra[k], de[k], z[k]); X = direct(G_[0], ra[k], de[k], z[k], .2)
        print("sum w isc^2, mine over loop, in units of the exact factor:", X[:, 2].sum() / O[:, 2].sum() * F.KG2SUN ** 2); X[:, 1] *= -1     # the loop's cross sign is the opposite one
        ok = (O[:, 3] > 0) & (X[:, 3] > 0); print("counts: loop, mine", O[:, 3].sum(), X[:, 3].sum(), " rings where the count differs", (O[:, 3] != X[:, 3]).mean().round(4))
        for nm, m in (("tangential", 0), ("cross", 1), ("plant", 5)):
            A, B = O[:, m].sum(0) / O[:, 2].sum(0), X[:, m].sum(0) / X[:, 2].sum(0); err = np.sqrt(((X[:, 1] / X[:, 2].sum(0)) ** 2).sum(0)); print(nm, "largest difference of the 200-lens mean over its noise:", np.abs((A - B) / err).max().round(4), "; largest relative", np.abs(A / B - 1).max().round(5) if m == 5 else "")
            aa, bb = (O[:, m] / O[:, 2])[ok], (X[:, m] / X[:, 2])[ok]; print("   per lens and ring: correlation", np.corrcoef(aa, bb)[0, 1].round(6), " slope", (np.dot(aa, bb) / np.dot(bb, bb)).round(6))
        print(f"{time.time() - T0:.0f} s"); sys.exit()
    X = randoms(q, pat, 11); np.savez(os.path.join(W, "patch.npz"), pat=pat)
    for tag, dz in (("2", .2), ("3", .3)):
        L = lib(dz); f = os.path.join(W, f"sum_l{tag}.npy")
        if not os.path.exists(f): np.save(f, loop(L, G_, ra, de, z)); print(f"lenses, dz {dz}: {time.time() - T0:.0f} s", flush=True)
        for b in range(0, NRAN, 4):
            f = os.path.join(W, f"sum_r{tag}_{b:02d}.npy")
            if os.path.exists(f): continue
            O = 0
            for k in range(b, b + 4): O = O + loop(L, G_, X[:, k, 0], X[:, k, 1], z)
            np.save(f, O); print(f"random points {b} to {b + 3}, dz {dz}: {time.time() - T0:.0f} s", flush=True)
    print("done", flush=True)
