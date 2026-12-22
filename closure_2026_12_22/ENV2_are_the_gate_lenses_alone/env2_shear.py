#!/usr/bin/env python3
"""ENV2 step 2: per-lens ring sums (no split, no stack printed). Own pair counter env2_pairs.c.
nice -n 10 python3 -B env2_shear.py JOB [i/n]     -> scratch sh_JOB_i.npz: num, x, W, W2, rot, n per lens and ring, already times k (num, x, rot) and k^2 (W, W2)
JOBS  V8all: the whole list, photometric distances (control 1); spec: every V8 or gate-list lens with a real redshift, real distances; phot: the same lenses, photometric distances;
      legacy: the same lenses, real distances, KiDS-Legacy shapes; rand: even random points of NWT32 in the north, real redshifts of the lenses, 6 per lens (control 2)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env2_lib import *
job = sys.argv[1]; part, parts = map(int, (sys.argv[2] if len(sys.argv) > 2 else "0/1").split("/")); T0 = time.time(); so = os.path.join(W, "env2_pairs.so"); sc = os.path.join(HERE, "env2_pairs.c")
if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(sc): t = f"{so}.{os.getpid()}"; subprocess.run(["cc", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", t, sc, "-lm"], check=True); os.replace(t, so)
LIB = ctypes.CDLL(so); p = load("pool"); s_ = p["V"] | p["G"]; H = np.isfinite(p["zs"]) & (p["zs"] > .05) & (p["zs"] < .5); rows = np.flatnonzero(p["V"] if job == "V8all" else s_ & H)
if job == "rand":
    x = np.load(os.path.join(NW, "NWT32_random_points", "cache", "points.npz")); i = np.flatnonzero(x["dec"] > -15); q = np.flatnonzero(p["V"] & H & (cb(p["lm"]) >= 0)); rng = np.random.default_rng(7)
    i = i[rng.permutation(len(i))[:6 * len(q)]]; rows = np.tile(q, 6); lra, ldec, lz = x["ra"][i], x["dec"][i], p["zs"][rows]
else: lra, ldec, lz = p["ra"][rows], p["dec"][rows], p["zp" if job in ("V8all", "phot") else "zs"][rows]
sel = np.arange(len(rows))[part::parts]; lra, ldec, lz = lra[sel], ldec[sel], lz[sel]
o = np.argsort(np.floor(ldec / .5) * 1e4 + lra, kind="stable"); lra, ldec, lz, sel = lra[o], ldec[o], lz[o], sel[o]                        # neighbours in memory
if job == "legacy": x = np.load(os.path.join(EXT, "fsk1", "legacy_north.npy"), mmap_mode="r"); k = x[4] > 0; ra, dec, e1, e2, w, zb = (np.array(x[j][k]) for j in range(6))
else:
    x = np.load(os.path.join(NW, "NWT32_random_points", "cache", "src_D.npz")); k = (x["zb"] <= 1200) & (x["w"] > 0)
    if job != "V8all": k &= x["dec"] > -15e7
    ra, dec = x["ra"][k] / 1e7, x["dec"][k] / 1e7; e = x["e"][k]; e1, e2, w, zb = e[:, 0], e[:, 1], x["w"][k], x["zb"][k] / 1e3; del e
s2 = -1. if job != "legacy" else float(os.environ.get("ENV2_S2", "-1"))
kf = k_table(zb, w, om=OM, point=job == "legacy"); h = .1 * D2R; ra = shift(ra) * D2R; dec = dec * D2R; a0, d0 = ra.min() - 1e-6, dec.min() - 1e-6; na, nd = int((ra.max() - a0) / h) + 1, int((dec.max() - d0) / h) + 1
c = ((dec - d0) / h).astype("i8") * na + ((ra - a0) / h).astype("i8"); o = np.argsort(c, kind="stable"); cell = np.searchsorted(c[o], np.arange(na * nd + 1)).astype("i8"); del c
f = np.random.default_rng(5).uniform(0, 2 * np.pi, len(ra)); r1, r2 = e1 * np.cos(f) - e2 * np.sin(f), e1 * np.sin(f) + e2 * np.cos(f); SE2 = float(np.average((e1.astype(float) ** 2 + e2 ** 2) / 2, weights=w.astype(float) ** 2)); del f
A = [np.ascontiguousarray(v[o], t) for v, t in ((ra, "f8"), (dec, "f8"), (e1, "f4"), (e2, "f4"), (r1, "f4"), (r2, "f4"), (w, "f4"), (zb, "f4"))]; del ra, dec, e1, e2, r1, r2, w, zb
l = [np.ascontiguousarray(v, "f8") for v in (shift(lra) * D2R, ldec * D2R, lz + .2 + 1e-6, 1 / DA(lz), EDGE)]; O = np.zeros((len(sel), NR, 6)); P_ = lambda v: v.ctypes.data_as(ctypes.c_void_p); D8, L8 = ctypes.c_double, ctypes.c_long
print(f"{job} {part}/{parts}: {len(sel):,} positions, {len(A[0]):,} sources [{time.time() - T0:.0f} s]", flush=True)
for i in range(0, len(sel), 20000): LIB.rings(L8(i), L8(min(i + 20000, len(sel))), *map(P_, l), *map(P_, A), D8(s2), D8(a0), D8(d0), D8(h), L8(na), L8(nd), P_(cell), P_(O)); print(f"   {i:,} [{time.time() - T0:.0f} s]", flush=True)
kz = kf(lz)[:, None]; bk = np.argsort(sel); O, kz, sel = O[bk], kz[bk], sel[bk]
np.savez(os.path.join(W, f"sh_{job}_{part}.npz"), rows=rows[sel], num=(O[..., 0] * kz).astype("f4"), x=(O[..., 1] * kz).astype("f4"), W=(O[..., 2] * kz ** 2).astype("f4"), W2=(O[..., 3] * kz ** 2).astype("f4"), rot=(O[..., 4] * kz).astype("f4"), n=O[..., 5].astype("f4"), SE2=SE2, parts=parts, **(dict(ra=lra[bk], dec=ldec[bk]) if job == "rand" else {})); print(f"done [{time.time() - T0:.0f} s]")
