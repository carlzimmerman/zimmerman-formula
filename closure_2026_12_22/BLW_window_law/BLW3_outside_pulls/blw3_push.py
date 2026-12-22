"""BLW3 part (b), step 2: the bend the window law gives each of SYN14's real discs. SYN14's own forecast program is run with its neighbours, masses, depths and draws untouched; only its function pull() is replaced by the window law's uneven push (table.npz of blw3_disc.py).
python3 -B blw3_push.py <far|main> <part> <parts> ; python3 -B blw3_push.py <run> join <parts>. BLW3_NEAR=n writes the distance of the nearest mass instead (files ..n.npz). Reads no measured warp. Output: scratch folder BLW3_SCRATCH. Columns: footing x thickness (0.1, 0.2) x balls (neighbours only; with the mean ordinary matter; the second but only balls denser than 5.55, 200 times that mean)."""
from blw3_lib import *
HERE = os.path.dirname(os.path.abspath(__file__)); S14 = os.path.abspath(HERE + "/../../../closure_2026_12_21/SYN_joins_and_outside_equations/SYN14_real_discs"); SC = os.environ["BLW3_SCRATCH"]; run = sys.argv[1]; NEAR = os.environ.get('BLW3_NEAR', ''); NDIR = int(os.environ.get("BLW3_NDIR", "320"))
if sys.argv[2] == "join":
    Z = [np.load(SC + f"/w_{run}_{k}{NEAR}.npz") for k in range(int(sys.argv[3]))]; o = np.argsort(np.concatenate([z["idx"] for z in Z])); assert len(o) == 3968; np.savez(SC + f"/w_{run}{NEAR}.npz", W=np.concatenate([z["W"] for z in Z])[o]); print("joined", len(o)); sys.exit()
sys.path.insert(0, S14); src = open(S14 + "/syn14_forecast.py").read(); T = np.load(SC + "/table.npz"); QG, MU, RN, NZ = (T[k] for k in ("QG", "MU", "RN", "NZ")); lM, lR = np.log(MU), np.log(RN); dl = lR[1] - lR[0]; dM = lM[1] - lM[0]; WR = np.full(len(RN), dl); WR[-1] = dl / 2 + 1; RHOB = 6.2e9                                                         # Msun/Mpc^3, mean ordinary matter today; WR: the last ball stands for all larger ones (its share falls as 1/R)
ED_ = os.path.join(S14, *[".."] * 3, "_external_data", "syn14_warps"); RD = np.load(ED_ + "/bend.npz")["Rd"] * 1e-3; k_ = np.arange(NDIR // 2) + .5; c_ = 1 - k_ / (NDIR // 2); f_ = np.pi * (1 + 5 ** .5) * k_; HALF = np.stack([np.sqrt(1 - c_ ** 2) * np.cos(f_), np.sqrt(1 - c_ ** 2) * np.sin(f_), c_], -1); DIR = np.vstack([HALF, -HALF]); CUR = {}
def tabs(i, Md):
    if CUR.get("i") != i:
        CUR.clear(); CUR["i"] = i; CUR["t"] = []
        for a0 in FOOT.values():
            q = G * Md * MS / (RD[i] * 1e6 * PC) ** 2 / a0; x = np.clip((math.log(q) - math.log(QG[0])) / math.log(QG[1] / QG[0]), 0, len(QG) - 1.001); j = int(x); x -= j; CUR["t"].append((q, [(1 - x) * T[b][j] + x * T[b][j + 1] for b in ("b0.1_0.0", "b0.2_0.0")]))
    return CUR["t"]
def wpull(i, Md, X, M, rot):
    if NEAR: return (np.linalg.norm(X, axis=1) / RD[i]).min() + np.zeros((2, 2, 4))                # only: distance of the nearest mass in disc lengths
    n = DIR @ rot; d2 = (X ** 2).sum(1); s = 2 * (n @ X.T) / d2 * RD[i]; on = s > 0; a, b = np.nonzero(on); x = (-np.log(s[a, b]) - lR[0]) / dl + .5; x = np.maximum(x, 0); j = x.astype(int); fr = 1 - (x - j); ok = j < len(RN); a, b, j, fr = a[ok], b[ok], j[ok], fr[ok]; w = M[b] / Md; h = np.bincount(a * (len(RN) + 1) + j, w * fr, NDIR * (len(RN) + 1)) + np.bincount(a * (len(RN) + 1) + j + 1, w * (1 - fr), NDIR * (len(RN) + 1) + 1)[:NDIR * (len(RN) + 1)]; h = np.cumsum(h.reshape(NDIR, -1)[:, :len(RN)], 1)
    bg = 4 / 3 * np.pi * (RN * RD[i]) ** 3 * RHOB / Md; nz = n[:, 0]; z = np.clip(np.interp(np.abs(nz), NZ, np.arange(len(NZ))), 0, len(NZ) - 1.001); zi = z.astype(int); z = (z - zi)[:, None]; iR = np.arange(len(RN))[None]; out = np.zeros((2, 2, 4)); lk = []
    for m in (h, h + bg): y = np.clip((np.log(np.maximum(m, 1e-9)) - lM[0]) / dM, 0, len(MU) - 1.001); yi = y.astype(int); lk.append((yi, y - yi, m > MU[0]))
    for f, (q, tb) in enumerate(tabs(i, Md)):
        for t, B in enumerate(tb):
            for g, (yi, y, u) in enumerate(lk):
                v = ((1 - z) * ((1 - y) * B[zi[:, None], iR, yi] + y * B[zi[:, None], iR, yi + 1]) + z * ((1 - y) * B[zi[:, None] + 1, iR, yi] + y * B[zi[:, None] + 1, iR, yi + 1])) * u * nz[:, None]; r = v.sum(0) * RN ** -2 * WR * q / np.pi * 4 * np.pi / NDIR; out[f, t, g] = r.sum()
                if g: out[f, t, 2] = r[bg < 1 / 5.55].sum(); out[f, t, 3] = r[bg < 1 / 200].sum()
    return out
if __name__ == "__main__":
    a = "out[a, d] = pull(Mb[me], X[q], mass[q], CASES, rmax=RMAX * (1 if run != \"far\" else 2), rot=randrot(rng), bg=BG(D) if run == \"far\" else 0.0)"; assert src.count(a) == 1; src = src.replace(a, "out[a, d] = wpull(i, Mb[me], X[q], mass[q], randrot(rng))")
    a = "out = np.zeros((len(idx), ND, len(CASES), 3))"; assert src.count(a) == 1; src = src.replace(a, "out = np.zeros((len(idx), ND, 2, 2, 4))"); a = 'np.savez(ED + f"/fc_{run}_{k_}.npz", idx=idx, dA=out, nn=nn, near=near)'; assert src.count(a) == 1; src = src.replace(a, "np.savez(SC + f'/w_{run}_{k_}' + NEAR + '.npz', idx=idx, W=out)")
    if os.environ.get("BLW3_ONLY"): src = src.replace("idx = np.arange(len(own))[k_::K_]", "idx = np.arange(len(own))[k_::K_][:int(os.environ['BLW3_ONLY'])]")
    exec(compile(src, S14 + "/syn14_forecast.py", "exec"), {**globals(), "__file__": S14 + "/syn14_forecast.py", "__name__": "f"})
