"""SDA1 step 2c: AQUAL and QUMOND pull of the same real neighbours (first draw of SYN14's far run) for every disc. python3 -B sda1_pull_all.py <part> <parts> -> _external_data/sda1/pull_<part>.npz. Canonical a0 for all, alt for every tenth disc. Reads no measured warp."""
from sda1_neigh import *; from sda1_aqual3d import Shells, mean_pull
import time; k_, K_ = int(sys.argv[1]), int(sys.argv[2]); OUT = os.path.join(ROOT, "_external_data", "sda1"); os.makedirs(OUT, exist_ok=True); SH = Shells(); idx = np.arange(len(own))[k_::K_]; A = np.full((len(idx), 2, 3), np.nan); Q = A.copy(); sd = np.full((len(idx), 2), np.nan); t0 = time.time()
for a, i in enumerate(idx):
    M1, X, m, bg, rot, *_ = draws(i, 1)
    if len(m) == 0: continue
    r = np.linalg.norm(X[0], axis=1); q = r < RMAX
    if not q.any(): continue
    X_ = X[0][q].astype(float); r = np.linalg.norm(X_, axis=1); X_ *= np.maximum(1, 0.01 / r)[:, None]; rm = max(r.min(), 0.01)
    for f, ft in enumerate(("canonical", "alt")):
        if f and i % 10: continue
        g = sp.GM / A0[ft]; F = SH.aqual("simple", g * M1, X_, g * m[q], g * bg); A[a, f], s = mean_pull(SH, F, rm); sd[a, f] = np.linalg.norm(s); Q[a, f] = SH.qumond("simple", g * M1, X_, g * m[q], g * bg)
    if a % 100 == 0: print(f"part {k_}: {a}/{len(idx)} [{time.time()-t0:.0f} s]", flush=True)
np.savez(OUT + f"/pull_{k_}.npz", idx=idx, A=A, Q=Q, sd=sd); print(f"part {k_} done {time.time()-t0:.0f} s", flush=True)
