"""Step 3c: DESI over sky, speeds per ring with errors, five DESI rows, 13 draws. python3 b6_ratio.py SKY. -> ratio_<sky>.npz"""
from b0 import *
U = dict(ASIS=1., FAST=1., STRIP=1., OUT=0., HALF=.5)
def wt(S, D, u):
    f = lambda T: np.clip(((np.log10(10 ** T["l1"] + 10 ** T["l2"]) - 10.8) / .2).astype(int), 0, 5) + 6 * RING(T["R"]); a, b = np.bincount(f(D), minlength=24), np.bincount(f(S), u, minlength=24); return np.divide(a, b, out=np.zeros(24), where=b > 0)[f(S)] * u
sky = sys.argv[1]; src = sky.lower() if sky in ("FAST", "STRIP") else "asis"; orph = np.load(BIG + "/gal.npz")["orph"]; X = np.zeros((5, 13, 2, 4));
for r in range(5):
    D = dict(np.load(BIG + f"/desi_{r}.npz")); D["W"] = float(D["W"]); Z = np.load(BIG + f"/sim_{src}_{0 if r in (1, 4) else r}.npz")      # rows 1 and 4 differ in DESI only
    for k in range(13):
        j = 0 if k == 1 else k; S = {c: Z[f"{c}{j}"] for c in ("R", "dv", "l1", "l2")}; S["W"] = float(Z["W"]); q = orph[Z[f"a{j}"]] | orph[Z[f"b{j}"]]; u = np.where(q, U[sky], 1.); nb = 500 if k == 0 else 300
        pd = BIG + f"/dw_{r}_{k}.npy"
        if os.path.exists(pd): a = np.load(pd)
        else: a = M.widths(D, nb=nb, seed=1 if k == 0 else 100 * k + 1)[0]; np.save(pd + f".{sky}.npy", a); os.replace(pd + f".{sky}.npy", pd)
        b = M.widths(S, wt(S, D, u), nb=nb, seed=2 if k == 0 else 100 * k + 2)[0]; X[r, k] = np.log(a[0] / b[0]), np.hypot(np.log(a[1:]).std(0), np.log(b[1:]).std(0))
np.savez(BIG + f"/ratio_{sky}.npz", X=X); print(sky, "done", np.exp(X[0, 0, 0]).round(3), X[0, 0, 1].round(3), flush=True)
