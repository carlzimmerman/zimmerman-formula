"""SDA1 step 3b: does the neighbours' pull change with the curve or with a0 = 1.2e-10? 400 discs (seed 2), all 8 draws, SYN14's program with W exchanged. python3 -B sda1_curve_pull.py <part> <parts> ; join <parts>. Reads no measured warp."""
from sda1_neigh import *; import time
OUT = os.path.join(ROOT, "_external_data", "sda1"); os.makedirs(OUT, exist_ok=True); sp.A0 = dict(sp.A0, usual=1.2e-10); pick = np.sort(np.random.default_rng(2).choice(len(own), 400, replace=False)); CASE = [("simple", "canonical"), ("simple", "alt"), ("simple", "usual")] + [(l, f) for l in ("standard", "rar") for f in ("canonical", "alt", "usual")]
if sys.argv[1] == "join":
    n = int(sys.argv[2]); Z = [np.load(OUT + f"/curve_{k}.npz") for k in range(n)]; D = np.concatenate([z["D"] for z in Z]); I = np.concatenate([z["idx"] for z in Z]); O = open(os.path.join(HERE, "sda1_curve_pull.out"), "w"); FC = np.load(ED + "/fc_far.npz")["dA"]; bad = 0; nn = lambda a: np.linalg.norm(a, axis=-1); med = {}
    def P(*a): print(*a); print(*a, file=O)
    e = np.nanmax(np.abs(nn(D[:, :, 0]) / nn(FC[I][:, :, 0]) - 1)); ok = e < 1e-3; bad += not ok; P("PASS" if ok else "FAIL", f"simple curve, canonical, returns SYN14's stored pulls: largest difference {e:.1e}, {len(I)} discs")
    for c, (l, f) in enumerate(CASE):
        b = {"canonical": 0, "alt": 1, "usual": 1}[f]; r = nn(D[:, :, c]) / nn(D[:, :, b]); ax = (D[:, :, c, 0].mean(1), D[:, :, b, 0].mean(1)); sl = float((ax[0] * ax[1]).sum() / (ax[1] ** 2).sum()); med[f"{l}|{f}"] = float(np.nanmedian(r)); P(f"{l:9s} {f:9s} over simple {('canonical','alt')[b]}: size, median {np.nanmedian(r):.4f} (16 to 84: {np.nanpercentile(r,16):.4f} to {np.nanpercentile(r,84):.4f}); along the axis, slope {sl:.4f}")
    np.savez(os.path.join(HERE, "curve_pull.npz"), **med); P("ALL PASS" if not bad else f"{bad} FAIL"); sys.exit(bad > 0)
k_, K_ = int(sys.argv[1]), int(sys.argv[2]); idx = pick[k_::K_]; D = np.full((len(idx), ND, len(CASE), 3), np.nan); t0 = time.time(); simple = sp.W
for a, i in enumerate(idx):
    M1, X, m, bg, rot, *_ = draws(i)
    if len(m) == 0: D[a] = 0; continue
    for d in range(ND):
        q = np.linalg.norm(X[d], axis=1) < RMAX
        for l in ("simple", "standard", "rar"):
            sp.W = simple if l == "simple" else LAW[l].W; js = [j for j, c in enumerate(CASE) if c[0] == l]; D[a, d, js] = sp.pull(M1, X[d][q], m[q], [(CASE[j][1], 0) for j in js], rmax=2 * RMAX, rot=rot[d], bg=bg)
np.savez(OUT + f"/curve_{k_}.npz", idx=idx, D=D); print(f"part {k_} done {time.time()-t0:.0f} s")
