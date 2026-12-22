"""SYN16 A, added check (DEPARTURES 1): is the gap between 'R_3 = 6 Mpc for all' and SYN15's reach-free pulls the missing far neighbours, or a slip in syn16_pull.py? SYN14's own loop, own lines, same seeds, no reach limit, cut at the same 6 Mpc, first 4 draws of every 24th disc. python3 -B syn16_radius.py <part> <parts> | join <parts>. Information only."""
import os, sys, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); S14 = os.path.join(os.path.dirname(HERE), "SYN14_real_discs"); REPO = os.path.abspath(os.path.join(HERE, *[".."] * 3)); sys.path.insert(0, S14); SC = os.environ["SYN16_SCRATCH"]; ED = os.path.join(REPO, "_external_data", "syn14_warps")
from syn14_pull import *; HERE = os.path.dirname(os.path.abspath(__file__))
if sys.argv[1] == "join":
    Z = [np.load(f"{SC}/r_{k}.npz") for k in range(int(sys.argv[2]))]; i = np.concatenate([z["idx"] for z in Z]); A = np.concatenate([z["dA"] for z in Z]).astype(float); o = np.argsort(i); i, A = i[o], A[o]; B = np.load(HERE + "/pull.npz"); far = np.load(ED + "/fc_far.npz")["dA"]; L = []; bad = 0; n = lambda x: np.linalg.norm(x, axis=-1)
    for f, ft in enumerate(("canonical", "alt")):
        b = B["dA"][i, :4, 3, f].astype(float); a = A[:, :4, f]; k = n(a) > 0; r = n(b[k]) / n(a[k]); d = n(b[k] - a[k]) / n(a[k]); ok = abs(np.median(r) - 1) < 0.02 and np.percentile(d, 84) < 0.05; bad += not ok
        L.append(f"{'PASS' if ok else 'FAIL'} {ft}: syn16_pull.py over SYN14's own loop, same 6 Mpc and draws (16, 50, 84): {np.percentile(r, [16, 50, 84]).round(4)}; vector difference median {np.median(d):.1e}, 84 per cent {np.percentile(d, 84):.1e}; {int(k.sum())} draws")
        s = k.any(1); q = np.median(n(a[s]), 1) / np.median(n(far[i[s], :, f]), 1); L.append(f"     {ft}: SYN14's own loop cut at 6 Mpc over SYN15's run to 22 Mpc: median {np.median(q):.2f}")
    print("\n".join(L)); open(HERE + "/syn16_radius.out", "w").write("\n".join(L) + "\n"); sys.exit(bad > 0)
from astropy.io import fits; from scipy.spatial import cKDTree
src = open(S14 + "/syn14_forecast.py").read(); body = src[src.index("C, H0 = 299792.458"):src.rindex("np.savez(ED + f")]; part, run = sys.argv[1], "main"; sys.argv = ["x", "main", part, sys.argv[2]]; ND, RMAX, CASES = 24, 6.0, [("canonical", 0), ("alt", 0)]
for a, b in (("sys.argv[3]", "sys.argv[3]"), ("idx = np.arange(len(own))[k_::K_]", "idx = np.arange(0, len(own), 24)[k_::K_]"), ("    for d in range(ND):", "    for d in range(4):")): assert body.count(a) == 1; body = body.replace(a, b)
exec(compile(body, "syn14 loop", "exec")); np.savez(f"{SC}/r_{part}.npz", idx=idx, dA=out); print(f"part {part}: {len(idx)} discs, {time.time()-t0:.0f} s")
