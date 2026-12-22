"""RGS1: the quick fit of the mocks against SYN14's own fit, on made-up data (random signs, planted 0, 0.55, 1). python3 -B rgs1_quick.py -> rgs1_quick.out"""
from rgs1_lib import *; import time
O = open(HERE + "/rgs1_quick.out", "w"); L = Lane("canonical"); np = L.np; rng = np.random.default_rng(4); d, r, tq, tf = [], [], 0, 0
for ln in ("syn15", "clf1c", "syn16"):
    Z = np.load(f"{SC}/fc_{ln}_canonical.npz")
    for i in range(3):
        F, s, D, k = [Z[f"{i}|0.2|{x}"] for x in "FsDk"]
        for A in (0, 0.55, 1.0): y = (L.w - np.median(L.w)) * rng.choice([-1, 1], L.n) + A * D[np.arange(L.n), rng.integers(0, D.shape[1], L.n)]; t = time.process_time(); a = L.quick(F, s, k, y); u = time.process_time(); b = L.fit(F, s, k, w=y); tq, tf = tq + u - t, tf + time.process_time() - u; d.append(abs(a[0] - b[0]) / b[1]); r.append(a[1] / b[1])
ok = max(d) < 0.1 and max(abs(np.array(r) - 1)) < 0.05; m = f"{'PASS' if ok else 'FAIL'} {len(d)} made-up skies: A differs by at most {max(d):.3f} of its error, the error by {max(abs(np.array(r)-1)):.3f}; {tf/tq:.1f} times faster"; print(m); print(m, file=O); sys.exit(not ok)
