# CLA4 pre-freeze timing + accuracy of the fused kernel vs float64 on random points and vs CLA3's torch kernel (no physics).
import time, numpy as np, torch
from cla4_kernel import accel_np
dev = torch.device("mps")
def torch_acc(xn, mn, e2, B=2048):
    x = torch.tensor(xn, device=dev); m = torch.tensor(mn, device=dev); N = len(mn)
    x2 = (x * x).sum(1); xa = torch.cat([x, torch.ones(N, 1, device=dev), x2[:, None]], 1)
    mx_ = torch.cat([m[:, None] * x, m[:, None]], 1); out = torch.empty_like(x)
    for i in range(0, N, B):
        xi = x[i:i + B]; xi2 = x2[i:i + B, None]
        Lm = torch.cat([-2 * xi, xi2 + e2, torch.ones_like(xi2)], 1)
        w = (Lm @ xa.T).clamp_min_(1e-3 * e2).pow_(-1.5); s = w @ mx_; out[i:i + B] = s[:, :3] - xi * s[:, 3:4]
    torch.mps.synchronize(); return out.cpu().numpy()
rng = np.random.default_rng(1)
# accuracy: a clustered cloud offset from the origin by 300 (halo centre away from the box origin)
n = 4000; xs = (rng.standard_normal((n, 3)) * np.r_[rng.uniform(0.5, 50, (n, 1))] ** 1).astype(np.float32) + np.float32(300.0)
ms = np.ones(n, np.float32); e2 = 0.8 ** 2
d = xs[None, :, :].astype(np.float64) - xs[:, None, :].astype(np.float64); r2 = (d ** 2).sum(2) + e2
ref = (ms[None, :, None] * d / r2[:, :, None] ** 1.5).sum(1)
a1 = accel_np(xs, ms, e2); a2 = torch_acc(xs, ms, e2)
nr = np.linalg.norm(ref, axis=1)
print("rel err fused  median %.2e p99 %.2e" % tuple(np.percentile(np.linalg.norm(a1 - ref, axis=1) / nr, [50, 99])))
print("rel err torch  median %.2e p99 %.2e" % tuple(np.percentile(np.linalg.norm(a2 - ref, axis=1) / nr, [50, 99])))
for N in (33000, 77000, 154000, 200000, 310000):
    x = rng.standard_normal((N, 3)).astype(np.float32) * 50; m = np.ones(N, np.float32)
    accel_np(x, m, 0.01); t = time.time()
    for _ in range(3): accel_np(x, m, 0.01)
    tf = (time.time() - t) / 3
    if N <= 154000:
        torch_acc(x, m, 0.01); t = time.time(); torch_acc(x, m, 0.01); tt = time.time() - t
    else: tt = float("nan")
    print(N, f"fused {tf:.4f} s per force; torch {tt:.4f} s", flush=True)
