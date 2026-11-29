# CLA2 pre-freeze timing of the direct-sum kernel on random points (no physics).
import torch, time
dev = torch.device("mps")
for N in (13000, 25000, 34000, 43500, 55500, 70000, 85000):
    x = torch.randn(N, 3, device=dev); m = torch.ones(N, device=dev); B = 2048; e2 = 0.01
    def acc():
        x2 = (x * x).sum(1); xa = torch.cat([x, torch.ones(N, 1, device=dev), x2[:, None]], 1)
        mx = torch.cat([m[:, None] * x, m[:, None]], 1); out = torch.empty_like(x)
        for i in range(0, N, B):
            xi = x[i:i + B]; xi2 = x2[i:i + B, None]
            Lm = torch.cat([-2 * xi, xi2 + e2, torch.ones_like(xi2)], 1)
            w = (Lm @ xa.T).clamp_min_(1e-3 * e2).pow_(-1.5); s = w @ mx; out[i:i + B] = s[:, :3] - xi * s[:, 3:4]
        return out
    acc(); torch.mps.synchronize(); t = time.time()
    for _ in range(5): o = acc()
    torch.mps.synchronize(); print(N, f"{(time.time() - t) / 5:.4f} s per force", flush=True)
