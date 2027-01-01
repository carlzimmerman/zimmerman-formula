"""LCC25: how good is "the host's field is even across the satellite"? An ESTIMATE by numbers, not a proof.

    python3 -B closure_2026_12_31/LCC25_no_shared_push_in_full/how_even.py

net_push_exact (Lean) says: what the push on the charge in a cube misses of charge x host's push is exactly the
leftover stress through the surface of the cube. Here that surface term is worked out for the law on record,
E = p/(1-p), with a point-like host M at distance R and a point-like satellite q, so for a satellite smaller than
the cube. The flux on the surface is the host's own plus the satellite's from the law made straight around P0;
that is right to first order in both, so the numbers are right in size and not to their last digit.
Information only; adopts nothing."""
import numpy as np


def E(p):
    return p / (1 - p)


def W(p):
    return -p - np.log(1 - p)          # E is its slope


def surface(mu, x, p0, n=48):
    """(net surface term, sum of its sizes), both over charge x host's push; q = mu M, half width L = x R"""
    M, L = 4 * np.pi * p0, x            # R = 1, the host sits at (-1, 0, 0)
    q = mu * M
    P0, h0 = np.array([p0, 0, 0]), np.array([E(p0), 0, 0])
    B = np.array([1 / (1 - p0) ** 2, 1 / (1 - p0), 1 / (1 - p0)])      # second slope of the energy at P0
    t, w = np.polynomial.legendre.leggauss(n)
    t, w = t * L, w * L
    net, size = np.zeros(3), 0.0
    for ax in range(3):
        a, b = [k for k in range(3) if k != ax]
        for s in (1, -1):
            X = np.zeros((n, n, 3))
            X[..., ax], X[..., a], X[..., b] = s * L, t[:, None], t[None, :]
            d = X + np.array([1.0, 0, 0])
            host = M / (4 * np.pi) * d / np.linalg.norm(d, axis=-1)[..., None] ** 3
            own = q * np.sqrt(B.prod()) * X / (4 * np.pi * (X * X * B).sum(-1)[..., None] ** 1.5)
            P = host + own
            m = np.linalg.norm(P, axis=-1)
            H = (E(m) / m)[..., None] * P
            p, eta = P - P0, H - h0
            psi = W(m) - W(p0) - p @ h0
            nv = np.zeros(3)
            nv[ax] = s
            T = eta * (p @ nv)[..., None] - nv * ((eta * p).sum(-1) - psi)[..., None]
            ww = w[:, None] * w[None, :]
            net += (T * ww[..., None]).sum((0, 1))
            size += (np.linalg.norm(T, axis=-1) * ww).sum()
    return np.linalg.norm(net) / (q * E(p0)), size / (q * E(p0))


if __name__ == "__main__":
    print("surface term over charge x host's push, at the cube where the sum of its sizes is least")
    print("host's flux   q/M     half width/distance   sum of its sizes   net      sizes/(q/M)^(1/3)")
    for p0 in (0.1, 0.2, 0.4):
        for mu in (1e-3, 1e-4, 1e-5, 1e-6):
            xs = mu ** (1 / 3) * np.geomspace(0.35, 2.0, 24)
            x = min(xs, key=lambda x: surface(mu, x, p0, 24)[1])
            net, size = surface(mu, x, p0)
            print(f"{p0:8.1f}   {mu:7.0e}   {x:12.4f}   {size:18.4f}   {net:10.5f}   {size / mu ** (1 / 3):10.2f}")
