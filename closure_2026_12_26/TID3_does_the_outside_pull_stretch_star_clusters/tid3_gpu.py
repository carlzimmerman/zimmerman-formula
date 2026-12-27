"""TID3: made-up star clusters under MOND with the Galaxy's outside pull, star by star on the graphics chip. No real data.
The outside pull (about 2 a0 near the Sun) is 10 to 50 times the pull inside a small cluster. MOND's field equation then becomes linear for what is inside, and the pull of each star adds up. Along the line to the Galaxy's centre (x) it is stronger than across it.
  AQUAL (Bekenstein and Milgrom 1984):  potential = -G m / (mu sqrt(1+L)) / sqrt(x^2/(1+L) + y^2 + z^2),   L = dln mu / dln g at the outside pull
  QUMOND (Milgrom 2010; both forms in Banik and Zhao, arXiv 1509.08457):  potential = -G m nu / r (1 + K/2 (y^2+z^2)/r^2),   K = dln nu / dln g_Newton
with the galaxies' law of this programme: mu = g/(a0+g). The tide, the births and the steps are those of TID1 and TID2.
python3 -B tid3_gpu.py <cb | cr | ab | qb | nb> [2] -> _external_data/tid3/ux_<tag>_NNN.npz ; c, a: a0 canonical, alt; b: born in balance with the pull, r: born round; qb: QUMOND; nb: Newton's even pull with the same births. 2: a second batch with other births (numbers from 200). python3 -B tid3_gpu.py check"""
import os, sys, time, numpy as np, mlx.core as mx
HERE = os.path.dirname(os.path.abspath(__file__)); [sys.path.insert(0, os.path.join(HERE, "..", d)) for d in ("TID1_does_the_tide_move_small_star_clusters", "TID2_the_shape_of_star_clusters")]; BIG3 = os.path.join(HERE, "..", "..", "_external_data", "tid3"); os.makedirs(BIG3, exist_ok=True)
from tid1_nbody import imf, G, OM, TX, nu2, MYR
from tid2_gpu import A
UN = 1e6 / 3.0857e16; A0S = dict(c=9.3603e-11 / UN, a=1.1312e-10 / UN); R0 = 8178.; THIN, SUN = .0342, .1        # a0 in (km/s)^2 per pc
def outside(a0, R=R0): x = OM ** 2 * R0 ** 2 / R / a0; mu = x / (1 + x); y = x * mu; nu = 1 / mu; s = (.25 + 1 / y) ** .5; K = -1 / (2 * y * s) / (.5 + s); return x, mu, 1 / (1 + x), nu, K        # outside pull in a0 (flat turning speed), mu, L, nu, K
B3 = mx.fast.metal_kernel(name="pull_uneven", input_names=["y", "w", "m", "seg", "n2", "c"], output_names=["v", "a"], source="""
 uint i = thread_position_in_grid.x; int s0 = seg[2*i], s1 = seg[2*i+1]; float3 xi = float3(y[3*i], y[3*i+1], y[3*i+2]), f = float3(0); float E = c[3], u = c[5], K = c[6]; bool q_ = c[7] > .5f;
 for (int j = s0; j < s1; j++) { float3 d = float3(y[3*j], y[3*j+1], y[3*j+2]) - xi;
  if (q_) { float q = rsqrt(dot(d, d) + E), t = 1.5f * K * (d.y * d.y + d.z * d.z) * q * q, g = m[j] * q * q * q; f += g * float3(d.x * (1 + t), d.y * (1 - K + t), d.z * (1 - K + t)); }
  else { float3 e = float3(d.x * u, d.y, d.z); float q = rsqrt(dot(d, e) + E); f += (m[j] * q * q * q) * e; } }
 f *= c[4]; a[3*i] = f.x; a[3*i+1] = f.y; a[3*i+2] = f.z; float h = .5f * c[0], t = c[1] * h, s = 2 * t / (1 + t * t), p0 = w[3*i], q0 = w[3*i+1]; float p = p0 + q0 * t, r = q0 - p0 * t; p0 += r * s; q0 -= p * s;
 v[3*i] = p0 + h * (f.x + c[2] * y[3*i]); v[3*i+1] = q0 + h * f.y; v[3*i+2] = w[3*i+2] + h * (f.z - n2[i] * y[3*i+2]);""")
def run(cl, con, dt=.01, ns=60000, every=2000, eps=.03, say=None):
    """cl: list of (places, speeds, masses, up-and-down squeeze); con: (strength, 1/(1+L), K, QUMOND or not)"""
    n = [len(c[2]) for c in cl]; o = np.r_[0, np.cumsum(n)]; N = int(o[-1]); f = lambda a: mx.array(np.ascontiguousarray(a, dtype=np.float32)); x, v, m = f(np.concatenate([c[0] for c in cl]).ravel()), f(np.concatenate([c[1] for c in cl]).ravel()), f(np.concatenate([c[2] for c in cl])); n2 = f(np.repeat([c[3] for c in cl], n)); seg = mx.array(np.stack([np.repeat(o[:-1], n), np.repeat(o[1:], n)], 1).astype(np.int32).ravel()); k_ = [con[0], con[1], con[2], float(con[3]), 0]; c = f([dt, OM, TX, eps ** 2, *k_]); kw = dict(grid=(N, 1, 1), threadgroup=(256, 1, 1), output_shapes=[(3 * N,)] * 2, output_dtypes=[mx.float32] * 2); out = []
    _, a = B3(inputs=[x, v, m, seg, n2, f([0., OM, TX, eps ** 2, *k_])], **kw); mx.eval(a); t0 = time.time()
    if ns == 0: return np.array(a).reshape(-1, 3)
    for k in range(1, ns + 1):
        x, w = A(inputs=[x, v, a, n2, c], **kw); v, a = B3(inputs=[x, w, m, seg, n2, c], **kw)
        if k % 10 == 0: mx.eval(x, v, a)
        if k % every == 0: out.append(np.c_[np.array(x).reshape(-1, 3), np.array(v).reshape(-1, 3)])
        if say and k % say == 0: print(k, round(time.time() - t0), "s", flush=True)
    out = np.array(out); return [out[:, o[i]:o[i + 1]] for i in range(len(cl))]
def born(n, fr, q, g, S, L, balance):
    """Plummer ball, half its mass inside fr times Newton's tidal radius; speeds q times those of balance in the pull S / sqrt(x^2/(1+L)+y^2+z^2), the same in all directions. balance: drawn out along x by sqrt(1+L), which is then exactly at rest in that pull; else round, speeds for the mean pull"""
    m = imf(n, g); M = m.sum(); b = fr * (G * M / TX) ** (1 / 3) / 1.305; r = np.minimum(b / np.sqrt(g.random(n) ** (-2 / 3) - 1), 10 * b); u = lambda: (lambda d: d / np.linalg.norm(d, axis=1)[:, None])(g.normal(size=(n, 3))); x = r[:, None] * u(); z = np.zeros(n); k = np.ones(n, bool)
    while k.any(): a, c = g.random(k.sum()), .1 * g.random(k.sum()); ok = c < a * a * (1 - a * a) ** 3.5; i = np.flatnonzero(k)[ok]; z[i] = a[ok]; k[i] = False
    s = S if balance else S * ((1 + L) ** .5 + 2) / 3; v = (q * z * np.sqrt(2 * s * M) * (r * r + b * b) ** -.25)[:, None] * u()
    if balance: x[:, 0] *= (1 + L) ** .5
    x -= (m[:, None] * x).sum(0) / M; v -= (m[:, None] * v).sum(0) / M; v[:, 0] += OM * x[:, 1]; v[:, 1] -= OM * x[:, 0]; return x, v, m
GRID = [(n, fr, q, s, d) for n, S, Q in ((300, 2, (1., 1.25, 1.5)), (600, 2, (1., 1.25, 1.5)), (1200, 1, (1., 1.25, 1.5)), (2500, 1, (1., 1.25))) for s in range(S) for q in Q for fr in (.15, .3, .45, .6) for d in (THIN, SUN)]
def con(tag):
    if tag[0] == "n": return (G, 1., 0., False), 0., 0., 1., 1., 0.
    x, mu, L, nu, K = outside(A0S[tag[0] if tag[0] != "q" else "c"]); return ((G * nu, 1., K, True) if tag[0] == "q" else (G / mu / (1 + L) ** .5, 1 / (1 + L), 0., False)), (L if tag[0] != "q" else (1 / (1 + K / 2)) ** 2 - 1), x, mu, nu, K
if __name__ == "__main__":
    tag = sys.argv[1]
    if tag == "check":
        for t in "caq": c, L, x, mu, nu, K = con(t + "b"); X = np.array([[0, 0, 0], [5., 0, 0], [0, 5., 0], [0, 0, 5.], [3., 0, 4.]]); a = run([(X, 0 * X, np.array([1000., 1e-9, 1e-9, 1e-9, 1e-9]), 0.)], c, ns=0, eps=1e-4)[1:] * 25 / (G * 1000); print({"c": "AQUAL, canonical", "a": "AQUAL, alt", "q": "QUMOND, canonical"}[t] + ": outside pull %.2f a0, mu %.3f, nu %.3f, L %.3f, K %.3f; pull along the line %.3f, along the turning %.3f, out of the disc %.3f times Newton's; at 53 degrees %s; long axis of the equal-potential surface %.3f" % (x, mu, nu, L, K, -a[0, 0], -a[1, 1], -a[2, 2], (-a[3]).round(3).tolist(), (1 + L) ** .5))
        c, L = con("cb")[:2]; cl = [(*born(n, fr, q, np.random.default_rng(5 * n), c[0], L, True), nu2()) for n, fr, q in ((300, .15, 1.), (400, .3, 1.25), (650, .45, 1.5))]
        def energy(x, v, m, e2=9e-4): d = x[:, None] - x[None]; W = -.5 * c[0] * (m[:, None] * m / np.sqrt(d[..., 0] ** 2 * c[1] + d[..., 1] ** 2 + d[..., 2] ** 2 + e2)); np.fill_diagonal(W, 0); return .5 * (m * (v ** 2).sum(1)).sum() + W.sum() + .5 * (m * (-TX * x[:, 0] ** 2 + nu2() * x[:, 2] ** 2)).sum(), W.sum()
        for (x, v, m, _), o in zip(cl, run(cl, c, ns=30000, every=10000)): E, P = energy(x, v, m); print("energy lost or gained after 98, 196, 293 million years, in units of the first binding energy:", " ".join("%+.4f" % ((energy(k[:, :3].astype(float), k[:, 3:].astype(float), m)[0] - E) / abs(P)) for k in o))
    else:
        c, L = con(tag)[:2]; bal = tag[1] == "b"; two = sys.argv[2:3] == ["2"]; t = time.time(); S = c[0] if tag[0] != "q" else c[0] * (1 + c[2] / 2); C = [born(n, fr, q, np.random.default_rng([31 if two else 30, n, int(100 * fr), int(100 * q), s, int(1e4 * d)]), S, L, bal) for n, fr, q, s, d in GRID]; r = run([(*a, nu2(k[4])) for a, k in zip(C, GRID)], c, say=10000)
        for i, ((n, fr, q, s, d), a, o) in enumerate(zip(GRID, C, r)): np.savez(os.path.join(BIG3, "ux_%s_%03d.npz" % (tag, i + 200 * two)), o=o.astype("f4"), m=a[2], birth=np.array([n, fr, q, s]), dens=d, t=(np.arange(len(o)) + 1) * 20 * MYR)
        print(tag, len(GRID), "clusters done in %.0f s" % (time.time() - t), flush=True)
