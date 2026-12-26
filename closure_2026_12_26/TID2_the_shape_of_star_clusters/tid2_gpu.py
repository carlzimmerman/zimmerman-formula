"""TID2: more made-up star clusters, also heavy ones and ones where the disc is thin. Plain Newton, every star pulls every star, the Galaxy's tide; the same equations, steps and births as TID1's tid1_nbody.py, many clusters side by side on the graphics chip (needs mlx). No real data.
python3 -B tid2_gpu.py <batch> -> _external_data/tid2/gx_*.npz ; "energy" -> speed, and the check that the energy is kept."""
import os, sys, time, numpy as np, mlx.core as mx
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "TID1_does_the_tide_move_small_star_clusters")); BIG2 = os.path.join(HERE, "..", "..", "_external_data", "tid2")
from tid1_nbody import birth, energy, G, OM, TX, nu2, MYR
A = mx.fast.metal_kernel(name="drift", input_names=["x", "v", "a", "n2", "c"], output_names=["y", "w"], source="""
 uint i = thread_position_in_grid.x; float h = .5f * c[0], t = c[1] * h, s = 2 * t / (1 + t * t); float p0 = v[3*i] + h * (a[3*i] + c[2] * x[3*i]), q0 = v[3*i+1] + h * a[3*i+1], r0 = v[3*i+2] + h * (a[3*i+2] - n2[i] * x[3*i+2]);
 float p = p0 + q0 * t, r = q0 - p0 * t; p0 += r * s; q0 -= p * s; w[3*i] = p0; w[3*i+1] = q0; w[3*i+2] = r0; y[3*i] = x[3*i] + c[0] * p0; y[3*i+1] = x[3*i+1] + c[0] * q0; y[3*i+2] = x[3*i+2] + c[0] * r0;""")
B = mx.fast.metal_kernel(name="pull", input_names=["y", "w", "m", "seg", "n2", "c"], output_names=["v", "a"], source="""
 uint i = thread_position_in_grid.x; int s0 = seg[2*i], s1 = seg[2*i+1]; float3 xi = float3(y[3*i], y[3*i+1], y[3*i+2]), f = float3(0); float E = c[3];
 for (int j = s0; j < s1; j++) { float3 d = float3(y[3*j], y[3*j+1], y[3*j+2]) - xi; float q = rsqrt(dot(d, d) + E); f += (m[j] * q * q * q) * d; }
 f *= c[4]; a[3*i] = f.x; a[3*i+1] = f.y; a[3*i+2] = f.z; float h = .5f * c[0], t = c[1] * h, s = 2 * t / (1 + t * t), p0 = w[3*i], q0 = w[3*i+1]; float p = p0 + q0 * t, r = q0 - p0 * t; p0 += r * s; q0 -= p * s;
 v[3*i] = p0 + h * (f.x + c[2] * y[3*i]); v[3*i+1] = q0 + h * f.y; v[3*i+2] = w[3*i+2] + h * (f.z - n2[i] * y[3*i+2]);""")
def run(cl, dt=.01, ns=60000, every=2000, eps=.03, say=None):
    """cl: list of (places, speeds, masses, up-and-down squeeze). -> list of arrays (ages, stars, 6)"""
    n = [len(c[2]) for c in cl]; o = np.r_[0, np.cumsum(n)]; N = int(o[-1]); f = lambda a: mx.array(np.ascontiguousarray(a, dtype=np.float32)); x, v, m = f(np.concatenate([c[0] for c in cl]).ravel()), f(np.concatenate([c[1] for c in cl]).ravel()), f(np.concatenate([c[2] for c in cl])); n2 = f(np.repeat([c[3] for c in cl], n)); seg = mx.array(np.stack([np.repeat(o[:-1], n), np.repeat(o[1:], n)], 1).astype(np.int32).ravel()); c = f([dt, OM, TX, eps ** 2, G, 0, 0, 0, 0]); kw = dict(grid=(N, 1, 1), threadgroup=(256, 1, 1), output_shapes=[(3 * N,)] * 2, output_dtypes=[mx.float32] * 2); out = []
    _, a = B(inputs=[x, v, m, seg, n2, f([0., OM, TX, eps ** 2, G, 0, 0, 0, 0])], **kw); mx.eval(a); t0 = time.time()
    for k in range(1, ns + 1):
        x, w = A(inputs=[x, v, a, n2, c], **kw); v, a = B(inputs=[x, w, m, seg, n2, c], **kw)
        if k % 10 == 0: mx.eval(x, v, a)
        if k % every == 0: out.append(np.c_[np.array(x).reshape(-1, 3), np.array(v).reshape(-1, 3)])
        if say and k % say == 0: print(k, round(time.time() - t0), "s", flush=True)
    out = np.array(out); return [out[:, o[i]:o[i + 1]] for i in range(len(cl))]
FR, Q3 = (.15, .3, .45, .6), (1., 1.25, 1.5); THIN, SUN, MID, FULL, LOW = .0342, .1, .065, .155, .0188        # stars and gas per cubic parsec: the squeeze is then 1, 3.14, 2, 4.9, 0.5 times the stretch
BATCH = dict(small=[(n, fr, q, s, d) for n, S in ((300, 4), (600, 3)) for s in range(S) for q in Q3 for fr in FR for d in (THIN, SUN)], mid=[(1200, fr, q, s, d) for s in range(2) for q in Q3 for fr in FR for d in (THIN, SUN)], large=[(2500, fr, q, 0, d) for q in Q3 for fr in FR for d in (THIN, SUN)], huge=[(5000, fr, q, 0, d) for q in Q3[:2] for fr in FR for d in (THIN, SUN)], giant=[(10000, fr, 1., 0, SUN) for fr in FR[:3]], between=[(600, fr, q, 9 + s, d) for s in range(2) for q in Q3 for fr in FR for d in (MID, FULL)], low=[(600, fr, q, 9 + s, LOW) for s in range(2) for q in Q3 for fr in FR])
if __name__ == "__main__":
    if sys.argv[1] == "energy":
        cl = [(*birth(n, .3, 1., np.random.default_rng(7 + i)), nu2()) for i, n in enumerate((5000,) * 6)]; run(cl, ns=20, every=20); t = time.time(); run(cl, ns=300, every=300); t = time.time() - t; print("6 clusters of 5000 stars: %.1f ms a step, %.0f thousand million pulls a second" % (t / 300 * 1e3, 6 * 25e6 * 300 / t / 1e9), flush=True); cl = [(*birth(n, fr, q, np.random.default_rng(7 * n + s)), nu2()) for n, fr, q, s in ((250, .15, 1., 0), (400, .3, 1.25, 1), (650, .45, 1.5, 2))]
        for (x, v, m, _), o in zip(cl, run(cl, ns=30000, every=10000)): E, P = energy(x, v, m, .03); print("energy lost or gained in 98, 196, 293 million years, in units of the first binding energy:", " ".join("%+.4f" % ((energy(k[:, :3].astype(float), k[:, 3:].astype(float), m, .03)[0] - E) / abs(P)) for k in o))
    else:
        b = sys.argv[1]; J = BATCH[b]; t = time.time(); r = run([(*birth(n, fr, q, np.random.default_rng([20, n, int(100 * fr), int(100 * q), s])), nu2(d)) for n, fr, q, s, d in J], say=10000)
        for i, ((n, fr, q, s, d), o) in enumerate(zip(J, r)): m = birth(n, fr, q, np.random.default_rng([20, n, int(100 * fr), int(100 * q), s]))[2]; np.savez(os.path.join(BIG2, "gx_%s_%03d.npz" % (b, i)), o=o.astype("f4"), m=m, birth=np.array([n, fr, q, s]), dens=d, t=(np.arange(len(o)) + 1) * 20 * MYR)
        print(b, len(J), "clusters done in %.0f s" % (time.time() - t), flush=True)
