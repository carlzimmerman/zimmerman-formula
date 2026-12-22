"""SYN12 step 1: extra pull of the neighbours on lone discs. python3 -B syn12_field.py <foot> <n: 0, 8, 10> <N> <set: main | small | member | scatter> -> field_<...>.npz"""
from syn12_lib import *
import time
foot, n, N, st = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; t0 = time.time()
kw = dict(main={}, small=dict(msmin=1e9, msmax=1e10), member=dict(members=True), scatter=dict(extra=2.5))[st]; c = catalogue(**kw); g = Grid(N); T = c["T"]
rho = g.deposit(c["X"], c["M"]) - sphere_mean(g, c["X"], c["M"]); f, it, e = g.solve(rho, A0[foot], cterm(foot, n), c["X"][T])
src = sf.rfftn((4 * np.pi * GM * rho).astype(np.float32)); gN = g.force(-src / g.k2, c["X"][T])
# template: Yukawa field of total group masses, own group left out for a lone disc, kept for a member (its halo as M(<r) ~ r up to R_200), distances with their own 2.5 Mpc scatter
rng = np.random.default_rng(77); D = np.linalg.norm(c["GX"], axis=1); GX = c["GX"] * (1 + 2.5 * rng.normal(size=len(D)) / D)[:, None]; tp = {}
RHOC = 3 * H0 ** 2 / (8 * math.pi * G) * MPC ** 3 / MS; R2 = np.maximum((c["GMt"] / (4 / 3 * math.pi * 200 * RHOC)) ** (1 / 3), 1e-3); mem = st == "member"
u = c["X"][T] / np.linalg.norm(c["X"][T], axis=1)[:, None]; tru = c["GX"][np.maximum(c["own"], 0)]; sky = u * np.linalg.norm(tru, axis=1)[:, None] - tru; los = rng.normal(size=len(T)) * np.linalg.norm(sky, axis=1) / math.sqrt(2)
for lam in (8.0, 2.0):
    out = []
    for i, (t, o) in enumerate(zip(T, c["own"])):
        x0 = (GX[o] + (sky[i] + los[i] * u[i] if mem else 0)) if o >= 0 else c["X"][t]; d = GX - x0; r = np.maximum(np.linalg.norm(d, axis=1), 0.02 if mem else 0.3); m = c["GMt"] * np.minimum(1, r / R2)
        if o >= 0 and not mem: m[o] = 0
        out.append(((GM * m * np.exp(-r / lam) * (1 + r / lam) / r ** 3)[:, None] * d).sum(0))
    tp[lam] = np.array(out)
np.savez(os.path.join(HERE, f"field_{foot}_{n}_{N}_{st}.npz"), dA=f, gN=gN, t8=tp[8.0], t2=tp[2.0], Mb=c["M"][T], Ms=c["Ms"][T], pgc=c["pgc"][T], nm=c["nm"], X=c["X"][T])
a = np.linalg.norm(f, axis=1); b = np.linalg.norm(gN, axis=1); q = lambda v: " ".join(f"{x:.2e}" for x in np.percentile(v, [16, 50, 84]))
P = f"{foot:9s} n={n:2d} N={N} {st:7s}: {len(T)} discs of {len(c['X'])} galaxies, H0 {c['H']:.1f}, box baryons {c['M'].sum():.2e}; dA (16, 50, 84 per cent) {q(a)}; Newton pull of the neighbours' baryons {q(b)} m/s^2; lone (one member) {np.mean(c['nm']==1):.2f}; rounds {it}, last change {e:.0e}"
print(P, f"[{time.time()-t0:.0f} s]"); open(os.path.join(HERE, f"field_{foot}_{n}_{N}_{st}.out"), "w").write(P + "\n")
