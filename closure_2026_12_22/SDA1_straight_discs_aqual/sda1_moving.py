"""SDA1 step 1b: rings that answer a changing pull, no held charge. python3 -B sda1_moving.py rings (frequencies, growing pulls, CLF4's equations without charge) ; python3 -B sda1_moving.py hist <part> <parts> (pull histories of the real neighbours) -> _external_data/sda1/hist_<part>.npz. Reads no measured warp.
m z'' = -S z + (E - m) g(t). Modes u_k with w_k^2 [a0/R_d]; bend = B Sum_k c_k x_k, x_k'' + w_k^2 x_k = w_k^2 g(t), Sum c_k = 1. Settled: x_k = g. Straight-line histories, piecewise linear in time, solved exactly step by step."""
from sda1_laws import *
from scipy.linalg import eigh
HERE = os.path.dirname(os.path.abspath(__file__)); GYR, KPC = 3.15576e16, 3.0856775814913673e19; NT, TB = 101, 5.0; TT = np.linspace(-TB, 0, NT)
def table(law, h):
    from sda1_ring import S15
    if law == "simple": Z = np.load(S15 + "/ring.npz"); return Z["QG"], Z[f"{h}"]
    Z = np.load(os.path.join(HERE, f"ring_{law}_{h}.npz")); return Z["QG"], Z["T"]
def modes(row, WV):
    n = int(round((-2 + math.sqrt(4 + 4 * (len(row) - 2))) / 2)); m, E, S = row[2:2 + n], row[2 + n:2 + 2 * n], row[2 + 2 * n:].reshape(n, n); S = 0.5 * (S + S.T); S = S - np.diag(S.sum(1)); w, U = eigh(S, np.diag(m)); k = w > 1e-6 * w.max(); c = ((WV @ U) * (U.T @ (E - m)))[k] / w[k]; return w[k], c / c.sum(), c.sum()
def mode_table(law, h):
    from sda1_ring import r15
    QG, T = table(law, h); R = [modes(t, r15.WV) for t in T]; n = min(len(r[0]) for r in R); return QG, np.array([r[0][:n] for r in R]), np.array([r[1][:n] / r[1][:n].sum() for r in R])
def follow(g, dt, w, flat):
    """answer now of oscillators x'' + w^2 x = w^2 g, g piecewise linear [..., time]; settled at the start, or flat and at rest"""
    x = np.zeros(g.shape[:-1]) if flat else g[..., 0].copy(); v = np.zeros_like(x); c, s = np.cos(w * dt), np.sin(w * dt)
    for i in range(g.shape[-1] - 1): a, b = g[..., i], (g[..., i + 1] - g[..., i]) / dt; A, B = x - a, (v - b) / w; x, v = a + b * dt + A * c + B * s, b - w * A * s + w * B * c
    return x
if __name__ == "__main__" and sys.argv[1] == "rings":
    from sda1_ring import r15; bad = 0; O = open(os.path.join(HERE, "sda1_moving_rings.out"), "w")
    def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
    def ck(ok, m):
        global bad; P(("PASS " if ok else "FAIL ") + m); bad += not ok
    t = np.linspace(-6, 0, 2401); w = 7.0; T = 0.7; g = np.exp(t / T); x = follow(g[None], t[1] - t[0], w, False)[0]; w2 = w * w; ex = w2 / (w2 + 1 / T ** 2); ck(abs(x / ex - 1) < 2e-3, f"one ring mode under a pull growing as exp(t/T): {x:.5f} against w^2/(w^2 + 1/T^2) = {ex:.5f}")
    g = np.cos(3.0 * t); x = follow(g[None], t[1] - t[0], w, False)[0]; om = 3.0; p = w2 / (w2 - om ** 2); x0 = math.cos(om * t[0]); v0 = -p * om * math.sin(-om * t[0]) * -1; A, Bc = x0 - p * math.cos(om * t[0]), (0 - (-p * om * math.sin(om * t[0]))) / w; ex = p + A * math.cos(w * 6) + Bc * math.sin(w * 6); ck(abs(x / ex - 1) < 2e-3, f"the same under an oscillating pull: {x:.5f} against {ex:.5f}")
    unit = lambda a0, Rd: math.sqrt(a0 / (Rd * KPC)) * GYR
    for h in (0.1, 0.2, 0.3):
        QG, w, c = mode_table("simple", h); P(f"h {h}: every mode bends the disc the same way (least share {c.min():+.3f}); slowest mode w^2 {w[:,0].min():.4f} to {w[:,0].max():.3f} a0/R_d")
        for q in (0.27, 0.46, 1.4, 7.5):
            wq = np.exp([np.interp(math.log(q), np.log(QG), np.log(w[:, k])) for k in range(w.shape[1])]); cq = np.array([np.interp(math.log(q), np.log(QG), c[:, k]) for k in range(c.shape[1])]); f = np.sqrt(wq) * unit(A0["canonical"], 3.0); P(f"   q {q:5.2f}, canonical, R_d 3 kpc: periods {np.round(2*math.pi/f[:4],2)} Gyr; bend over the settled one for a pull growing over T = " + ", ".join(f"{T} Gyr {(cq*f**2/(f**2+1/T**2)).sum():.3f}" for T in (0.1, 0.25, 0.5, 1, 2, 5, 10)))
    # CLF4's fall without charge
    M, p = 1.0, 0.3; a = lambda Mt: 1 - p * Mt / (M + Mt); ck(a(0.0) == 1.0, f"CLF4's fall a = g - p M_tau/(M_b + M_tau): with no held charge {a(0.0):.3f} g (with 2.6 M_b and p = 0.3 it would be {a(2.6):.3f}); with none there is nothing that could move against the disc, so the ring push stays SYN15's")
    P("ALL PASS" if not bad else f"{bad} FAIL"); sys.exit(bad > 0)
if __name__ == "__main__" and sys.argv[1] == "hist":
    from sda1_neigh import *; import time; k_, K_ = int(sys.argv[2]), int(sys.argv[3]); OUT = os.path.join(ROOT, "_external_data", "sda1"); os.makedirs(OUT, exist_ok=True); idx = np.arange(len(own))[k_::K_]; SPD = (0.5, 1.0, 2.0); G = np.zeros((len(idx), len(SPD), ND, NT), np.float32); t0 = time.time(); a0 = A0["canonical"]; KMS = 1.0227121650537077e-3                  # Mpc per Gyr per km/s
    for a, i in enumerate(idx):
        M1, X, m, bg, rot, gn, g0, spread, lump = draws(i)
        if len(m) == 0: continue
        rng = np.random.default_rng(5000 + i); gs, gi = np.unique(gn, return_inverse=True); s = np.where(np.isfinite(spread) & ~lump, spread, 0) * 1.5
        for d in range(ND):
            vg = 283.0 * rng.normal(size=(len(gs), 3)); vg[gs == g0] = 0; vel = vg[gi] + s[:, None] * rng.normal(size=(len(m), 3)); own_v = 1.5 * (S["sv"][g0] if cnt[g0] > 1 else 0) * rng.normal(size=3); vel = (vel - own_v) * KMS; q = np.linalg.norm(X[d], axis=1) < RMAX; x0, ve, gm = X[d][q], vel[q], sp.GM * m[q]
            for j, f in enumerate(SPD):
                Y = x0[:, None, :] + f * ve[:, None, :] * TT[None, :, None]; r2 = (Y ** 2).sum(-1) + 0.01 ** 2; gN = (gm[:, None, None] * Y / (r2 * np.sqrt(r2))[..., None]).sum(0); G[a, j, d] = (LAW["simple"].W(np.linalg.norm(gN, axis=1) / a0 + 1e-15) * gN[:, 0])
        if a % 200 == 0: print(f"part {k_}: {a}/{len(idx)} [{time.time()-t0:.0f} s]", flush=True)
    np.savez(OUT + f"/hist_{k_}.npz", idx=idx, G=G); print(f"part {k_} done {time.time()-t0:.0f} s", flush=True)
