#!/usr/bin/env python3
"""MAS2: does the unscreened law's extra acceleration grow with more masses (Part A) or with structure nested across
scales (Part B)? Criteria: MAS2_CRITERIA.md (frozen, 4b64df32cc). Units G = a0 = 1. Isolated (E0).
--mutate: kernel [F + 3 (F.n) n]; Q1 must FAIL. --part A|B to run one part. kappa = 1/2 FITTED. Adopts nothing."""
import sys, os, json, math
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "MAS1_mass_arrangement_search"))
import mas1, mas1_d1          # read-only imports (MAS1 engine v2 is mas1_d1.extra_field_v2)

MUT = "--mutate" in sys.argv
PART = sys.argv[sys.argv.index("--part") + 1] if "--part" in sys.argv else "AB"
JOBTAG = ("_" + sys.argv[sys.argv.index("--job") + 1]) if "--job" in sys.argv else ""
TAG = "mas2_MUTATE" if MUT else ("mas2" if PART == "AB" else f"mas2_{PART}") + JOBTAG
SEED = 20261208
A0 = mas1.A0
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

# ---------------- quadrature engine (Part B)
def fib(k, rot):
    i = np.arange(k) + 0.5; ph = np.arccos(1 - 2 * i / k); th = np.pi * (1 + 5 ** 0.5) * i
    v = np.stack([np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)], 1)
    return v @ rot.T

def rand_rot(rng):
    q, r = np.linalg.qr(rng.normal(size=(3, 3))); return q * np.sign(np.diag(r))

def _sum_plummer(Y, pos, m, eps, chunk=20000):
    """sum over members of the Plummer Newtonian field (G = 1), vectorised in chunks; returns k x 3."""
    out = np.zeros_like(Y)
    pos = np.asarray(pos, float); m = np.asarray(m, float); e2 = np.asarray(eps, float) ** 2
    for i in range(0, len(Y), chunk):
        d = Y[i:i + chunk, None, :] - pos[None, :, :]
        r2 = np.einsum("kni,kni->kn", d, d) + e2[None, :]
        w = m[None, :] / r2 ** 1.5
        out[i:i + chunk] = -np.einsum("kn,kni->ki", w, d)
    return out

def _F_of_g(g):
    gm = np.maximum(np.linalg.norm(g, axis=1), 1e-300)
    return (mas1.f_law(gm) / gm)[:, None] * g

def _sum_member_F(Y, pos, m, eps, chunk=20000):
    """sum over members of each member's OWN law field F(g_j) (Plummer, softening eps_j); curl-free each."""
    out = np.zeros_like(Y)
    pos = np.asarray(pos, float); m = np.asarray(m, float); e2 = np.asarray(eps, float) ** 2
    for i in range(0, len(Y), chunk):
        d = Y[i:i + chunk, None, :] - pos[None, :, :]
        r2 = np.einsum("kni,kni->kn", d, d)
        g = m[None, :] * np.sqrt(r2) / (r2 + e2[None, :]) ** 1.5
        k = -mas1.f_law(g) / np.maximum(g, 1e-300) * m[None, :] / (r2 + e2[None, :]) ** 1.5
        out[i:i + chunk] = np.einsum("kn,kni->ki", k, d)
    return out

def fields(Y, pos, m, eps, subtract):
    """F (law) and the analytic curl-free part at points Y (k x 3). Member cut: 10 x eps_j (0.5 at level 1, as MAS1 v2)."""
    pos = np.asarray(pos, float); m = np.asarray(m, float); eps = np.asarray(eps, float)
    F = _F_of_g(_sum_plummer(Y, pos, m, eps))
    A = np.zeros_like(Y)
    if subtract:
        A = _sum_member_F(Y, pos, m, eps) - _sum_member_F(Y, pos, m, 10.0 * eps)
        M = float(np.sum(m)); c = np.sum(pos * m[:, None], axis=0) / M
        A += _sum_member_F(Y, c[None, :], np.array([M]), np.array([0.5]))
    return F, A


class Quad:
    def __init__(self, rmin, rmax, per_dec, ndir, seed=7):
        self.lr = np.arange(math.log(rmin), math.log(rmax), math.log(10) / per_dec) + 0.5 * math.log(10) / per_dec
        self.dl = math.log(10) / per_dec
        rng = np.random.default_rng(seed)
        self.dirs = [fib(ndir, rand_rot(rng)) for _ in range(len(self.lr))]
        self.ndir = ndir
    def extra(self, x, pos, m, eps, subtract=True):
        x = np.asarray(x, float)
        pts = []; ns = []
        for lr, D in zip(self.lr, self.dirs):
            r = math.exp(lr); pts.append(x[None, :] - r * D); ns.append(D)
        Y = np.concatenate(pts); N = np.concatenate(ns)
        F, A = fields(Y, pos, m, eps, subtract); R = F - A
        Rn = np.sum(R * N, 1)
        if MUT: K = R + 3 * Rn[:, None] * N
        else:   K = R - 3 * Rn[:, None] * N
        integ = K.sum(0) * self.dl / self.ndir
        F0, A0_ = fields(x[None, :], pos, m, eps, subtract)
        return (F0[0] - A0_[0]) / 3.0 + integ + A0_[0]

def peak_search(q_coarse, q_fine, pos, m, eps, deep_idx, log):
    """candidates around deepest-level members; coarse screen, top 50 fine, best 10 Nelder-Mead (fine)."""
    pos = np.asarray(pos)
    d = np.array([np.min(np.linalg.norm(pos - pos[j], axis=1)[np.arange(len(pos)) != j]) for j in deep_idx])
    dirs26 = np.array([(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1) if (a, b, c) != (0, 0, 0)], float)
    dirs26 /= np.linalg.norm(dirs26, axis=1)[:, None]
    cands = [pos[j] + f * dj * u for j, dj in zip(deep_idx, d) for f in (0.5, 1.0, 2.0) for u in dirs26]
    sc = np.array([np.linalg.norm(q_coarse.extra(c, pos, m, eps)) for c in cands])
    top = np.argsort(-sc)[:50]
    fine = [(np.linalg.norm(q_fine.extra(cands[i], pos, m, eps)), cands[i]) for i in top]
    fine.sort(key=lambda t: -t[0])
    best = fine[0]
    for A, c in fine[:10]:
        scale = 0.2 * float(np.min(d))
        res = minimize(lambda z: -np.linalg.norm(q_fine.extra(z, pos, m, eps)), c, method="Nelder-Mead",
                       options={"xatol": 1e-3 * scale, "fatol": 1e-5, "maxiter": 200, "initial_simplex": c + scale * np.vstack([np.zeros(3), np.eye(3)])})
        if -res.fun > best[0]: best = (-res.fun, res.x)
    return float(best[0]), best[1]

def hierarchy(motif_pos, motif_m, lam, D, s):
    c = np.sum(motif_pos * motif_m[:, None], 0) / motif_m.sum(); mp = motif_pos - c
    pos = mp.copy(); m = np.full(len(mp), s / len(mp)) if D > 1 else motif_m / motif_m.sum() * s
    size = 1.0
    for lev in range(2, D + 1):
        size *= lam
        pos = np.concatenate([p + size * mp for p in pos]); m = np.repeat(m / len(mp), len(mp))
    eps = np.full(len(pos), 0.05 * size)
    return pos, m, eps, size

def quads(pos, size, per_dec=20, ndir=2000, coarse=False):
    sp = [np.min(np.linalg.norm(pos - p, axis=1)[np.linalg.norm(pos - p, axis=1) > 0]) for p in pos]
    rmin = 1e-3 * min(sp); rmax = 1e3 * max(2.0, np.ptp(pos, 0).max())
    if coarse: return Quad(rmin, rmax, 10, 300)
    return Quad(rmin, rmax, per_dec, ndir)

def part_B(J):
    P("\n== Part B: nested hierarchies (direct quadrature) ==")
    s = 1e4
    # Q1: lone Plummer mass, subtraction OFF, at r = 0.3
    q = Quad(1e-4, 1e4, 20, 2000)
    x = np.array([0.3, 0.0, 0.0]); pos = np.zeros((1, 3)); m = np.array([s]); eps = np.array([0.05])
    e = q.extra(x, pos, m, eps, subtract=False)
    ref = np.array(mas1.plummer_F(np.array([x[0]]), np.array([x[1]]), np.array([x[2]]), (0, 0, 0), s, 0.05, f=mas1.f_law)).ravel()
    Q1 = float(np.linalg.norm(e - ref)); J["Q1"] = Q1
    P(f"Q1 lone mass, no subtraction: |d| = {Q1:.2e} a0 (line 1e-3) -> {'PASS' if Q1 <= 1e-3 else 'FAIL'}")
    if MUT:
        return
    # Q2: Kuzmin (field from image masses; F is curl-free; quadrature with no subtraction, field supplied directly)
    a = 0.5
    def Fk(Y):
        zs = np.where(Y[:, 2] >= 0, Y[:, 2] + a, Y[:, 2] - a); rr = np.sqrt(Y[:, 0] ** 2 + Y[:, 1] ** 2 + zs ** 2)
        g = np.stack([-s * Y[:, 0] / rr ** 3, -s * Y[:, 1] / rr ** 3, -s * zs / rr ** 3], 1)
        return np.stack(mas1.Fvec(g[:, 0], g[:, 1], g[:, 2], f=mas1.f_law), 1)
    worst = 0.0
    for x in ([0.4, 0.0, 0.3], [0.0, 0.8, -0.5], [1.2, -0.3, 0.6]):
        x = np.array(x); pts = []; ns = []
        for lr, Dd in zip(q.lr, q.dirs):
            pts.append(x[None, :] - math.exp(lr) * Dd); ns.append(Dd)
        Y = np.concatenate(pts); N = np.concatenate(ns); R = Fk(Y); Rn = np.sum(R * N, 1)
        e = Fk(x[None, :])[0] / 3 + (R - 3 * Rn[:, None] * N).sum(0) * q.dl / q.ndir
        worst = max(worst, float(np.linalg.norm(e - Fk(x[None, :])[0])))
    J["Q2"] = worst
    P(f"Q2 Kuzmin, no subtraction: max |d| = {worst:.2e} a0 (line 1e-2) -> {'PASS' if worst <= 1e-2 else 'FAIL'}")
    # Q3: cross-engine on MAS1's E0 best configuration
    D1 = json.load(open(os.path.join(HERE, "..", "MAS1_mass_arrangement_search", "mas1_d1.json")))
    cfg = D1["E0"]["cfg"]; mpos = np.array(cfg["pos"]); mm = np.array(cfg["m"]); meps = np.array(cfg["eps"])
    qc, qf = quads(mpos, 1.0, coarse=True), quads(mpos, 1.0)
    A3, x3 = peak_search(qc, qf, mpos, mm, meps, list(range(len(mpos))), P)
    Q3 = abs(A3 - D1["E0"]["A160"]); J["Q3"] = {"A_quad": A3, "A_fft160": D1["E0"]["A160"], "d": Q3, "at": list(map(float, x3))}
    P(f"Q3 MAS1 E0 best (6 masses): quadrature {A3:.4f} vs FFT n160 {D1['E0']['A160']:.4f}: |d| {Q3:.4f} (line 0.03) -> {'PASS' if Q3 <= 0.03 else 'FAIL'}")
    motifs = {
        "mas1best": (mpos, mm),
        "pair": (np.array([[0, 0, -.5], [0, 0, .5]]), np.array([1.0, 1.0])),
        "ring8": (np.stack([np.cos(2 * np.pi * np.arange(8) / 8), np.sin(2 * np.pi * np.arange(8) / 8), np.zeros(8)], 1), np.ones(8)),
    }
    J["B"] = {}; worstQ4 = 0.0
    JOB = sys.argv[sys.argv.index("--job") + 1] if "--job" in sys.argv else None
    for name, (mp_, mm_) in motifs.items():
        for lam in (0.1, 0.03):
            if JOB and JOB != f"{name}_{lam}": continue
            row = {}
            for D in (1, 2, 3):
                if D == 1 and lam == 0.03 and f"{name}_0.1" in J["B"]:
                    row[1] = J["B"][f"{name}_0.1"]["A"]["1"]; continue
                pos, m, eps, size = hierarchy(mp_, mm_, lam, D, s)
                deep = list(range(len(pos)))
                if len(pos) > 40:   # deepest copies: all members, screened coarse (criteria: around deepest members)
                    pass
                qc, qf = quads(pos, size, coarse=True), quads(pos, size)
                A, x = peak_search(qc, qf, pos, m, eps, deep, P)
                q2 = quads(pos, size, per_dec=40, ndir=8000)
                A2 = float(np.linalg.norm(q2.extra(x, pos, m, eps)))
                worstQ4 = max(worstQ4, abs(A2 - A))
                row[D] = A
                P(f"  {name:8s} lambda {lam:<5} D {D}: N {len(pos):4d}  A = {A:.4f}  (Q4 ladder {abs(A2 - A):.4f})  at {np.round(x, 4).tolist()}")
            A1, A2_, A3_ = row[1], row[2], row[3]
            if A2_ - A1 >= 0.10 and A3_ - A2_ >= 0.10: w = "GROWS PER LEVEL"
            elif A3_ - A1 <= 0.10: w = "SATURATES"
            else: w = "SLOW GROWTH"
            decades = 2 * math.log10(1 / lam)
            slope = (A3_ - A1) / decades
            P(f"  -> {name} lambda {lam}: {w}; A(1/2/3) = {A1:.4f} / {A2_:.4f} / {A3_:.4f}; slope {slope:+.4f} a0 per decade")
            J["B"][f"{name}_{lam}"] = {"A": {str(k): v for k, v in row.items()}, "word": w, "slope_per_decade": slope}
    J["Q4"] = worstQ4
    P(f"Q4 quadrature ladder (40/decade, 8000 dirs) worst |dA| = {worstQ4:.4f} (line 0.01) -> {'PASS' if worstQ4 <= 0.01 else 'FAIL'}")

def part_A(J):
    P("\n== Part A: more masses, one scale (MAS1 engine v2) ==")
    rng = np.random.default_rng(SEED); ext = mas1_d1.extra_field_v2
    J["A"] = {}
    for rule in ("s1e4", "slog"):
        for N in (2, 4, 8, 16, 32):
            draws = []
            for d in range(200):
                s = 1e4 if rule == "s1e4" else 10 ** rng.uniform(-2, 4)
                w = 10 ** rng.uniform(-2, 0, N); pos = []
                while len(pos) < N:
                    p = rng.uniform(-1, 1, 3)
                    if p @ p <= 1: pos.append(p)
                pos = np.array(pos); m = s * w / w.sum()
                draws.append((ext([tuple(p) for p in pos], m, [0.05] * N, None, 64, 4.0)[0], pos, m))
            draws.sort(key=lambda t: -t[0]); climbed = []
            for A, pos, m in draws[:5]:
                cur = (A, pos, m)
                for st in range(40):
                    p2 = cur[1] + rng.normal(0, 0.1, cur[1].shape); nr = np.linalg.norm(p2, axis=1); p2[nr > 1] /= nr[nr > 1][:, None]
                    m2 = cur[2] * 10 ** rng.normal(0, 0.15, cur[2].shape)
                    if rule == "s1e4": m2 = m2 / m2.sum() * 1e4
                    A2 = ext([tuple(p) for p in p2], m2, [0.05] * N, None, 64, 4.0)[0]
                    if A2 > cur[0]: cur = (A2, p2, m2)
                climbed.append(cur)
            A, pos, m = max(climbed, key=lambda t: t[0])
            lad = [ext([tuple(p) for p in pos], m, [0.05] * N, None, n, 4.0)[0] for n in (96, 128, 160)]
            ok = abs(lad[2] - lad[1]) <= 0.03
            J["A"][f"{rule}_N{N}"] = {"coarse": A, "ladder": lad, "Q5": abs(lad[2] - lad[1]), "s": float(m.sum()),
                                      "pos": pos.tolist(), "m": m.tolist()}
            P(f"  {rule:5s} N {N:2d}: coarse {A:.4f}; A(96/128/160) = {lad[0]:.4f} / {lad[1]:.4f} / {lad[2]:.4f}  Q5 {abs(lad[2]-lad[1]):.4f} {'PASS' if ok else 'FAIL -> NOT EVALUABLE'}  (s {m.sum():.3g})")
        a8, a32 = J["A"][f"{rule}_N8"], J["A"][f"{rule}_N32"]
        if a8["Q5"] <= 0.03 and a32["Q5"] <= 0.03:
            w = "SATURATES" if a32["ladder"][2] - a8["ladder"][2] <= 0.10 else "GROWS WITH N"
        else:
            w = "NOT EVALUABLE"
        J["A"][f"word_{rule}"] = w
        P(f"  -> Part A ({rule}): {w}  (A(32) - A(8) = {a32['ladder'][2] - a8['ladder'][2]:+.4f})")

def main():
    J = {"mutate": MUT}
    P(f"MAS2 {'MUTATE ' if MUT else ''}run, part {PART}")
    if MUT or "B" in PART: part_B(J)
    if MUT:
        json.dump(J, open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(out) + "\n")
        sys.exit(0 if J["Q1"] <= 1e-3 else 1)
    if "A" in PART: part_A(J)
    json.dump(J, open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    main()
