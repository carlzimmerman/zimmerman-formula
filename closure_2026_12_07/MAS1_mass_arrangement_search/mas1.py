#!/usr/bin/env python3
"""MAS1: largest extra acceleration any arrangement of ordinary mass makes under the UNSCREENED law (QUMOND,
nu = 1/2 + sqrt(1/4 + 1/y)). Criteria: MAS1_CRITERIA.md (frozen, 753e740f8a). Units G = a0 = R = 1.
--mutate: engine nu -> 1/2 + sqrt(1/4 + 2/y), K1 reference keeps the law's nu (K1 must FAIL).
kappa = 1/2 FITTED. Adopts nothing."""
import sys, json, math
import numpy as np

MUT = "--mutate" in sys.argv
TAG = "mas1_MUTATE" if MUT else "mas1"
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
GE1, GE1_INFO = 2.32e-10, 1.9e-10
SEED = 20261207
out_lines = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out_lines.append(s)

def f_law(y):   # |F|/a0 as a function of y = |g|/a0, the law's nu - 1 times y
    return np.sqrt(y * y / 4 + y) - y / 2
def f_engine(y):
    if MUT: return y * (np.sqrt(0.25 + 2.0 / np.maximum(y, 1e-300)) - 0.5)
    return f_law(y)

def Fvec(gx, gy, gz, f=f_engine):
    g = np.sqrt(gx * gx + gy * gy + gz * gz); g = np.maximum(g, 1e-300)
    k = f(g) / g
    return k * gx, k * gy, k * gz

def gN(X, Y, Z, pos, m, eps):
    gx = np.zeros_like(X); gy = np.zeros_like(X); gz = np.zeros_like(X)
    for (px, py, pz), mi, ei in zip(pos, m, eps):
        dx, dy, dz = X - px, Y - py, Z - pz
        r3 = (dx * dx + dy * dy + dz * dz + ei * ei) ** 1.5
        gx -= mi * dx / r3; gy -= mi * dy / r3; gz -= mi * dz / r3
    return gx, gy, gz

def project(Fx, Fy, Fz, h):
    """curl-free part of a field given on an n^3 grid, zero-padded x2, by FFT."""
    n = Fx.shape[0]; N = 2 * n; o = n // 2
    k = 2 * np.pi * np.fft.fftfreq(N, d=h)
    KX, KY, KZ = np.meshgrid(k, k, k, indexing="ij"); K2 = KX ** 2 + KY ** 2 + KZ ** 2; K2[0, 0, 0] = 1.0
    hats = []
    for F in (Fx, Fy, Fz):
        big = np.zeros((N, N, N)); big[o:o + n, o:o + n, o:o + n] = F; hats.append(np.fft.fftn(big))
    dot = (KX * hats[0] + KY * hats[1] + KZ * hats[2]) / K2
    res = []
    for KK in (KX, KY, KZ):
        r = np.real(np.fft.ifftn(KK * dot)); res.append(r[o:o + n, o:o + n, o:o + n])
    return res

def grid(n, L):
    x = (np.arange(n) - (n - 1) / 2) * (2 * L / n); h = x[1] - x[0]
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij"); return X, Y, Z, h

def plummer_F(X, Y, Z, c, M, eps, f=f_engine):
    dx, dy, dz = X - c[0], Y - c[1], Z - c[2]
    r2 = dx * dx + dy * dy + dz * dz
    g = M * np.sqrt(r2) / (r2 + eps * eps) ** 1.5
    k = -f(g) / np.maximum(g, 1e-300) * M / (r2 + eps * eps) ** 1.5
    return k * dx, k * dy, k * dz

def extra_field(pos, m, eps, ge, n, L, sub_center=None, Gc=1.0, a0=1.0):
    """returns (A, argmax point) and the extra field. ge: external field vector (a0 units) or None.
    Gc, a0: SI constants for K5 (default: units G = a0 = 1). The field is returned in a0 units."""
    X, Y, Z, h = grid(n, L)
    gx, gy, gz = gN(X, Y, Z, pos, Gc * np.asarray(m), eps)
    gx, gy, gz = gx / a0, gy / a0, gz / a0
    if ge is None:
        Fx, Fy, Fz = Fvec(gx, gy, gz)
        M = float(np.sum(m))
        c = sub_center if sub_center is not None else np.sum(np.array(pos) * np.array(m)[:, None], axis=0) / M
        epsc = float(max(eps))
        mx, my, mz = plummer_F(X, Y, Z, c, Gc * M / a0, epsc)
        px, py, pz = project(Fx - mx, Fy - my, Fz - mz, h)
        ex, ey, ez = px + mx, py + my, pz + mz
    else:
        Fx, Fy, Fz = Fvec(gx + ge[0], gy + ge[1], gz + ge[2])
        bx, by, bz = Fvec(np.array(ge[0]), np.array(ge[1]), np.array(ge[2]))
        ex, ey, ez = project(Fx - bx, Fy - by, Fz - bz, h)
    mag = np.sqrt(ex * ex + ey * ey + ez * ez)
    inner = (np.abs(X) <= L / 2) & (np.abs(Y) <= L / 2) & (np.abs(Z) <= L / 2)
    mm = np.where(inner, mag, -1); i = np.unravel_index(np.argmax(mm), mm.shape)
    return float(mm[i]), (float(X[i]), float(Y[i]), float(Z[i])), (X, Y, Z, ex, ey, ez)

# ---------------- shapes
def fib_sphere(k):
    i = np.arange(k) + 0.5; phi = np.arccos(1 - 2 * i / k); th = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], 1)
def family(name, s, axis):
    """unit-size shapes; axis 'z' (as built) or 'x' (rotated so the shape's axis lies along x)."""
    if name == "point": pos = np.zeros((1, 3)); w = np.array([1.0]); e = 0.05
    elif name == "pair": pos = np.array([[0, 0, -.5], [0, 0, .5]]); w = np.array([1., 1.]); e = 0.05
    elif name == "pair10": pos = np.array([[0, 0, -.5], [0, 0, .5]]); w = np.array([10., 1.]); e = 0.05
    elif name == "ring":
        t = 2 * np.pi * np.arange(64) / 64; pos = np.stack([np.cos(t), np.sin(t), 0 * t], 1); w = np.ones(64); e = 0.1
    elif name == "disc":
        k = 300; i = np.arange(k) + 0.5; r = np.sqrt(i / k); t = np.pi * (1 + 5 ** 0.5) * i
        pos = np.stack([r * np.cos(t), r * np.sin(t), 0 * r], 1); w = np.ones(k); e = 0.1
    elif name == "rod":
        zz = np.linspace(-1, 1, 41); pos = np.stack([0 * zz, 0 * zz, zz], 1); w = np.ones(41); e = 0.1
    elif name == "shell": pos = fib_sphere(200); w = np.ones(200); e = 0.1
    if axis == "x": pos = pos[:, [2, 1, 0]]
    m = s * w / w.sum()
    return [tuple(p) for p in pos], m, [e] * len(m)

FAMS = ["point", "pair", "pair10", "ring", "disc", "rod", "shell"]
SS = [1e-2, 1e-1, 1, 10, 1e2, 1e3, 1e4]

def run_case(label, ge, L, rng):
    rows = []; best = (-1, None)
    axes = ["z"] if ge is None else ["z", "x"]
    for fam in FAMS:
        for ax in axes:
            for s in SS:
                pos, m, e = family(fam, s, ax)
                A, at, _ = extra_field(pos, m, e, ge, 64, L)
                rows.append({"family": fam, "axis": ax, "s": s, "A": A, "at": at})
                if A > best[0]: best = (A, {"kind": "family", "family": fam, "axis": ax, "s": s, "pos": pos, "m": list(m), "eps": e})
    fam_best = max(rows, key=lambda r: r["A"])
    # free search
    draws = []
    for d in range(300):
        N = int(rng.choice([2, 3, 4, 6, 8])); s = 10 ** rng.uniform(-2, 4)
        w = 10 ** rng.uniform(-2, 0, N); pos = []
        while len(pos) < N:
            p = rng.uniform(-1, 1, 3)
            if p @ p <= 1: pos.append(p)
        cfg = (np.array(pos), s * w / w.sum())
        A, _, _ = extra_field([tuple(p) for p in cfg[0]], cfg[1], [0.05] * N, ge, 64, L)
        draws.append((A, cfg))
    draws.sort(key=lambda t: -t[0])
    climbed = []
    for A, (pos, m) in draws[:5]:
        cur = (A, pos.copy(), m.copy())
        for step in range(60):
            p2 = cur[1] + rng.normal(0, 0.1, cur[1].shape)
            nrm = np.linalg.norm(p2, axis=1); p2[nrm > 1] /= nrm[nrm > 1][:, None]
            m2 = cur[2] * 10 ** rng.normal(0, 0.15, cur[2].shape)
            A2, _, _ = extra_field([tuple(p) for p in p2], m2, [0.05] * len(m2), ge, 64, L)
            if A2 > cur[0]: cur = (A2, p2, m2)
        climbed.append(cur)
    free_best = max(climbed, key=lambda t: t[0])
    if free_best[0] > best[0]:
        best = (free_best[0], {"kind": "free", "N": len(free_best[2]), "s": float(free_best[2].sum()),
                               "pos": [tuple(p) for p in free_best[1]], "m": list(free_best[2]), "eps": [0.05] * len(free_best[2])})
    cfg = best[1]
    eps = cfg["eps"] if isinstance(cfg["eps"], list) else [cfg["eps"]] * len(cfg["m"])
    A128, at128, _ = extra_field(cfg["pos"], np.array(cfg["m"]), eps, ge, 128, L)
    A96, _, _ = extra_field(cfg["pos"], np.array(cfg["m"]), eps, ge, 96, L)
    res = {"case": label, "family_rows": rows, "family_best": fam_best, "free_best_coarse": free_best[0],
           "free_draw_top": draws[0][0], "best_kind": cfg["kind"], "best_desc": {k: v for k, v in cfg.items() if k not in ("pos", "m", "eps")},
           "A_max_fine": A128, "at_fine": at128, "A_96": A96, "K3": abs(A128 - A96)}
    if ge is not None:
        A8, _, _ = extra_field(cfg["pos"], np.array(cfg["m"]), eps, ge, 128, 8.0)
        res["A_L8"] = A8; res["K4"] = abs(A8 - A128)
    res["_cfg"] = cfg
    return res

def main():
    rng = np.random.default_rng(SEED)
    J = {"mutate": MUT}
    P(f"MAS1 {'MUTATE ' if MUT else ''}run; units G = a0 = R = 1; nu = 1/2 + sqrt(1/4 + {'2' if MUT else '1'}/y)")
    # K1 off-centre point mass, monopole subtracted at the box centre
    X, Y, Z, h = grid(64, 4.0)
    c = (0.4, -0.3, 0.2); s = 100.0
    _, _, (X, Y, Z, ex, ey, ez) = extra_field([c], np.array([s]), [0.05], None, 64, 4.0, sub_center=np.zeros(3))
    rx, ry, rz = plummer_F(X, Y, Z, c, s, 0.05, f=f_law)
    r = np.sqrt((X - c[0]) ** 2 + (Y - c[1]) ** 2 + (Z - c[2]) ** 2)
    sel = (r > 0.05) & (r < 1.5)
    K1 = float(np.max(np.sqrt((ex - rx) ** 2 + (ey - ry) ** 2 + (ez - rz) ** 2)[sel]))
    P(f"K1 off-centre point mass: max |d| = {K1:.5f} a0 (line 0.02) -> {'PASS' if K1 <= 0.02 else 'FAIL'}")
    J["K1"] = K1
    # K2 Kuzmin: field of mass s at (0,0,-a) for z>0 and (0,0,+a) for z<0; the source is a surface density on z=0.
    a = 0.5; X, Y, Z, h = grid(128, 4.0)
    zs = np.where(Z >= 0, Z + a, Z - a); rr = np.sqrt(X ** 2 + Y ** 2 + zs ** 2)
    gx = -s * X / rr ** 3; gy = -s * Y / rr ** 3; gz = -s * zs / rr ** 3
    Fx, Fy, Fz = Fvec(gx, gy, gz)
    mx, my, mz = plummer_F(X, Y, Z, (0, 0, 0), s, a)  # any curl-free subtraction; Plummer with eps = a
    px, py, pz = project(Fx - mx, Fy - my, Fz - mz, h)
    ex, ey, ez = px + mx, py + my, pz + mz
    Rx, Ry, Rz = Fvec(gx, gy, gz, f=f_law)
    sel = (np.abs(Z) >= 0.3) & (np.abs(X) <= 2) & (np.abs(Y) <= 2) & (np.abs(Z) <= 2)
    K2 = float(np.max(np.sqrt((ex - Rx) ** 2 + (ey - Ry) ** 2 + (ez - Rz) ** 2)[sel]))
    P(f"K2 Kuzmin disc: max |d| off the plane = {K2:.5f} a0 (line 0.03) -> {'PASS' if K2 <= 0.03 else 'FAIL'}")
    J["K2"] = K2
    if MUT:
        json.dump(J, open(f"{TAG}.json", "w"), indent=1); open(f"{TAG}.out", "w").write("\n".join(out_lines) + "\n")
        sys.exit(0 if K1 <= 0.02 else 1)
    # pointwise bound check
    yy = np.logspace(-6, 8, 2001); fb = f_law(yy)
    P(f"pointwise bound: max f(y) on 1e-6..1e8 = {fb.max():.9f} (< 1), monotone: {bool(np.all(np.diff(fb) > 0))}")
    # E0 (identical in a0 units on both footings)
    P("\n== E0 isolated ==")
    e0 = run_case("E0", None, 4.0, rng)
    J["E0"] = {k: v for k, v in e0.items() if k != "_cfg"}
    # K5: footing equivalence (compute the best E0 config in SI on each footing and compare A)
    cfg = e0["_cfg"]; eps = cfg["eps"] if isinstance(cfg["eps"], list) else [cfg["eps"]] * len(cfg["m"])
    A_si = {}; GSI = 6.674e-11; RSI = 3.0857e19  # R = 1 kpc
    for ft, a0 in A0.items():
        Msi = np.array(cfg["m"]) * a0 * RSI ** 2 / GSI   # same s on each footing
        A_si[ft] = extra_field([tuple(np.array(p) * RSI) for p in cfg["pos"]], Msi, [e * RSI for e in eps], None, 64, 4.0 * RSI, Gc=GSI, a0=a0)[0]
    K5 = max(abs(A_si["canonical"] - A_si["alt"]), abs(A_si["canonical"] - extra_field(cfg["pos"], np.array(cfg["m"]), eps, None, 64, 4.0)[0])); J["K5"] = K5
    for fb_ in e0["family_rows"]:
        pass
    by_fam = {}
    for rrow in e0["family_rows"]:
        by_fam.setdefault(rrow["family"], []).append(rrow["A"])
    for k, v in by_fam.items():
        P(f"  {k:7s} A over s {SS}: " + " ".join(f"{x:.3f}" for x in v))
    P(f"  free search: best random draw {e0['free_draw_top']:.3f}, after hill-climb {e0['free_best_coarse']:.3f}")
    P(f"  A_max (fine 128^3) = {e0['A_max_fine']:.4f} from {e0['best_kind']} {e0['best_desc']} at {tuple(round(x,3) for x in e0['at_fine'])}")
    P(f"  K3 ladder |A128 - A96| = {e0['K3']:.4f} (line 0.03) -> {'PASS' if e0['K3'] <= 0.03 else 'FAIL'};  K5 footing diff {K5:.1e}")
    # E1 per footing
    for ft, a0 in A0.items():
        for gev, lab in ((GE1, "E1"), (GE1_INFO, "E1info")):
            ge = (gev / a0, 0.0, 0.0)
            P(f"\n== {lab} {ft}: g_e = {gev:.3g} m/s^2 = {ge[0]:.4f} a0;  F(g_e) = {f_law(ge[0]):.4f} a0 ==")
            r1 = run_case(f"{lab}_{ft}", ge, 6.0, rng)
            J[f"{lab}_{ft}"] = {k: v for k, v in r1.items() if k != "_cfg"}
            by_fam = {}
            for rrow in r1["family_rows"]:
                by_fam.setdefault(f"{rrow['family']}/{rrow['axis']}", []).append(rrow["A"])
            for k, v in by_fam.items():
                P(f"  {k:9s} " + " ".join(f"{x:.3f}" for x in v))
            P(f"  free search: best draw {r1['free_draw_top']:.3f}, climbed {r1['free_best_coarse']:.3f}")
            P(f"  A_max (fine) = {r1['A_max_fine']:.4f} from {r1['best_kind']} {r1['best_desc']}")
            P(f"  K3 {r1['K3']:.4f} -> {'PASS' if r1['K3'] <= 0.03 else 'FAIL'};  K4 box L8 vs L6 {r1['K4']:.4f} -> {'PASS' if r1['K4'] <= 0.03 else 'FAIL'}")
    # words
    P("\n== WORDS ==")
    def word(A): return "CAPPED AT ORDER a0" if A <= 2 else ("SHAPE-AMPLIFIED, MODEST" if A <= 10 else "SHAPE-AMPLIFIED, LARGE")
    for ft, a0 in A0.items():
        for key in ("E0", f"E1_{ft}"):
            r1 = J[key]; ok = K1 <= 0.02 and K2 <= 0.03 and r1["K3"] <= 0.03 and r1.get("K4", 0) <= 0.03 and K5 <= 1e-12
            w = word(r1["A_max_fine"]) if ok else "GRADER FAILED"
            P(f"  {ft:9s} {key[:2]}: {w}  A_max {r1['A_max_fine']:.3f} a0 = {r1['A_max_fine'] * a0:.3e} m/s^2  ({r1['best_kind']} {r1['best_desc']})")
            J.setdefault("words", {})[f"{ft}_{key[:2]}"] = w
    json.dump(J, open(f"{TAG}.json", "w"), indent=1, default=float)
    open(f"{TAG}.out", "w").write("\n".join(out_lines) + "\n")

if __name__ == "__main__":
    main()
