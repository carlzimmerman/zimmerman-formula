#!/usr/bin/env python3
"""BL2D3 C1: own frozen-coefficient (von Neumann) symbol of BL2D1's stencil (FROZEN_CRITERIA.md section 3).

Toy sector: planar labels (x radial, y = r alpha), identity background map, background h with gradient G along x,
c^2 = Pi h'. BL2D1's stencil (bl2d1.py:109-126, read for its stencil only): cell volume from the quad's nodes,
nodal gradient = two-cell average of one-cell differences, Jacobian by centred two-cell node differences,
acc = -J^-T grad_label h. Linearised by hand: delta acc = (delta J)^T grad h - grad_nodal(delta h),
delta h = -c^2 delta A / A, giving the 2 x 2 symbol
  M = -c^2 conj(D) D^T + G [[i sin(tx)/dx, 0], [i sin(ty)/dy, 0]],
  D = ((e^{i tx} - 1)(1 + e^{i ty}) / (2 dx), (e^{i ty} - 1)(1 + e^{i tx}) / (2 dy)).
S1: the toy acc coded on a mesh (isothermal h = c0^2 ln Pi, so coefficients are exactly constant) and
finite-differenced. S2: BL2D1's own Sim.acc (imported read-only) at t = 0, around alpha = pi / 2.
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json, importlib.util
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
import eos

out = {}


def symbol(tx, ty, dx, dy, c2, G):
    ex, ey = np.exp(1j * tx), np.exp(1j * ty)
    D = np.array([(ex - 1) * (1 + ey) / (2 * dx), (ey - 1) * (1 + ex) / (2 * dy)])
    M = -c2 * np.outer(D.conj(), D)
    M[0, 0] += G * 1j * np.sin(tx) / dx
    M[1, 0] += G * 1j * np.sin(ty) / dy
    return M


def growth(M, nu=0.0, L=0.0):
    mu = np.linalg.eigvals(M)
    s = 0.5 * (nu * L + np.sqrt((nu * L) ** 2 + 4 * mu + 0j))
    s2 = 0.5 * (nu * L - np.sqrt((nu * L) ** 2 + 4 * mu + 0j))
    return float(max(s.real.max(), s2.real.max()))


# ---------------------------------------------------------------- S1: toy acc on a mesh
def toy_acc(X, Y, m, c0sq, dx, dy):
    """planar BL2D1 stencil, periodic in y (axis 1), x open; returns acc at interior x nodes."""
    Xp = np.concatenate([X, X[:, :1]], axis=1); Yp = np.concatenate([Y, Y[:, :1] + Y.shape[1] * dy], axis=1)
    # quad area (i,j)->(i+1,j)->(i+1,j+1)->(i,j+1), shoelace
    P = [(Xp[:-1, :-1], Yp[:-1, :-1]), (Xp[1:, :-1], Yp[1:, :-1]), (Xp[1:, 1:], Yp[1:, 1:]), (Xp[:-1, 1:], Yp[:-1, 1:])]
    A = 0.0
    for k in range(4):
        (x1, y1), (x2, y2) = P[k], P[(k + 1) % 4]
        A = A + 0.5 * (x1 * y2 - x2 * y1)
    h = c0sq * np.log(m / A)
    hp = np.concatenate([h[:, -1:], h], axis=1)  # cell j-1 for node j (periodic)
    ha = 0.5 * ((hp[1:, :-1] - hp[:-1, :-1]) + (hp[1:, 1:] - hp[:-1, 1:])) / dx
    hb = 0.5 * ((hp[:-1, 1:] - hp[:-1, :-1]) + (hp[1:, 1:] - hp[1:, :-1])) / dy
    Xa = (X[2:] - X[:-2]) / (2 * dx); Ya = (Y[2:] - Y[:-2]) / (2 * dx)
    Xg = np.concatenate([X[:, -1:], X, X[:, :1]], axis=1)
    Yg = np.concatenate([Y[:, -1:] - Y.shape[1] * dy, Y, Y[:, :1] + Y.shape[1] * dy], axis=1)
    Xb = (Xg[1:-1, 2:] - Xg[1:-1, :-2]) / (2 * dy); Yb = (Yg[1:-1, 2:] - Yg[1:-1, :-2]) / (2 * dy)
    det = Xa * Yb - Xb * Ya
    return np.stack([-(Yb * ha - Ya * hb) / det, -(-Xb * ha + Xa * hb) / det])


def s1():
    nx, ny, dx, dy, c0sq, G = 40, 32, 0.01, 0.013, 0.7, 3.0
    X, Y = np.meshgrid(np.arange(nx) * dx, np.arange(ny) * dy, indexing="ij")
    xc = (np.arange(nx - 1) + 0.5) * dx
    m = np.exp(G * xc / c0sq)[:, None] * dx * dy * np.ones((1, ny))
    rng = np.random.default_rng(7); worst = 0.0
    I = np.arange(nx)[:, None]; J = np.arange(ny)[None, :]
    a0 = toy_acc(X, Y, m, c0sq, dx, dy)
    for _ in range(20):
        tx = rng.uniform(0.05, np.pi); ty = 2 * np.pi * rng.integers(1, ny) / ny  # periodic in y
        Ms = symbol(tx, ty, dx, dy, c0sq, G)
        for comp in (0, 1):
            e = 1e-6
            mode = np.exp(1j * (tx * I + ty * J))
            res = []
            for part in (np.real, np.imag):  # central difference
                dX = np.zeros((2, nx, ny)); dX[comp] = part(mode)
                res.append((toy_acc(X + e * dX[0], Y + e * dX[1], m, c0sq, dx, dy)
                            - toy_acc(X - e * dX[0], Y - e * dX[1], m, c0sq, dx, dy)) / (2 * e))
            resp = res[0] + 1j * res[1]       # response to the complex mode, interior nodes
            pred = Ms[:, comp][:, None, None] * mode[None, 1:-1, :]
            err = np.max(np.abs(resp[:, 2:-2] - pred[:, 2:-2])) / np.max(np.abs(pred[:, 2:-2]))
            worst = max(worst, err)
    return worst


# ---------------------------------------------------------------- S2: BL2D1's own operator
def s2():
    spec = importlib.util.spec_from_file_location("bl2d1_ro", os.path.join(
        ROOT, "closure_2026_12_04", "BL2D1_blend_nonspherical_switch_crossing", "bl2d1.py"))
    B = importlib.util.module_from_spec(spec); spec.loader.exec_module(B)
    res = {}
    for row in ("m6", "form_b0.8"):
        S = B.Sim(row, "sph", 800, B.DOM_D)
        X0 = S.X.copy(); a0 = S.acc(X0)
        Ni, Nj = X0.shape[1], X0.shape[2]
        jm = Nj // 2  # alpha = pi / 2
        al = S.al; er = np.stack([np.sin(al), np.cos(al)])  # e_r per ray (R, Z)
        I = np.arange(Ni)[:, None]; Jj = np.arange(Nj)[None, :]
        nodes = [i for i in range(2, Ni - 2) if 1.1 <= S.an[i] <= 1.4][::6][:5]
        kind, b = B.ROWS[row]; E = eos.EOS(kind, b)
        worst = {}
        for ty_name, sgn in (("pi", (-1.0) ** Jj), ("0", np.ones((1, Nj)))):
            for tx in (np.pi / 2, 2 * np.pi / 5):
                f = np.cos(tx * I) * sgn
                e = 1e-6
                dX = e * f[None] * er[:, None, :]
                dX[0, :, 0] = dX[0, :, -1] = 0.0
                da_ = (S.acc(X0 + dX) - S.acc(X0 - dX)) / (2 * e)
                rad = da_[0] * er[0][None, :] + da_[1] * er[1][None, :]
                errs = []
                for i in nodes:
                    G = -(a0[0, i, jm] * er[0, jm] + a0[1, i, jm] * er[1, jm])  # background nodal grad h
                    dx = S.da
                    Pc = 0.5 * (S.m[i - 1, jm] / S.vol0[i - 1, jm] + S.m[i, jm] / S.vol0[i, jm])
                    c2 = float(Pc * (5 * Pc ** 4 if kind == "m6" else eos.fpp(Pc / b)))
                    pred_G = -G * np.sin(tx) * np.sin(tx * i) / dx
                    pred_c = -4 * c2 * np.sin(tx / 2) ** 2 / dx ** 2 * np.cos(tx * i) if ty_name == "0" else 0.0
                    pred = (pred_G + pred_c) * sgn[0, jm]
                    scale = max(abs(G) / dx, (4 * c2 / dx ** 2 if ty_name == "0" else 0.0))
                    errs.append(abs(rad[i, jm] - pred) / scale)
                worst[f"ty={ty_name},tx={tx:.3f}"] = float(max(errs))
        res[row] = worst
    return res


if __name__ == "__main__":
    w1 = s1()
    print(f"S1 toy algebra: max relative |finite-difference response - symbol| over 20 random modes = {w1:.2e}")
    out["S1"] = w1; okS1 = w1 <= 1e-6
    w2 = s2()
    okS2 = all(v <= 0.05 for r in w2.values() for v in r.values())
    for r, d in w2.items():
        print(f"S2 BL2D1 Sim.acc, {r}, N 800, alpha = pi/2, 5 nodes in 1.1 <= a <= 1.4: worst |radial response - "
              f"toy prediction| / scale:", {k: f"{v:.3g}" for k, v in d.items()})
    out["S2"] = w2
    print(f"S1 {'PASS' if okS1 else 'FAIL'} (frozen 1e-6); S2 {'PASS' if okS2 else 'FAIL'} (5 %)")
    if len(sys.argv) > 1 and sys.argv[1] == "checks":
        json.dump(out, open(os.path.join(HERE, "c1_checks.json"), "w"), indent=1); sys.exit(0)

    # ladders
    def coeffs(row):
        a = 1.2; P = np.tanh(2.5 * (a - 1)) + 0.1 * np.sin(2 * (a - 1))
        dP = 2.5 / np.cosh(2.5 * (a - 1)) ** 2 + 0.2 * np.cos(2 * (a - 1))
        if row == "m6": h1, hh = 5 * P ** 4, lambda p: p ** 5
        else:
            b = 0.8; h1 = float(eos.fpp(P / b))
            from scipy.integrate import quad
            hh = lambda p: b * quad(lambda q: float(eos.fpp(q)), 0, p / b)[0]
        c2 = P * h1
        Gs = h1 * dP
        P5 = 0.5; c2s = P5 * (5 * P5 ** 4 if row == "m6" else float(eos.fpp(P5 / 0.8)))
        return dict(c2=c2, G=Gs, dh=hh(0.5), c2_shock=c2s)

    TX = np.linspace(1e-3, np.pi, 257); TY = np.linspace(1e-3, np.pi, 257)
    TY_PI = [np.pi]

    def maxgrowth(dx, dy, c2, G, tys, Cs=0.0, r=1.2):
        best = -np.inf
        nu = min(Cs * np.sqrt(abs(G) / dx), 6.0 / dx) if Cs else 0.0
        for ty in tys:
            L = -4 * np.sin(ty / 2) ** 2
            for tx in TX:
                best = max(best, growth(symbol(tx, ty, dx, dy, c2, G), nu, L))
        return best

    LAD = {"L-co": [(800, 32), (1600, 64), (3200, 128), (6400, 256)],
           "L-alpha": [(1600, 32), (1600, 64), (1600, 128), (1600, 256)],
           "L-r": [(800, 64), (1600, 64), (3200, 64), (6400, 64)]}
    out["ladders"] = {}
    for row in ("m6", "form_b0.8"):
        cf = coeffs(row)
        for gname in ("G1", "G2"):
            for lname, rungs in LAD.items():
                g_pi, g_pi_stab, g_all, g_all_stab, inv_da = [], [], [], [], []
                for N, Nth in rungs:
                    dx = 3.0 / N; dy = 1.2 * np.pi / Nth
                    G = cf["G"] if gname == "G1" else cf["dh"] / (2 * dx)
                    c2 = cf["c2"] if gname == "G1" else cf["c2_shock"]
                    g_pi.append(maxgrowth(dx, dy, c2, G, TY_PI)); g_pi_stab.append(maxgrowth(dx, dy, c2, G, TY_PI, 16.0))
                    g_all.append(maxgrowth(dx, dy, c2, G, TY[::8])); g_all_stab.append(maxgrowth(dx, dy, c2, G, TY[::8], 16.0))
                    inv_da.append(Nth / np.pi)
                inv_dr = [N / 3.0 for N, _ in rungs]
                sl_a = float(np.polyfit(np.log(inv_da), np.log(np.maximum(g_pi, 1e-300)), 1)[0]) if len(set(inv_da)) > 1 else None
                sl_r = float(np.polyfit(np.log(inv_dr), np.log(np.maximum(g_pi, 1e-300)), 1)[0]) if len(set(inv_dr)) > 1 else None
                key = f"{row}|{gname}|{lname}"
                out["ladders"][key] = dict(g_pi=g_pi, g_pi_stab=g_pi_stab, g_all=g_all, g_all_stab=g_all_stab,
                                           slope_vs_inv_dalpha=sl_a, slope_vs_inv_dr=sl_r, coeffs=cf)
                print(f"{key}: theta_y = pi growth {[f'{x:.4g}' for x in g_pi]}; with stabiliser C_s 16 "
                      f"{[f'{x:.3g}' for x in g_pi_stab]}; slope vs 1/dalpha {sl_a if sl_a is None else round(sl_a, 3)}, "
                      f"vs 1/dr {sl_r if sl_r is None else round(sl_r, 3)}; all-theta max {[f'{x:.4g}' for x in g_all]} "
                      f"(stabilised {[f'{x:.4g}' for x in g_all_stab]})", flush=True)
    # (a) acoustic restoring at theta_y = pi: D_x vanishes identically
    out["Dx_at_ty_pi"] = float(abs((np.exp(1j * 0.7) - 1) * (1 + np.exp(1j * np.pi))))
    out["stab_symbol_at_ty0"] = float(-4 * np.sin(0.0) ** 2)
    # words input
    lad = out["ladders"]
    grow_pi = all(min(v["g_pi"]) > 0 for v in lad.values())
    slope_alpha = {k: v["slope_vs_inv_dalpha"] for k, v in lad.items() if k.endswith("L-alpha")}
    slope_co = {k: v["slope_vs_inv_dalpha"] for k, v in lad.items() if k.endswith("L-co")}
    stab10 = all(s <= g / 10 for v in lad.values() for g, s in zip(v["g_pi"], v["g_pi_stab"]))
    out["words_input"] = dict(S1=bool(okS1), S2=bool(okS2), grows_ty_pi=bool(grow_pi), slope_L_alpha=slope_alpha,
                              slope_L_co=slope_co, stab_falls_10x=bool(stab10), stab_zero_ty0=out["stab_symbol_at_ty0"] == 0.0)
    print("words input:", json.dumps(out["words_input"]))
    json.dump(out, open(os.path.join(HERE, "c1_toy.json"), "w"), indent=1)
