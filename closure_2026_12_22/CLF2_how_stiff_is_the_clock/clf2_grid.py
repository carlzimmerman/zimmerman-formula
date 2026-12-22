"""CLF2: the ceiling and the tail again by another method (Newton on a grid, no shooting). python3 -B clf2_grid.py. No data. Rules FROZEN_CRITERIA.md section 2 and control 2.
Unknown Xi at the nodes of a logarithmic grid; flux r^2 n(g) g through the faces. Inside R (clock standing): n = mu, div + mu_K^2 Xi = 4 pi G rho_b. Outside (no charge): n = 1 - mu, div - mu_K^2 Xi = 0. Units kpc and a0."""
import os, sys, math, numpy as np
from scipy.linalg import solve_banded
HERE = os.path.dirname(os.path.abspath(__file__)); A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); KPC = 3.0856776e19; GMS = 6.6743e-11 * 1.98892e30; R3 = lambda M: 52.7 * (M / 1e10) ** (1 / 3); L = []; BAD = 0
def P(s): print(s, flush=True); L.append(s)
def ck(ok, s):
    global BAD; P(("PASS " if ok else "FAIL ") + s); BAD += not ok
law = lambda n: n / 2 + np.sqrt(n * n / 4 + n); S = lambda g: g * g / (1 + np.abs(g)) * np.sign(g); dS = lambda g: np.abs(g) * (2 + np.abs(g)) / (1 + np.abs(g)) ** 2; Q = lambda g: g / (1 + np.abs(g)); dQ = lambda g: 1 / (1 + np.abs(g)) ** 2
def solve(GM, R, mk, kind, rmax, n=1500):
    """kind 'halo': the action holds the clock still inside R. kind 'tail': the charge is given, the law's own at mu_K = 0 inside R. Returns faces and the pull there."""
    r0 = 2e-3 * R; x = np.linspace(math.log(r0), math.log(rmax), n); j = int(np.argmin(np.abs(x - math.log(R)))); x += math.log(R) - x[j]; f = np.exp(x); c = np.sqrt(f[1:] * f[:-1]); m = len(c); V = (f[1:] ** 3 - f[:-1] ** 3) / 3; ins = c < R * (1 - 1e-12)      # faces f, cells c; the edge R is a face
    MT = lambda r: law(GM / r ** 2) * r * r - GM; q = np.where(ins, np.diff(MT(np.minimum(f, R))), 0) if kind == "tail" else np.zeros(m); sg = np.where(ins & (kind == "halo"), 1.0, -1.0) * mk * mk * V; d = np.diff(c); fi = f[1:-1]; std = (fi < R * (1 + 1e-12)) if kind == "halo" else np.zeros(m - 1, bool)
    F0 = GM if kind == "halo" else MT(f[0]); X = np.concatenate([[0], np.cumsum(np.where(fi <= R * 1.0001, law(GM / fi ** 2), law(GM / R ** 2) * (R / fi) ** 2) * d)]); X -= X[-1] + law(GM / R ** 2) * R * R / rmax; EDGE = kind == "halo"; je = np.where(np.isclose(fi, R))[0]
    # across the edge of a standing region the flux jumps: the charge sheet that makes grad Xi continuous (outside there is no charge) is the difference of the two fluxes, fi^2 (S - Q)
    ok = False; mk1 = mk
    for it in range(400):
        mk = mk1 * min(1.0, (it // 8 + 1) / 12); sg = np.where(ins & (kind == "halo"), 1.0, -1.0) * mk * mk * V
        g = np.diff(X) / d; Fl = fi ** 2 * np.where(std, S(g), Q(g)); D = fi ** 2 * np.where(std, dS(g), dQ(g)) / d + 1e-12; Fr = Fl.copy(); Dr = D.copy()
        if EDGE: Fr[je] = fi[je] ** 2 * Q(g[je]); Dr[je] = fi[je] ** 2 * dQ(g[je]) / d[je]
        # cell i: flux out (its outer face, read from inside) - flux in (its inner face, read from outside)
        out = np.append(Fl, np.nan); inn = np.insert(Fr, 0, F0); o = np.append(D, 0.0); i_ = np.insert(Dr, 0, 0.0); hN = (1 / f[-1] + mk) / (1 + 0) * 1.0; out[-1] = -f[-1] ** 2 * X[-1] * hN; o[-1] = 0; res = out - inn + sg * X - q
        ab = np.zeros((3, m)); ab[1] = -o - i_ + sg; ab[1, -1] += -f[-1] ** 2 * hN; ab[0, 1:] = o[:-1]; ab[2, :-1] = i_[1:]; dX = solve_banded((1, 1), ab, -res); st = min(1.0, 2.0 / max(np.abs(np.diff(dX) / d).max() / max(np.abs(g).max() * 0 + 1, 1), 1e-30)) if it < 30 else 1.0; X = X + st * dX
        if not np.isfinite(dX).all(): break
        if mk == mk1 and np.abs(dX).max() < 1e-11 * max(np.abs(X).max(), 1): ok = True; break
    return fi, np.diff(X) / d, ok
if __name__ == "__main__":
    import json; Z = json.load(open(HERE + "/clf2_ceiling.json"))["table"] if os.path.exists(HERE + "/clf2_ceiling.json") else {}
    for ft, a0 in A0.items():
        for M in (1e9, 1e10, 1e11):
            GM = GMS * M / a0 / KPC ** 2; R = R3(M); lw = law(GM / R ** 2)
            def dev(m, n=1500): r, g, it = solve(GM, R, m, "halo", R + 25 / max(m, 1e-3), n); assert it; return float(np.interp(R, r, g)) / lw - 1
            row = {}
            for t in (0.05, 0.10, 0.20):
                a, b = 1e-4, 0.02 * (1e10 / M) ** (1 / 3)
                for _ in range(16): c = 0.5 * (a + b); a, b = (c, b) if dev(c) < t else (a, c)
                row[t] = 0.5 * (a + b) * 1e3
            z = Z.get(f"{ft}_{M:.0e}"); z = {float(k): v for k, v in z.items()} if z else None; ck(abs(dev(1e-6)) < 2e-3 and (z is None or max(abs(row[t] / z[t] - 1) for t in row) < 0.02), f"{ft} M_b {M:.0e}: 5, 10, 20 per cent at mu_K = " + ", ".join(f"{row[t]:.2f}" for t in row) + " per Mpc; by shooting " + (", ".join(f"{z[t]:.2f}" for t in row) if z else "none") + f"; mu_K = 0 against the law {dev(1e-6):+.1e}; grid halved {dev(row[0.10]/1e3, 750):.4f}")
    for ft, a0 in A0.items():
        for M in (1e10, 1e11):
            GM = GMS * M / a0 / KPC ** 2; R = R3(M); Mt = law(GM / R ** 2) * R * R - GM; rs = R * np.array([1.0, 1.5, 2, 3, 5])
            for mk in (0.001, 1, 2, 4, 6.3, 10, 16, 25, 40):
                m = mk / 1e3; r, h, it = solve(GM, R, m, "tail", R + 25 / max(m, 1e-3)); cv = it; h = np.exp(np.interp(np.log(rs), np.log(r), np.log(np.maximum(h, 1e-300)))); lin = Mt * (1 + m * rs) * np.exp(-m * rs) / rs ** 2; dd = lin / h - 1
                (ck if M == 1e10 else lambda o, s: P("     " + s))(cv and np.abs(dd).max() < 0.10, f"{ft} M_b {M:.0e} mu_K {mk:g}: linear tail over the full equation less one, at 1, 1.5, 2, 3, 5 R_3: {dd.round(3) if cv else 'NOT CONVERGED'}")
    P("ALL PASS" if not BAD else f"{BAD} FAIL"); open(HERE + "/clf2_grid.out", "w").write("\n".join(L) + "\n"); sys.exit(BAD > 0)
