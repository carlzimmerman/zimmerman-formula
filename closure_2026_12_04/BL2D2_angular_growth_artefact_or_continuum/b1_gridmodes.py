#!/usr/bin/env python3
"""BL2D2 route B(i) (FROZEN_CRITERIA.md section 3): growth of NON-SPHERICAL perturbations under BL2D1's own
discretised operator (bl2d2.py's Sim; C_s = 0 is exactly bl2d1.py's acc), frozen about the spherical state of BL3's
1-D scheme at t_f = T_half + f (T0_BL3 - T_half), labels [0.8, 1.4]; with and without the stabiliser.
The spherical (ring-uniform radial) subspace is invariant under the scheme, so it is projected out each step and the
growth measured is that of the non-spherical modes (the quotient operator).
  python3 -I -B b1_gridmodes.py state ROW N F CS     -> one line in b1_parts.jsonl (skips if present)
  python3 -I -B b1_gridmodes.py inactive              -> b2_inactive.out (stabiliser on spherical data, C_s = 16)
  python3 -I -B b1_gridmodes.py report                -> b1_report.out
Each state run is under about 2 minutes and is its own checkpoint (a rerun skips finished states).
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import json, os, sys, time, importlib.util
sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + ".py"))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


B = load("bl2d2"); A = load("a2_per_l")
NTH = {800: 32, 1600: 64, 3200: 128}
DOMW = (0.8, 1.4)


def background(row, N, tf):
    """BL3's 1-D scheme (bl3.py:73-78, same stepping) to the first step end >= tf; returns X(an), V(an), t."""
    hp, _ = A.hfuns(row)
    an = np.linspace(0.25, 3.25, N + 1); am = 0.5 * (an[1:] + an[:-1]); da = an[1] - an[0]
    area0 = (an[1:] ** 3 - an[:-1] ** 3) / 3; m = A.Pi0f(am) * area0; on = m > 0
    X = an.copy(); V = A.v0f(an)

    def acc(X):
        area = (X[1:] ** 3 - X[:-1] ** 3) / 3
        Pc = np.where(on, m / np.where(area > 0, area, np.inf), 0.0)
        h = np.where(on, hp(np.maximum(Pc, 0.0)), 0.0)
        a_ = np.zeros_like(X); a_[1:-1] = -(h[1:] - h[:-1]) / (0.5 * (X[2:] - X[:-2])); return a_
    dt = 0.1 * da; nmeas = int(round(0.01 / dt)); dt_m = 0.01 / nmeas; t, step = 0.0, 0
    while t < tf - 1e-12:
        hs = dt_m if step < nmeas else dt
        k1x, k1v = V, acc(X); k2x, k2v = V + 0.5 * hs * k1v, acc(X + 0.5 * hs * k1x)
        k3x, k3v = V + 0.5 * hs * k2v, acc(X + 0.5 * hs * k2x); k4x, k4v = V + hs * k3v, acc(X + hs * k3x)
        X = X + hs / 6 * (k1x + 2 * k2x + 2 * k3x + k4x); V = V + hs / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        t += hs; step += 1
    return an, X, V, t


def sim_at(row, N, tf, Cs):
    an_full, X1, V1, t = background(row, N, tf)
    S = B.Sim(row, "sph", N, DOMW, Cs)
    sel = (an_full >= DOMW[0] - 1e-9) & (an_full <= DOMW[1] + 1e-9)
    r = X1[sel][:, None]; u = V1[sel][:, None]; al = S.al[None, :]
    S.X = np.stack([r * np.sin(al), r * np.cos(al)]); S.X[0, :, 0] = S.X[0, :, -1] = 0.0
    S.V = np.stack([u * np.sin(al), u * np.cos(al)]); S.V[0, :, 0] = S.V[0, :, -1] = 0.0
    return S, t


def tfs(row, N):
    Th, T0 = A.bl3_events()[(A.BL3NAME[row], N)]
    return Th, T0


def project_out_spherical(Z, eR, eZ):
    """remove the ring-uniform radial component (the invariant spherical subspace) from a nodal vector field."""
    zr = Z[0] * eR + Z[1] * eZ
    mean = zr.mean(axis=1, keepdims=True)
    return Z - np.stack([mean * eR, mean * eZ])


def run_state(row, N, f, Cs):
    Th, T0 = tfs(row, N); tf = Th + f * (T0 - Th)
    S, t = sim_at(row, N, tf, Cs)
    Xb, Vb = S.X.copy(), S.V.copy(); g0 = S.acc_total(Xb, Vb)
    R, Z = Xb; rn = np.hypot(R, Z); eR, eZ = R / rn, Z / rn
    dt = S.dt; e = 1e-8
    rng = np.random.default_rng(2024)
    xi = rng.standard_normal(Xb.shape); xi[:, [0, -1], :] = 0.0; xi[0, :, 0] = xi[0, :, -1] = 0.0
    eta = np.zeros_like(xi)
    xi = project_out_spherical(xi, eR, eZ)

    def G(x, y):
        return (S.acc_total(Xb + e * x, Vb + e * y) - g0) / e

    def nrm(x, y):
        return max(np.abs(x).max(), np.abs(y).max() * dt * 10)
    n0 = nrm(xi, eta); xi /= n0; eta /= n0
    nsteps = int(min(3000, np.ceil(0.15 / dt))); logs = [0.0]; tt = [0.0]
    for k in range(nsteps):
        k1x, k1v = eta, G(xi, eta)
        k2x = eta + 0.5 * dt * k1v; k2v = G(xi + 0.5 * dt * k1x, k2x)
        k3x = eta + 0.5 * dt * k2v; k3v = G(xi + 0.5 * dt * k2x, k3x)
        k4x = eta + dt * k3v; k4v = G(xi + dt * k3x, k4x)
        xi = xi + dt / 6 * (k1x + 2 * k2x + 2 * k3x + k4x); eta = eta + dt / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        xi = project_out_spherical(xi, eR, eZ); eta = project_out_spherical(eta, eR, eZ)
        nn = nrm(xi, eta); xi /= nn; eta /= nn; logs.append(logs[-1] + np.log(nn)); tt.append(tt[-1] + dt)
    tt, logs = np.array(tt), np.array(logs); k0 = 2 * len(tt) // 3
    sigma = float(np.polyfit(tt[k0:], logs[k0:], 1)[0])
    sigma_mid = float(np.polyfit(tt[len(tt) // 3:k0], logs[len(tt) // 3:k0], 1)[0])
    xr = xi[0] * eR + xi[1] * eZ; xt = xi[0] * eZ - xi[1] * eR
    amp = np.hypot(xr, xt); i, j = np.unravel_index(np.argmax(amp), amp.shape)
    comp = xr if np.abs(xr).max() >= np.abs(xt).max() else xt
    spec_a = np.abs(np.fft.rfft(comp[i] - comp[i].mean())); ka = int(np.argmax(spec_a[1:]) + 1)
    spec_r = np.abs(np.fft.rfft(comp[:, j] - comp[:, j].mean())); kr = int(np.argmax(spec_r[1:]) + 1)
    rec = dict(row=row, N=N, Nth=NTH[N], f=f, Cs=Cs, t_f=t, sigma=sigma, sigma_mid=sigma_mid,
               dominant_component="radial" if comp is xr else "tangential",
               ang_period_cells=float(comp.shape[1] / ka), rad_period_cells=float(comp.shape[0] / kr),
               at_a=float(S.an[i]), at_alpha_cell=int(j), dalpha=float(S.dal), steps=nsteps)
    return rec


def done(path):
    D = set()
    if os.path.exists(path):
        for ln in open(path):
            o = json.loads(ln); D.add((o["row"], o["N"], o["f"], o["Cs"]))
    return D


def inactive():
    out = []
    worst = 0.0
    for row in ("form_b0.8", "form_b0.4", "m6"):
        for N in (800, 1600, 3200):
            S0 = B.Sim(row, "sph", N, B.DOM_E, 16.0); a0 = S0.acc(S0.X); s0 = S0.stab(S0.X, S0.V, a0)
            rat = float(np.abs(s0).max() / max(np.abs(a0).max(), 1e-300))
            out.append(f"{row:10s} N {N:5d} t = 0 (sph initial data)  max|a_stab| {np.abs(s0).max():.3e}  max|acc| {np.abs(a0).max():.3e}  ratio {rat:.2e}")
            worst = max(worst, rat)
            Th, T0 = tfs(row, N)
            for f in (0.25, 0.5, 0.75):
                S, t = sim_at(row, N, Th + f * (T0 - Th), 16.0); a = S.acc(S.X); st = S.stab(S.X, S.V, a)
                rat = float(np.abs(st).max() / np.abs(a).max()); worst = max(worst, rat)
                out.append(f"{row:10s} N {N:5d} t = {t:.4f} (f {f})            max|a_stab| {np.abs(st).max():.3e}  max|acc| {np.abs(a).max():.3e}  ratio {rat:.2e}")
    for g in ("l1", "l2"):
        S0 = B.Sim("form_b0.8", g, 3200, B.DOM_E, 16.0); a0 = S0.acc(S0.X); s0 = S0.stab(S0.X, S0.V, a0)
        out.append(f"form_b0.8  {g} N 3200 t = 0: max|a_stab| {np.abs(s0).max():.3e} (initial velocity radial, label-only magnitude)")
    out.insert(0, f"B2 inactive on spherical data (C_s = 16): worst ratio {worst:.2e}  -> {'PASS' if worst <= 1e-12 else 'FAIL'} (line 1e-12)")
    open(os.path.join(HERE, "b2_inactive.out"), "w").write("\n".join(out) + "\n"); print("\n".join(out))


def report():
    P = {}
    for ln in open(os.path.join(HERE, "b1_parts.jsonl")):
        o = json.loads(ln); P[(o["row"], o["N"], o["f"], o["Cs"])] = o
    A2 = {}
    for ln in open(os.path.join(HERE, "a2_parts.jsonl")):
        o = json.loads(ln)
        if not o["twin"]: A2[(o["row"], o["N"])] = dict(zip(o["l"], o["Gamma"]))
    txt = []
    for Cs in sorted(set(k[3] for k in P)):
        txt.append(f"C_s = {Cs:g}")
        for row in ("form_b0.8", "form_b0.4", "m6"):
            for f in (0.25, 0.5, 0.75):
                L = [P.get((row, N, f, Cs)) for N in (800, 1600, 3200)]
                s = ["%8.1f" % o["sigma"] if o else "       -" for o in L]
                pat = [f"{o['ang_period_cells']:.1f}/{o['rad_period_cells']:.1f}@a{o['at_a']:.3f},j{o['at_alpha_cell']}" if o else "-" for o in L]
                ok = [o for o in L if o]
                sl = None
                if len(ok) == 3 and all(o["sigma"] > 0 for o in ok):
                    sl = float(np.polyfit(np.log([1 / o["dalpha"] for o in ok]), np.log([o["sigma"] for o in ok]), 1)[0])
                a2 = [A2.get((row, N), {}).get(l_) for N, l_ in ((800, 12), (1600, 32), (3200, 64))]
                txt.append(f"  {row:10s} f {f:.2f} sigma_B N 800/1600/3200: {' '.join(s)}  slope vs 1/dalpha {sl if sl is None else round(sl, 2)}"
                           f"  | A2 Gamma at grid l (12/32/64, same N): {[None if x is None else round(x, 1) for x in a2]}")
                txt.append(f"       pattern (angular period / radial period in cells @ label, alpha cell): {pat}")
    open(os.path.join(HERE, "b1_report.out"), "w").write("\n".join(txt) + "\n"); print("\n".join(txt))


if __name__ == "__main__":
    if sys.argv[1] == "state":
        row, N, f, Cs = sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
        path = os.path.join(HERE, "b1_parts.jsonl")
        if (row, N, f, Cs) in done(path): sys.exit(0)
        t0 = time.time(); rec = run_state(row, N, f, Cs); rec["wall_s"] = round(time.time() - t0, 1)
        open(path, "a").write(json.dumps(rec) + "\n")
        print(f"{row} N {N} f {f} Cs {Cs}: sigma {rec['sigma']:.1f} (mid {rec['sigma_mid']:.1f}) {rec['dominant_component']} "
              f"ang {rec['ang_period_cells']:.1f} rad {rec['rad_period_cells']:.1f} at a {rec['at_a']:.4f} j {rec['at_alpha_cell']} wall {rec['wall_s']}", flush=True)
    elif sys.argv[1] == "inactive": inactive()
    else: report()
