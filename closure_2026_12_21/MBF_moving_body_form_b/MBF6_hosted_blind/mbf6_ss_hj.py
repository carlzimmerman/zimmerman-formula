"""MBF6: SS reading, 1D check of the host clock sweeping a body's clock (vanishing-viscosity Hamilton-Jacobi).

Body frame, along the stream axis. Clock velocity u = dS/dz obeys u_t + (u^2/2 + V)_z = 0 (the gradient of
S_t + |grad S|^2/2 + V = 0), solved with the Godunov flux for Burgers (the entropy / viscosity solution) plus the
source -V'(z). Charge obeys rho_t + (rho u)_z = 0 with upwind fluxes from the face velocity, so charge entering a
shock stays on it (sticky). Units: cloud half-size R = 1, stream speed w = 1 (time in R/w).
Initial: cloud |z| < 1 at rest (u = 0, rho = 1); host stream u = -1 elsewhere (rho = rho_G = 1e-4), entering from +z.
A body potential well V(z) = -V0 exp(-z^2 / 0.1) (V0 in units of w^2) tests when a well can keep the clock.
Output: charge kept in |z| < 1 and the fraction of cells with the cloud's clock (|u| < 0.05) against time.
"""
import json
import numpy as np


def run(V0, N=4000, L=12.0, t_end=8.0):
    z = np.linspace(-L, L, N + 1); zc = 0.5 * (z[1:] + z[:-1]); dz = z[1] - z[0]
    u = np.where(np.abs(zc) < 1, 0.0, -1.0)
    rho = np.where(np.abs(zc) < 1, 1.0, 1e-4)
    V = -V0 * np.exp(-zc ** 2 / 0.1)
    dV = np.gradient(V, dz)
    m0 = rho[np.abs(zc) < 1].sum() * dz
    t = 0.0; out = []
    nxt = 0.0
    while t < t_end:
        if t >= nxt:
            inside = np.abs(zc) < 1
            out.append(dict(t=t, kept=float(rho[inside].sum() * dz / m0),
                            clock_cells=float(np.mean(np.abs(u[inside]) < 0.05))))
            nxt += 0.25
        dt = 0.4 * dz / max(np.abs(u).max(), 1e-3)
        uL, uR = u[:-1], u[1:]
        # Godunov flux for f = u^2/2
        fL, fR = 0.5 * uL ** 2, 0.5 * uR ** 2
        F = np.where(uL <= uR, np.where((uL < 0) & (uR > 0), 0.0, np.minimum(fL, fR)), np.maximum(fL, fR))
        # face velocity for the charge: shock speed where converging, upwind otherwise
        s = 0.5 * (uL + uR)
        uf = np.where(uL > uR, s, np.where(uL >= 0, uL, np.where(uR <= 0, uR, 0.0)))
        rf = np.where(uf > 0, rho[:-1], rho[1:]) * uf
        un = u.copy(); rn = rho.copy()
        un[1:-1] -= dt / dz * (F[1:] - F[:-1])
        un -= dt * dV
        rn[1:-1] -= dt / dz * (rf[1:] - rf[:-1])
        un[-1] = -1.0; rn[-1] = 1e-4          # inflow from +z
        un[0] = un[1]; rn[0] = rn[1]
        u, rho = un, rn
        t += dt
    return out


if __name__ == '__main__':
    res = {}
    lines = []
    for V0 in (0.0, 0.1, 0.3, 0.6, 1.0):
        o = run(V0)
        res[str(V0)] = o
        tt = np.array([x['t'] for x in o])
        kept = {k: round(o[int(np.argmin(np.abs(tt - k)))]['kept'], 4) for k in range(0, 7)}
        tsw = next((x['t'] for x in o if x['clock_cells'] < 0.01), None)
        lines.append(f"V0={V0:4.2f} w^2: charge kept in |z|<R at t=0..6 R/w: {list(kept.values())}; "
                     f"body clock gone from |z|<R at t = {tsw} R/w")
    txt = "\n".join(lines)
    print(txt)
    json.dump(res, open('mbf6_ss_hj.json', 'w'), indent=1)
    open('mbf6_ss_hj.out', 'w').write(txt + "\n")
