#!/usr/bin/env python3
"""HEQ5 side B: CXC2's scene of the Bullet Cluster, halos of bodies that pass through each other and lose their motion against each other with time tau.
python3 -B heq5_pass.py check | do TAU ... | fast TAU ... | finer TAU ... | grade. One json per case in cases/.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json
import os
import sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
CXC2 = os.path.join(HERE, "..", "CXC2_bullet_scene")
sys.path[:0] = [CXC2, os.path.join(HERE, "..", "CXC1_clocks_cannot_cross")]
import cxc2
import cxc1_core as K
import mlx.core as mx
cxc2.OUT = os.path.join(HERE, "cases")
TAU = [None]
step0 = K.Sim.step


def drag(S, dt):
    """body of halo A: dv = - (1 - exp(-dt/tau)) rho_B/(rho_A + rho_B) (u_A - u_B) at its place; the same for B, so momentum is kept"""
    if TAU[0] is None or S.clock is not None:
        return
    a, n = S.first, S.nb
    cor = K.corners(S.x[a:], S.shape, S.dx)
    rho, u = [], []
    for q in (0, 1):
        c = [(j[q * n:(q + 1) * n], w[q * n:(q + 1) * n]) for j, w in cor]
        m, v = S.pm[q * n:(q + 1) * n], S.v[a + q * n:a + (q + 1) * n]
        r = K.deposit(c, m, S.N, S.dx)
        rho.append(r)
        u.append(mx.stack([K.deposit(c, m * v[:, i], S.N, S.dx) for i in range(3)]) / mx.maximum(r, 1e-12))
    tot = mx.maximum(rho[0] + rho[1], 1e-12)
    both = ((rho[0] > 0) & (rho[1] > 0)).astype(mx.float32)
    f = (1 - float(np.exp(-dt * K.GYR / TAU[0]))) * both * (u[0] - u[1]) / tot
    out = [S.v[:a]]
    for q, s in ((0, -1.), (1, 1.)):
        c = [(j[q * n:(q + 1) * n], w[q * n:(q + 1) * n]) for j, w in cor]
        out.append(S.v[a + q * n:a + (q + 1) * n] + s * K.interp(f * rho[1 - q], c))
    S.v = mx.concatenate(out)
    mx.eval(S.v)


def step(S, **k):
    dt = step0(S, **k)
    drag(S, dt)
    return dt


K.Sim.step = step


def case(tau, b, v=2700, dx=1.):
    s = dict(cxc2.spec()[f"twin_n1_R0.5_b{b}_v{v}_m0"], dx=dx, tau=tau)
    nm = f"tau{tau:g}_b{b}_v{v}" + ("" if dx == 1 else "_finer")
    if os.path.exists(os.path.join(cxc2.OUT, nm + ".json")):
        return
    TAU[0] = tau
    cxc2.do(nm, s)


def check():
    out = []
    H = K.halo(1.0, .5, 1., .15, nr=1500, fgas=1e-6)
    H2 = K.halo(1.0, .5, 3., .15, nr=1500, fgas=1e-6)
    for tau in (.5, 2.):
        TAU[0] = tau
        S = K.Sim([(H, (0, 0, 0), (1., 0, 0)), (H, (0, 0, 0), (-1., 0, 0))], (3., 2., 2.), .04, cold="bodies", G=1e-9, npart=600000, nswarm=4)
        S.v = mx.concatenate([S.v[:S.first], mx.where(mx.arange(2 * S.nb)[:, None] < S.nb, mx.array([[1., 0, 0]]), mx.array([[-1., 0, 0]]))])
        a, n = S.first, S.nb
        w = lambda: [float(mx.mean(S.v[a + q * n:a + (q + 1) * n, 0])) for q in (0, 1)]
        x0 = S.x
        for _ in range(100):  # the bodies are held in place, so both halos share every place
            drag(S, .01)
        t = 100 * .01 * K.GYR
        p = w()
        ok = abs((p[0] - p[1]) / 2 / np.exp(-t / tau) - 1) < .01 and abs(p[0] + p[1]) < 1e-3
        out.append(f"{'PASS' if ok else 'FAIL'} two equal halos on top of each other, tau {tau}: relative speed {(p[0] - p[1]) / 2:.4f}, exp(-t/tau) {np.exp(-t / tau):.4f}, momentum {p[0] + p[1]:.1e}")
    TAU[0] = .5
    S = K.Sim([(H, (-.3, 0, 0), (1., 0, 0)), (H2, (.3, 0, 0), (-1 / 3, 0, 0))], (3., 2., 2.), .04, cold="bodies", G=1e-9, npart=600000, nswarm=4)
    P = lambda: np.array(mx.sum(S.v[S.first:] * S.pm[:, None], axis=0))
    p0, a = P(), S.first
    for _ in range(60):
        S.step()
    d = np.abs(P() - p0).max()
    ok = d < 1e-3
    out.append(f"{'PASS' if ok else 'FAIL'} halos of 1 and 3 pass through each other: momentum moves by {d:.1e} of 1, speeds {float(mx.mean(S.v[a:a + S.nb, 0])):.3f} {float(mx.mean(S.v[a + S.nb:, 0])):.3f} from 1 and -0.333")
    print("\n".join(out))
    open(os.path.join(HERE, "heq5_pass_check.out"), "w").write("\n".join(out) + "\n")


def grade():
    D, out = cxc2.load(), []
    old = {b: cxc2.score(json.load(open(os.path.join(CXC2, "cases", f"twin_n1_R0.5_b{b}_v2700_m0.json"))))["c"] for b in (0, 300)}
    word = {}
    for k, o in sorted(D.items(), key=lambda z: (z[1]["set"]["v"], z[1]["set"]["dx"], z[1]["set"]["tau"], z[1]["set"]["b"])):
        out.append(cxc2.line(o)[:330])
        r = cxc2.score(o)
        s = o["set"]
        word.setdefault((s["v"], s["dx"]), {}).setdefault(s["tau"], {})[int(1000 * s["b"])] = r["word"] if r else "NO READING"
    for (v, dx), w in word.items():
        P = {t: len(x) == 2 and set(x.values()) == {"WINDOW"} for t, x in w.items()}
        T = [t for t in sorted(P) if all(P[u] for u in P if u >= t)]
        out.append(f"\n{v} km/s, cells x{dx:.2f}: " + "; ".join(f"tau {t:g} {'PASSES' if P[t] else 'does not pass'} {w[t]}" for t in sorted(P)) + f"\n  T_B = {T[0] if T else 'none'}")
    out.append("\nno vote: mass and lag read where the Bullet's gas is (209 and 194 kpc from the galaxies), chi2 head on / at 300 kpc")
    for dx in (1., 1 / 1.5):
        for tau in (.5, 1., 2., 4., 1e9):
            c = [cxc2.score(D[k], place=True)["c"] for b in (0, 300) for k in [f"tau{tau:g}_b{b}_v2700" + ("" if dx == 1 else "_finer")]]
            out.append(f"  cells x{dx:.2f} tau {tau:g}: {c[0]:.1f} / {c[1]:.1f}")
    out.append("\ncold mass of the halos put in, over the most that the push equation has an answer for, a0 r^2/G (flux 1)")
    for lab, m, rc in (("big", 3.5, .15), ("small", 2.3, .10)):
        H = K.halo_lens(1.0, .5, m, rc)
        q = np.cumsum(H["rho"] * H["vol"]) * 1e14
        for foot, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
            top = a0 / 6.6743e-11 * 3.0856776e19 ** 2 / 1.98892e30
            out.append(f"  {lab} {foot}: " + ", ".join(f"{np.interp(r / 1e3, H['r'], q) / (top * r * r):.2f} at {r} kpc" for r in (50, 100, 200, 300, 500)))
    for b in (0, 300):
        r = cxc2.score(D[f"tau1e+09_b{b}_v2700"]) if f"tau1e+09_b{b}_v2700" in D else None
        out.append(f"known answer 1, b {b}: no loss chi2 {r['c'] if r else float('nan'):.1f}, CXC2 {old[b]:.1f}")
    print("\n".join(out))
    open(os.path.join(HERE, "heq5_pass_grade.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "check":
        check()
    elif a[0] == "grade":
        grade()
    else:
        for t in a[1:]:
            for b in (300, 0):
                case(float(t), b, 4740 if a[0] == "fast" else 2700, 1 / 1.5 if a[0] == "finer" else 1.)
