"""SDR1, beside the vote: the push of the settled host on a satellite's calm charge, by the letter of the equations.
field: a calm body laid in an outside field, the push's own equation solved (round about the axis): is the push on it its charge times the host's push?
run <foot> [K0]: every chosen satellite that is inside the edge today, on the letter's own path. python3 -B sdr1_push.py ... Information only; adopts nothing."""
import numpy as np, sys, os, json
import sdr1_orbits as o, sdr1_body as b
HERE = os.path.dirname(os.path.abspath(__file__))


def field():
    import scipy.sparse as S, scipy.sparse.linalg as SL
    out = []; ep = .003; D0 = o.D0
    e = np.geomspace(1e-9, 1e4, 200000); Dt = np.maximum(D0, e / (1 + e)) + ep * e
    n, B = 160, 12.; zf = np.sinh(np.linspace(-1, 1, 2 * n + 1) * 3.2) / np.sinh(3.2) * B; Rf = np.sinh(np.linspace(0, 1, n + 1) * 3.2) / np.sinh(3.2) * B
    zc, Rc = .5 * (zf[1:] + zf[:-1]), .5 * (Rf[1:] + Rf[:-1]); Z, R = np.meshgrid(zc, Rc, indexing="ij"); vol = np.outer(np.diff(zf), np.diff(Rf ** 2)) / 2; nz, nr = Z.shape
    for name, Ds, prof in (("light uniform ball", .05, 0), ("uniform ball", .6, 0), ("heavy, dense middle", 2., 1)):
        for Dh in (.15, .25):
            q = np.hypot(Z, R); rho = np.where(q < 1, 1. if not prof else 1 / (q + .1) ** 1.5, 0.); Q = (rho * vol).sum(); rho *= Ds / Q   # D = Q/r^2 with div D = rho (per 4 pi folded in): D(1) = Ds
            h0 = np.interp(Dh, Dt, e); y = -h0 * Z
            # div(mu grad y) = -rho, mu = D/E ; y = -h0 z - (monopole) at the box
            for it in range(400):
                gz, gr = np.zeros_like(y), np.zeros_like(y); gz[1:-1] = (y[2:] - y[:-2]) / (zc[2:] - zc[:-2])[:, None]; gz[0] = gz[1]; gz[-1] = gz[-2]
                gr[:, 1:-1] = (y[:, 2:] - y[:, :-2]) / (Rc[2:] - Rc[:-2]); gr[:, -1] = gr[:, -2]; gr[:, 0] = (y[:, 1] - y[:, 0]) / (Rc[1] - Rc[0]) * .5
                E = np.hypot(gz, gr); mu_ = np.interp(E, e, Dt) / np.maximum(E, 1e-9); mu = mu_ if it == 0 else np.exp(.5 * np.log(mu) + .5 * np.log(mu_))
                dz, dR = np.diff(zc), np.diff(Rc); Az = np.diff(Rf ** 2) / 2
                cz = .5 * (mu[1:] + mu[:-1]) * Az[None] / dz[:, None]; cr = .5 * (mu[:, 1:] + mu[:, :-1]) * Rf[1:-1][None] * np.diff(zf)[:, None] / dR[None]
                I = np.arange(nz * nr).reshape(nz, nr); d = np.zeros((nz, nr)); rhs = rho * vol; rows, cols, val = [], [], []
                for c, i, j in ((cz, I[:-1], I[1:]), (cr, I[:, :-1], I[:, 1:])):
                    rows += [i.ravel(), j.ravel()]; cols += [j.ravel(), i.ravel()]; val += [-c.ravel()] * 2; np.add.at(d.ravel(), i.ravel(), c.ravel()); np.add.at(d.ravel(), j.ravel(), c.ravel())
                fix = np.zeros((nz, nr), bool); fix[0] = fix[-1] = True; fix[:, -1] = True; big = 1e8; mu0 = Dh / h0; yb = -h0 * Z + Ds / q / mu0
                d += big * fix; rhs = rhs + big * fix * yb
                A = S.csc_matrix((np.concatenate(val + [d.ravel()]), (np.concatenate(rows + [I.ravel()]), np.concatenate(cols + [I.ravel()]))), shape=(nz * nr,) * 2)
                yn = SL.spsolve(A, rhs.ravel()).reshape(nz, nr); ch = np.abs(yn - y).max() / np.abs(y).max(); y = yn
                if ch < 1e-7: break
            gz = np.gradient(y, zc, axis=0); F = -(rho * vol * gz).sum() / (rho * vol).sum()
            s = "%-20s own D at its edge %.2f, host's D %.2f: push on the body over (charge x host's push) = %.3f  (%d rounds, last change %.0e)" % (name, Ds, Dh, F / h0, it + 1, ch); print(s, flush=True); out.append(s)
    open(HERE + "/sdr1_push_field.out", "w").write("\n".join(out) + "\n")


class Letter(o.Host):
    """what a satellite that is nearly all calm charge feels: nothing inside the edge, gravity outside"""
    def acc(s, x): return o.Host.acc(s, x) if np.sqrt(x @ x) >= s.edge else 0. * x


def run(foot, K=500.):
    F = HERE + "/sdr1_runs_%s_push%s.jsonl" % (foot, "" if K else "_K0"); done = {json.loads(l)["name"] for l in open(F)} if os.path.exists(F) else set(); H = Letter(foot)
    for z in o.satellites():
        if z["name"] in done or np.linalg.norm(z["X"]) >= H.edge: continue
        k = .15 * K; P = o.arrival(o.follow(z["X"], z["V"], H, k), H); t = o.table(P, H, k); t[:, 5:8] += t[:, 8:11]
        gs = float(np.interp(np.linalg.norm(z["X"]), H.r, H.g)); Q = dict(name=z["name"], gyr=-0. + P[-1, 0] * o.TU, met=float(o.met(P, H)), g_host=gs)
        for tag, light in (("H", False), ("L", True)):
            r = b.run(z["Ms"], z["Rh"], z["sig"], t, foot, K=K, N=3000 if not light else 1500, light=light, push=True)
            m = r["Mhalf"] * o.G / (1.3048 * z["Rh"]) ** 2; Q.update({tag + "_" + q: float("%.4g" % r[q]) for q in ("size", "sig", "own", "off", "thalf", "tsize", "t", "start")}); Q[tag + "_hold"] = float("%.4g" % (m / gs)); Q[tag + "_broken"] = bool(b.broken(r, r["start"]))
        with open(F, "a") as f: f.write(json.dumps(Q) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "field": field()
    else: b.build(); run(sys.argv[2], 0. if len(sys.argv) > 3 else 500.)
