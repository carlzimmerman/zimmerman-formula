#!/usr/bin/env python3
"""OWH17, claims C3, E (boxes) and G (the helper's answer): loose charge and two halos as lumps that move in a flat box, all conditions on the clock's rate and the helper at once.
  nice -n 10 python3 -B owh17_box.py   -> owh17_box.out
Built as the second way's t10e_bracket.py (read only, its brackets written out anew for several kinds and for any W). Units 4 pi G = c = a0 = 1, box side 2 pi; the push's strength S multiplies W (S = 1: as strong as gravity itself; in nature about 1e-6).
Conditions: energy H[N], one for each wave N; "k is even", C[l], one for each wave l but the even one. Their brackets with each other are the matrix; a motion is free where it has a zero.
The flow's momentum is balanced by a shear of the slices and an even counter-flow of ordinary matter.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled (a0 = 1)."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import numpy as np, owh17_law as L, warnings; warnings.filterwarnings("ignore", message=".*matmul")
HERE = os.path.dirname(os.path.abspath(__file__)); LG, bad = [], []
def say(s=""): LG.append(s); print(s, flush=True)
def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
n, KM, kap = 48, 4, 4.
x, z = np.meshgrid(np.arange(n) / n * 2 * np.pi, np.arange(n) / n * 2 * np.pi, indexing="ij"); k = np.fft.fftfreq(n, 1 / n); k[n // 2] = 0; kx, kz = np.meshgrid(k, k, indexing="ij"); k2 = kx ** 2 + kz ** 2; ik2 = np.where(k2 > 0, 1 / np.where(k2 > 0, k2, 1), 0)
ft, O, I3 = np.fft.fft2, 0 * x, np.eye(3)[:, :, None, None]; ift = lambda a: np.fft.ifft2(a).real; g = lambda a: np.array([ift(1j * kx * ft(a)), O, ift(1j * kz * ft(a))]); il = lambda a: ift(-ik2 * ft(a)); dv = lambda v: ift(1j * kx * ft(v[0]) + 1j * kz * ft(v[2])); av = lambda a: a.mean()
modes = [(a, b) for a in range(-KM, KM + 1) for b in range(-KM, KM + 1) if (a > 0 or (a == 0 and b > 0))]; Bas = np.array([O + 1] + [f(a * x + b * z) * 2 ** .5 for a, b in modes for f in (np.cos, np.sin)]); kn = np.array([1.] + [np.hypot(a, b) for a, b in modes for _ in (0, 1)]); m = len(Bas); dB = np.array([g(b) for b in Bas]); ddB = np.array([[g(d[0]), O + np.zeros((3, n, n)), g(d[2])] for d in dB]); per = lambda d: (d + np.pi) % (2 * np.pi) - np.pi; flat = lambda a: a.reshape(len(a), -1)


class Box:
    def __init__(s, seed, loose, V=.25, expand=0.):
        """loose: how heavy the loose lumps are. two halos that overlap, loose lumps beside and over them"""
        r = np.random.default_rng(seed); c = r.uniform(0, 2 * np.pi, 2); u_ = r.normal(size=2); u_ /= np.hypot(*u_); sh = [c, c + 1.1 * u_]; rho, J = np.zeros((3, n, n)), np.zeros((3, 3, n, n))
        def lump(i, c, w, h, v): b = h * np.exp(-(per(x - c[0]) ** 2 + per(z - c[1]) ** 2) / 2 / w ** 2); rho[i] += b; J[i] += np.array([v[0], 0, v[1]])[:, None, None] * b
        rho += np.array([.03, .01, .01])[:, None, None]
        for i in (1, 2): lump(i, sh[i - 1], r.uniform(.6, .8), r.uniform(.5, .9), V * r.normal(size=2)); lump(i, sh[i - 1] + r.normal(size=2) * .8, .5, .3, V * r.normal(size=2))
        for _ in range(4): lump(0, r.uniform(0, 2 * np.pi, 2), r.uniform(.5, .8), loose * r.uniform(.5, 1), V * r.normal(size=2))
        s.rho, s.ro, s.K0 = rho, 1., expand; vel = J / rho[:, None]; s.u = vel / np.sqrt(1 - (vel ** 2).sum(1))[:, None]; s.En = np.sqrt(1 + (s.u ** 2).sum(1)); s.v = s.u / s.En[:, None]; Jt = (rho[:, None] * s.u).sum(0); Jm = Jt.mean((1, 2)); s.uo = -Jm / s.ro; s.Eo = np.sqrt(1 + s.uo @ s.uo); s.vo = s.uo / s.Eo
        Jk = [ft(Jt[i] - Jm[i]) for i in range(3)]; kk = [kx, 0 * kx, kz]; kV = 1.5 * sum(kk[i] * Jk[i] for i in range(3)) * ik2; Vf = [(2 * Jk[i] - kk[i] * kV / 3) * ik2 for i in range(3)]
        s.K = np.array([[ift(1j * kk[i] * Vf[j] + 1j * kk[j] * Vf[i]) - (2 / 3 if i == j else 0) * ift(1j * kV) for j in range(3)] for i in range(3)]) + expand / 3 * I3; s.pi = (s.K - I3 * np.einsum("iiab->ab", s.K)) / kap
        s.nu = rho.mean((1, 2)); s.chi = np.array([il(-(q - av(q))) for q in rho]); s.P = np.array([g(q) for q in s.chi])
    def push(s, S, law="F"): w, G = L.field(s.P, law=law); s.W, s.G = S * w, S * G; return s
    def Y(s, N):
        y = np.array([il(dv(N * q)) for q in s.G]); return y, np.array([g(q) for q in y])
    def AW(s, N, y, gy):
        """change of Int N sqrt(h) W with the shape of space, the charges held"""
        T = np.zeros((3, 3, n, n))
        for i in range(3): T += -.5 * I3 * ((s.P[i] * gy[i]).sum(0) + s.nu[i] * y[i]) + .5 * (np.einsum("iab,jab->ijab", s.P[i], gy[i]) + np.einsum("jab,iab->ijab", s.P[i], gy[i])) - N * .25 * (np.einsum("iab,jab->ijab", s.P[i], s.G[i]) + np.einsum("jab,iab->ijab", s.P[i], s.G[i]))
        return T + .5 * N * I3 * s.W
    def conditions(s):
        pi, K = s.pi, s.K; tp = np.einsum("iiab->ab", pi); pp = np.einsum("ijab,ijab->ab", pi, pi); pik = np.einsum("ikab,kjab->ijab", pi, pi); Rk = (s.rho * s.En).sum(0) + s.ro * s.Eo + kap * (pp - tp ** 2 / 2) + s.W
        mat = sum(s.rho[i] * np.einsum("iab,jab->ijab", s.u[i], s.u[i]) / (2 * s.En[i]) for i in range(3)) + (s.ro * np.outer(s.uo, s.uo) / (2 * s.Eo))[:, :, None, None]; A, B, F = np.zeros((m, 3, 3, n, n)), np.zeros((m, 3, 3, n, n)), np.zeros((m, n, n)); base = kap * (2 * pik - tp * pi - .5 * I3 * (pp - tp ** 2 / 2)) - mat - I3 * Rk / 6; s.Yb = []
        for i, N in enumerate(Bas):
            y, gy = s.Y(N); dd = ddB[i]; A[i] = (-dd + I3 * (dd[0, 0] + dd[2, 2])) / kap + N * base + s.AW(N, y, gy); B[i] = 2 * N * K; s.Yb.append(y)
            F[i] = sum(s.rho[q] * ((s.En[q] * dB[i] + gy[q]) * s.v[q]).sum(0) for q in range(3)) + s.ro * s.Eo * (dB[i] * s.vo[:, None, None]).sum(0)
        q = flat(A) @ flat(B).T + flat(F) @ flat(Bas).T; Om = (q - q.T) / n ** 2; h = 2 * (np.einsum("miiab->mab", A) - np.einsum("mijab,ijab->mab", B, pi)); X = flat(h) @ flat(Bas[1:]).T / n ** 2; s.Yb = np.array(s.Yb); return Om, X
    def judge(s, Om, X):
        d = np.append(1 / kn, 1 / kn[1:]); M = np.block([[Om, X], [-X.T, np.zeros((m - 1, m - 1))]]); q, sv, Vt = np.linalg.svd(d[:, None] * M * d); nul = Vt[-1] * d; N = np.tensordot(nul[:m], Bas, 1); c = av(N); s.un = nul[:m] / c; N = N / c
        sx = np.linalg.svd(X / kn[:, None] / kn[1:], compute_uv=False); return dict(zero=int((sv < 1e-11 * sv[0]).sum()), nxt=sv[-2], top=sv[0], lo=N.min(), hi=N.max(), om=np.abs(Om).max(), sx=sx[-1], N=N)


def main():
    say("OWH17, loose charge and two halos as lumps that move. " + L.END); say("%d x %d points, %d waves, so %d conditions" % (n, n, m, 2 * m - 1))
    for seed, loose, ex in ((1, .05, 0), (2, .05, 0), (3, .05, 1.), (1, .7, 0), (2, .7, 0), (3, .7, 1.), (4, 1.5, 0)):
        b = Box(seed, loose, expand=ex); D = np.sqrt((b.P ** 2).sum(1)); T = [np.sqrt(((b.P[0] + b.P[j]) ** 2).sum(0)) for j in (1, 2)]; up = D[0] > L.D0; wall = ((D[1] > L.D0 / 2) & (D[1] < L.D0)) | ((D[2] > L.D0 / 2) & (D[2] < L.D0)); low = sum(L.U(t) for t in T) - L.U(D[0]); tag = "seed %d, loose lumps %g%s" % (seed, loose, ", expanding" if ex else "")
        say("\n%s: loose pull up to %.2f of the threshold, above it on %.0f per cent of the box; a wall on %.0f per cent; |D_0 + D_k| up to %.2f; W without its walls is below zero on %.0f per cent, least %.3f" % (tag, D[0].max() / L.D0, 100 * up.mean(), 100 * wall.mean(), max(t.max() for t in T), 100 * (low < 0).mean(), low.min()))
        b.push(0.); r0 = b.judge(*b.conditions()); ok("check, no push, %s" % tag, r0["om"] < 1e-11 and r0["zero"] == 1, "the energy condition agrees with itself (%.0e), one zero, next %.3f" % (r0["om"], r0["nxt"]))
        if seed == 1:
            b.push(1.); N = 1 + .3 * np.cos(x - z); f = np.sin(x + 2 * z) + .4 * np.cos(z); y, gy = b.Y(N)
            def WN(e): P = np.array([b.P[i] + e * g(il(-dv(f * b.P[i]) + b.nu[i] * 3 * (f - av(f)))) for i in range(3)]); return av(N * (1 + 3 * e * f) * L.field((1 - e * f) * P)[0])
            a, c = (WN(1e-4) - WN(-1e-4)) / 2e-4, av(2 * f * np.einsum("iiab->ab", b.AW(N, y, gy))); ok("check, W's change with the shape of space, %s" % tag, abs(a / c - 1) < 1e-3, "moved %.8f, formula %.8f" % (a, c))
        for S in (1e-6, 1e-4, 1e-2, 1.):
            b.push(S); Om, X = b.conditions(); r = b.judge(Om, X); ok("C3 and E, %s, strength %g" % (tag, S), (r["om"] > 1e-9 * S) and r["zero"] == 1 and r["nxt"] > 1e-3 * r0["nxt"] and r["lo"] > 0, "bracket of the energy condition with itself up to %.1e; one zero; next %.3f (%.2f of its size without push); the rate N it leaves %.3f to %.3f" % (r["om"], r["nxt"], r["nxt"] / r0["nxt"], r["lo"], r["hi"]))
            if S == 1.:
                big = [b.judge(Om * q, X) for q in (10, 100, 1000)]; say("    the disagreement made 10, 100, 1000 times larger: %s zero, next %s" % (", ".join(str(q["zero"]) for q in big), ", ".join("%.3f" % q["nxt"] for q in big)))
            if S == 1e-2:                                                       # G: a part of the charge changes kind or state within a moment; loose to halo 1, halo 1 to halo 2, halo 1 to broken
                N = np.tensordot(b.un, Bas, 1); Yn = np.tensordot(b.un, b.Yb, 1); f = .01 * (1 + np.cos(x + .4) * np.cos(z)); res = []
                for a, c, nm in ((0, 1, "loose to halo 1"), (1, 2, "halo 1 to halo 2"), (1, None, "halo 1 to broken"), (0, None, "loose to broken")):
                    dr = np.zeros((3, n, n)); dr[a] -= f * b.rho[a]; (None if c is None else dr.__setitem__(c, dr[c] + f * b.rho[a])); dW = sum((b.G[i] * g(il(-(dr[i] - av(dr[i]))))).sum(0) for i in range(3)); e = -(Yn * dr).sum(0) / N; A_ = X / kn[:, None]; q = []
                    for w in (1, 0): rhs = -(flat(Bas) @ (dW + w * e).ravel()) / n ** 2 / kn; l = np.linalg.lstsq(A_, rhs, rcond=None)[0]; q.append((np.linalg.norm(A_ @ l - rhs) / np.linalg.norm(rhs), np.abs(np.tensordot(l, Bas[1:], 1)).max()))
                    res.append((nm, q, np.abs(e).max()))
                ok("G, books, %s" % tag, all(q[0][0] < 1e-9 and q[1][0] > 1e-3 for _, q, _ in res), "1 per cent of the charge changes at once; the helper answers where each place pays m (y_j - y_i), and not where nothing is paid: unmet " + "; ".join("%s %.0e / %.2f (space stretched by %.0e)" % (nm, q[0][0], q[1][0], q[0][1]) for nm, q, _ in res))
        ends = []
        for law in ("F", "own"):
            def good(S): b.push(S, law); r = b.judge(*b.conditions()); return r["lo"] > 0 and r["nxt"] > 1e-3 * r0["nxt"] and r["zero"] == 1
            lo, hi = 1., 2.
            while good(hi) and hi < 200: lo, hi = hi, hi * 1.6
            if hi < 200:
                for _ in range(6): mid = (lo * hi) ** .5; lo, hi = (mid, hi) if good(mid) else (lo, mid)
            ends.append("beyond 200" if hi >= 200 else "%.1f" % hi)
        say("    no vote: the clock's rate reaches zero at a strength of %s; with OWH12's W, every kind for itself, %s" % tuple(ends))
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say(L.END); open(os.path.join(HERE, "owh17_box.out"), "w").write("\n".join(LG) + "\n"); return 1 if bad else 0
if __name__ == "__main__": sys.exit(main())
