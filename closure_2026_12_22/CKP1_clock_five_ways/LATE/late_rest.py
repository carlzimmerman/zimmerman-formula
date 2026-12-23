"""LATE, control that must pass: the same shells, line and dates, but the charge starts cold, at rest, with the law's own amount inside R_3. The line of late_table.py must then read "on the law". A second start is the same halo with half the round-orbit speed put in as motion in and out: it must fail. python3 -B late_rest.py -> late_rest.out; exit 1 if either goes the wrong way"""
import os, sys; TMP = os.environ["LATE_TMP"]; sys.argv = ["x", "go", "2e10"]; from late_settle import *; HERE = os.path.dirname(os.path.abspath(__file__)); L = []; bad = 0; M = 2e10
for foot in A0:
    for hot in (0., .5):
        for z in (.3, .1):
            s = setup(M, foot, 2., "none", **KW); zz = lambda t: np.maximum(1 / a_of_t(t) - 1, 0); s.tables(s.ti, T0, lambda t: np.full_like(t, 2.), lambda t: M * np.exp(-.75 * zz(t)), lambda t: hdisc(M) * (1 + zz(t)) ** -.5)
            Mb = M * np.exp(-.75 * z); h = hdisc(M) * (1 + z) ** -.5; r = np.geomspace(.3, R3(M), 4000); n = G * Mb * body(1, r / h) / r ** 2 / A0[foot]; Q = np.maximum.accumulate(A0[foot] * (law(n) - n) * r * r / G); N = 5000; q = (np.arange(N) + .5) / N * Q[-1]; R = np.interp(q, Q, r); g = A0[foot] * np.interp(R, r, law(n)); v = hot * np.sqrt(g * R) * np.where(np.arange(N) % 2, 1, -1)
            s.shells(R, v, np.full(N, Q[-1] / N)); s.p.mode = s.mode = 1; t = float(t_of_z(z)); k = max(int(round((T0 - t) * TU / .05)), 2); gr = np.linspace(t, T0, k + 1); D_ = []
            for a, b in zip(gr[:-1], gr[1:]): s.go(a, b); D_.append(D(s, foot, M))
            w = np.array(D_)[-20:]; m, sw = np.abs(w.mean(0)).max(), np.ptp(w, 0).max(); ok = m <= .1 and sw <= .1; bad += ok != (hot == 0); L.append(f"{foot} from z {z}, motion {hot} of round-orbit speed: last Gyr mean {np.round(w.mean(0), 3).tolist()}, largest miss {m:.3f}, swing {sw:.3f}: {'ON THE LAW' if ok else 'off'}")
print("\n".join(L)); open(HERE + "/late_rest.out", "w").write("\n".join(L) + f"\nexit {int(bad > 0)}\n"); sys.exit(int(bad > 0))
