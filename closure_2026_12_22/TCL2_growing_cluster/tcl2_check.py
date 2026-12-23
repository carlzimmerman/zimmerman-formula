"""TCL2 known answers (a) to (d), before the grid is read.  python3 -W ignore -B tcl2_check.py  -> tcl2_check.out"""
import sys, math; sys.dont_write_bytecode = True
import numpy as np, tcl2_lib as T
from concurrent.futures import ProcessPoolExecutor
L_ = []; bad = 0
def P(s): print(s, flush=True); L_.append(s)
def ok(c, s):
    global bad; bad += not c; P(("PASS " if c else "FAIL ") + s)
def base(foot, **k):
    d = dict(a0=T.A0[foot], D0=.08 / 1.08, eta=.003, tau=0, H0=T.H0, Om=T.OM, OL=T.OL, rhoc0=T.RCOLD, j=0, Mt=1., Hobs=T.H0, t0=0., t1=0., rmin=10., c1=.025, c2=.05, still=1, Mbfix=1e-9, push=1.); d.update(k); return d
E0 = np.zeros(1); far = lambda: np.array([1e6]); tiny = lambda: np.array([1e-9])
def rest(foot, D0=.08 / 1.08, eta=.003, n=8000):
    """cold halo at rest: K = flux(K + b), out to where K = D0; returns shells"""
    B = T.BODY["xcop"]; a0 = T.A0[foot]; x = np.geomspace(10.0, 9000, 6000); lr, lm = np.log(np.array(B["r"], float)), np.log(np.array(B["m"], float) / B["m"][-1]); s = (lm[1] - lm[0]) / (lr[1] - lr[0]); lx = np.log(x)
    y = np.where(lx < lr[0], lm[0] + s * (lx - lr[0]), np.interp(lx, lr, lm)); b = T.G * B["Mt"] * np.exp(y) / (a0 * x * x); lo, hi = np.zeros_like(x), np.full_like(x, 5.)
    for _ in range(80):
        K = .5 * (lo + hi); up = np.maximum(D0, (K + b) / (1 + K + b)) + eta * (K + b) > K; lo = np.where(up, K, lo); hi = np.where(up, hi, K)
    Mc = K * a0 * x * x / T.G; out = K <= D0 + 1.5 * eta * .08; iR = int(np.argmax(out)) if out.any() else len(x) - 1; Mc = np.maximum.accumulate(Mc[:iR]); xs = x[:iR]
    ed = np.linspace(Mc[0], Mc[-1], n + 1); mid = .5 * (ed[1:] + ed[:-1]); r = np.interp(mid, Mc, xs); m = np.diff(ed); m[0] += Mc[0]; return r, m, B, xs[-1]
def check_a():
    for f in T.FT:
        r, m, B, R = rest(f); rad = np.array([100., 300., 1000.]); ts = np.linspace(0, 5 / T.TU, 26); n = len(r)
        out, info, k = T.call(base(f, Mt=B["Mt"], Mbfix=B["Mt"]), r, np.zeros(n), np.zeros(n), m, np.zeros(n, np.int32), far(), E0.copy(), tiny(), B, ts, rad)
        K = T.G * out[..., 0] / (T.A0[f] * rad ** 2); d = np.abs(K / K[0] - 1).max(0); b = T.G * out[0, :, 1] / (T.A0[f] * rad ** 2); q = K[0] / T.KL(b)
        ok(d.max() < .02, "(a) %s: a halo at rest on the law stays 5 Gyr: K at 100, 300, 1000 kpc moves by %.4f %.4f %.4f; K over the law's there %.3f %.3f %.3f (%d steps)" % ((f,) + tuple(d) + tuple(q) + (k,)))
def check_b():
    ai = 1 / 31; d = .06; M = 1e15; r0 = (3 * M / (4 * math.pi * T.RM / ai ** 3 * (1 + d))) ** (1 / 3); v0 = T.Hof(ai) * r0 * (1 - d / 3); t = T.tofa(ai); y = np.array([r0, v0]); h = 1e-4
    f = lambda y: np.array([y[1], -T.G * M / y[0] ** 2 + T.H0 ** 2 * T.OL * y[0]])
    while y[1] > 0:
        k1 = f(y); k2 = f(y + h / 2 * k1); k3 = f(y + h / 2 * k2); k4 = f(y + h * k3); y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += h
    n = 2000; ed = np.linspace(0, M, n + 1); mid = .5 * (ed[1:] + ed[:-1]); r = r0 * (mid / M) ** (1 / 3); v = v0 * r / r0; ts = t * np.linspace(.9, 1.1, 401); rg = np.linspace(.70, .80, 401) * y[0]
    par = base("canonical", still=0, push=0., Mt=1e30, Mbfix=0, t0=T.tofa(ai), Hobs=T.H0); o, info, k = T.call(par, r, v, np.zeros(n), np.diff(ed), np.zeros(n, np.int32), far(), E0.copy(), tiny(), T.BODY["xcop"], ts, rg)
    half = np.array([np.interp(.5 * M, o[i, :, 0] + np.arange(len(rg)) * 1e3, rg) for i in range(len(ts))]); pf = np.polyfit(ts, half, 2); tt = -pf[1] / 2 / pf[0]; top = half.max() * 2 ** (1 / 3)
    ok(abs(tt / t - 1) < .005 and abs(top / y[0] - 1) < .005, "(b) a uniform ball turns round at %.3f Gyr and %.0f kpc; textbook %.3f Gyr and %.0f kpc" % (tt * T.TU, top, t * T.TU, y[0]))
def check_c():
    n = 4000; r = np.concatenate([np.linspace(2000, 6000, n), np.linspace(2000.5, 6000.5, n)]); v = np.concatenate([np.full(n, 100.), np.full(n, -100.)]); ts = np.array([1., 3.]) / T.TU
    o, info, k = T.call(base("canonical", tau=1. / T.TU, push=0., rmin=1.), r, v, np.zeros(2 * n), np.full(2 * n, 1e-3), np.zeros(2 * n, np.int32), far(), E0.copy(), tiny(), T.BODY["xcop"], ts, np.array([1.]))
    s = lambda a: (a > 3000) & (a < 5000); d = v[:n][s(r[:n])].mean() - v[n:][s(r[n:])].mean(); want = 200 * math.exp(-3.)
    ok(abs(d / want - 1) < .01, "(c) two streams, tau 1 Gyr: relative speed after 3 Gyr %.3f km/s, the rule gives %.3f; mean speed %+.4f km/s" % (d, want, v.mean()))
def one(k):
    kind, f, tau, j, fine = k; o = T.run(kind, f, tau, j, .4, scale=4 if fine else 2, step=.25 if fine else .5); return math.log(o["q"][1]), o["steps"]
if __name__ == "__main__":
    check_a(); check_b(); check_c(); J = [("xcop", "canonical", 0, .2), ("clash", "alt", 0, .05), ("xcop", "alt", 1., .35), ("clash", "canonical", 4., .2)]
    with ProcessPoolExecutor(8) as ex: R = list(ex.map(one, [x + (z,) for x in J for z in (0, 1)]))
    for i, x in enumerate(J):
        p, q = R[2 * i], R[2 * i + 1]; ok(abs(p[0] - q[0]) < .10, "(d) %s: k_run at 100 kpc %+.3f, with twice the shells and half the step %+.3f (%d and %d steps)" % (x, p[0], q[0], p[1], q[1]))
    P("ALL PASS" if not bad else "%d FAIL" % bad); P("TCL2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(T.HERE + "/tcl2_check.out", "w").write("\n".join(L_) + "\n"); sys.exit(bad > 0)
