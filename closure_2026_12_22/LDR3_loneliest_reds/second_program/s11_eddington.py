"""Step 11: noisy star masses on a steep mass function (Eddington). What tilt does it give the real line if the law is true, or if the simulated halos are?
Each real host of a sample gets a true star mass drawn from p(true | seen) ~ N(seen - true; s) x (number of lone red hosts at the true mass); its companions get the law's speed for the TRUE mass
(level 0.76 of what is held); the line is fitted with the seen masses. usage: s11_eddington.py sample"""
from real import *
nm = sys.argv[1]
P = Log("s11_" + nm)
ft = "canonical"
s = ready(nm, ft)
hu, first = np.unique(s["hid"], return_index=True)
mh = s["m"][first]
h0 = raw(s["sv"])[0]
# number of lone red hosts by star mass per volume: every host over the volume in which it could be chosen
x = pick(nm, limit="p90")["hosts"]
q = np.load(os.path.join(CACHE, "depth.npz"))
zz = np.linspace(.02, .16, 141)
lz = np.interp(zz, q["zc"], q[s["sv"]][:, 1]) + (.08 if s["sv"] == "sdss" else 0)
zm = np.array([zz[lz < m - 1.0].max() if (lz < m - 1.0).any() else .021 for m in h0["lm"][x]])
e = np.arange(10.3 if nm != "C" else 10.6, 11.81, .1)
n = np.histogram(h0["lm"][x], e, weights=1/(dcom(zm)**3 - dcom(.02)**3))[0]
c = (e[1:] + e[:-1])/2
k = n > 0
co = np.polyfit(c[k] - 11, np.log(n[k]), 3, w=np.sqrt(np.histogram(h0["lm"][x], e)[0][k]))
t = np.arange(9.6, 12.3, .02)
grid = np.clip(t, 10.2, 11.85)
obsf = np.exp(np.polyval(co, grid - 11))
slope_hi = np.polyval(np.polyder(co), .85)
slope_lo = np.polyval(np.polyder(co), -.8)
obsf = obsf*np.where(t > 11.85, np.exp(slope_hi*(t - 11.85)), 1)*np.where(t < 10.2, np.exp(np.clip(slope_lo, -3, 3)*(t - 10.2)), 1)
P("%s: slope of ln(number of lone reds) per dex at 10.6 11.0 11.3 11.6:" % nm, " ".join("%.1f" % np.polyval(np.polyder(co), y - 11) for y in (10.6, 11., 11.3, 11.6)))
Hs = lambda m: (meanW(m, ft) + .95)
fl = TC["floor_" + nm][s["c"]]
rng = np.random.default_rng(12)
NS = 60
for sig in (0., .08, .12, .16, .20):
    # true function: deconvolve by a few Richardson-Lucy turns
    f = obsf.copy()
    if sig:
        K = np.exp(-.5*((t[:, None] - t[None])/sig)**2)
        K /= K.sum(0, keepdims=True)
        for _ in range(15):
            f = f*(K.T @ (obsf/np.maximum(K @ f, 1e-300)))
        W = f[None]*np.exp(-.5*((mh[:, None] - t[None])/sig)**2)
        W = np.cumsum(W, 1)
        W /= W[:, -1:]
    out, sh = [], []
    for _ in range(NS):
        mt = mh if not sig else t[np.minimum((W < rng.random((len(mh), 1))).sum(1), len(t) - 1)] + rng.uniform(-.01, .01, len(mh))
        sh.append(mt - mh)
        for law in (True, False):
            lnr = np.log(.76) if law else np.log(1.17) + 1.88*(mt - 11)              # halos: the simulated line, taken as if it were free of noise
            M = np.exp(lnr)*Hs(mt)*10**mt
            M = np.broadcast_to(M, mh.shape)[s["hid"]]
            v = sr_draw(s["p"], s["R"], M, A0[ft], rng) + rng.normal(size=len(M))*s["e2"]**.5
            g = rng.random(len(M)) < fl
            v = np.where(g | (np.abs(v) > V), rng.uniform(-V, V, len(M)), v)
            r = fit(v, s["m"], Hs(s["m"]), s["hid"], s["TT"], s["c"], s["e2"])
            out.append((law, *r))
    out, sh = np.array(out), np.mean(sh, 0)
    a, b = out[out[:, 0] == 1], out[out[:, 0] == 0]
    P("  noise %.2f dex: true less seen star mass at 10.6 11.0 11.4 11.65: %s | law true (planted 0.76, 0): level %.2f, slope %+.2f +- %.2f | halos true (planted 1.17, +1.88): level %.2f, slope %+.2f +- %.2f" % (
        sig, " ".join("%+.2f" % sh[np.abs(mh - y) < .1].mean() for y in (10.65, 11., 11.4, 11.65)), np.exp(a[:, 1].mean()), a[:, 2].mean(), a[:, 2].std()/NS**.5, np.exp(b[:, 1].mean()), b[:, 2].mean(), b[:, 2].std()/NS**.5))
