"""DHC1: how often a cluster's cold charge hits the calm charge of a member at 900 km/s or more (FROZEN_CRITERIA.md section 2). python3 -B dhc1_orbit.py -> dhc1_orbit.out, dhc1_orbit.json
Members: isotropic NFW (concentration 5) with its own speeds, inside r200, seen inside 0.5 r200 and 1.5 sigma; rate averaged over the last 5 billion years of each orbit in today's cluster (denser in the past: left out, kind to the theory). Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED."""
import json, os, numpy as np; from scipy.special import erf
ME = os.path.dirname(os.path.abspath(__file__)); G = 4.30091e-6; H0 = 70.; KK = 500 * 2.0891e-10; KG = 1.02271; W = 900.; C0 = 5.; COLD = 5.41 / 6.41
def fast(vs, s, w=W):
    vs = np.maximum(vs, 1.); a = (w - vs) / 2**.5 / s; b = (w + vs) / 2**.5 / s; return 1 - (.5 * (erf(a) + erf(b)) - s / vs / (2 * np.pi)**.5 * (np.exp(-a * a) - np.exp(-b * b)))
TZ = getattr(np, "trapezoid", None) or np.trapz
mu = lambda y: np.log(1 + y) - y / (1 + y); XX = np.logspace(-3, 1.3, 1500); RH = 1 / (C0 * XX * (1 + C0 * XX)**2); MX = mu(C0 * XX) / mu(C0)
q = RH * MX / XX**2; S2 = np.array([TZ(q[i:], XX[i:]) for i in range(len(XX))]) / RH      # sigma^2 in units G M200 / r200
def cluster(sig, n=6000, seed=1, T=5., dt=.01):
    rng = np.random.default_rng(seed); r2 = 3**.5 * sig / (10 * H0) * 1000; V2 = 3 * sig**2; M2 = V2 * r2 / G; rs = M2 * C0**3 / (4 * np.pi * r2**3 * mu(C0)) * COLD
    u = rng.random(n) * 1.; r = np.interp(u, MX, XX); pos = rng.normal(size=(n, 3)); pos *= (r / np.linalg.norm(pos, axis=1))[:, None]; s = np.sqrt(np.interp(r, XX, S2) * V2); v = rng.normal(size=(n, 3)) * s[:, None]
    seen = (np.hypot(pos[:, 0], pos[:, 1]) < .5) & (abs(v[:, 2]) < 1.5 * sig); p = pos[seen]; v = v[seen]; k = KG / r2
    def acc(p): r = np.linalg.norm(p, axis=1); return -(np.interp(r, XX, MX) * V2 / r**3)[:, None] * p * k      # km/s per Gyr
    N = 0.; a = acc(p)
    for _ in range(int(T / dt)):
        v = v + a * dt / 2; p = p + v * k * dt; a = acc(p); v = v + a * dt / 2; r = np.maximum(np.linalg.norm(p, axis=1), 1e-3)
        N = N + KK * 200 * KG * rs / (C0 * r * (1 + C0 * r)**2) * fast(np.linalg.norm(v, axis=1), np.sqrt(np.interp(r, XX, S2) * V2)) * dt
    N /= T; return dict(sigma=sig, r200=r2, seen=int(seen.sum()), median=float(np.median(N)), low=float(np.percentile(N, 16)), high=float(np.percentile(N, 84)))
if __name__ == "__main__":
    out = []; say = lambda s: (print(s, flush=True), out.append(s)); rng = np.random.default_rng(3); bad = 0
    for vs, s in ((0., 500.), (800., 500.), (1500., 700.)): d = np.linalg.norm(rng.normal(size=(1000000, 3)) * s + [vs, 0, 0], axis=1); a, b = float(fast(vs, s)), (d > W).mean(); bad += abs(a - b) > .01; say(f"{'PASS' if abs(a - b) < .01 else 'FAIL'} known answer 3: body at {vs:.0f} km/s in a gas of {s:.0f}: share of fast meetings {a:.4f}, drawn {b:.4f}")
    R = [cluster(s) for s in (500., 600., 700., 850., 1000., 1200.)]
    for r in R: say(f"cluster sigma {r['sigma']:.0f} km/s, r200 {r['r200']:.0f} kpc: a calm charge of a member seen in the voting zone breaks at {r['median']:.2f} per billion years (median member; lowest sixth {r['low']:.2f}, highest {r['high']:.2f})")
    json.dump(R, open(os.path.join(ME, "dhc1_orbit.json"), "w")); say("DHC1; information only; adopts nothing; changes no gate word"); open(os.path.join(ME, "dhc1_orbit.out"), "w").write("\n".join(out) + "\n"); raise SystemExit(int(bad > 0))
