"""SDR1: a satellite's body at rest on the law, and the driver of sdr1_sim.c (FROZEN_CRITERIA.md sections 3, 5). Information only; adopts nothing."""
import numpy as np, os, struct, subprocess, tempfile
from sdr1_orbits import G, CM, D0, A0, TZ
HERE = os.path.dirname(os.path.abspath(__file__)); EPS = .05   # eps inside the satellite, smeared for the program (DEPARTURES.md)
BIN = os.environ.get("SDR1_BIN") or os.path.join(tempfile.gettempdir(), "sdr1_sim_%d" % os.getuid())


def build():
    subprocess.run(["cc", "-O3", "-march=native", "-Wno-unused-result", "-o", BIN, HERE + "/sdr1_sim.c", "-lm"], check=True)


X_ = np.geomspace(D0 / (1 - EPS), 1e6, 6000); F_ = X_ - np.maximum(D0, X_ / (1 + X_)) - EPS * X_; F_[0] = 0


def body(Ms, a, a0s, h, X=12.5):
    """radius, charge inside, whole pull, edge; h: least edge in half-light radii (0: none)"""
    r = np.geomspace(1e-3 * a, 300 * a, 3000); gb = G * Ms * r / (r * r + a * a) ** 1.5
    x = np.interp(gb / a0s, F_, X_); Mc = np.maximum.accumulate(r * r / G * a0s * (np.maximum(D0, x / (1 + x)) + EPS * x))
    re = max(np.interp(X * Ms, Mc, r), h * 1.3048 * a); Me = np.interp(re, r, Mc); Mc = np.minimum(Mc, Me)
    g = gb + G * Mc / r ** 2; nu = (1 + (r / a) ** 2) ** -2.5
    I = np.concatenate([np.cumsum((.5 * (nu * g)[1:] + .5 * (nu * g)[:-1])[::-1] * np.diff(r)[::-1])[::-1], [0]]); return r, Mc, g, re, I / nu, nu


def spread(b, a):
    """line-of-sight spread inside the projected half-light radius"""
    r, _, _, _, s2, nu = b; R = np.linspace(.02, 1, 25) * a; u = np.linspace(0, 30 * a, 1500)
    q = np.array([[TZ(np.interp(np.hypot(R0, u), r, nu) * w, u) for w in (1, np.interp(np.hypot(R0, u), r, s2))] for R0 in R]); return np.sqrt((q[:, 1] @ R) / (q[:, 0] @ R))


def gift(Ms, a, sig, h=3.):
    lo, hi = 1., 1e8
    for _ in range(45):
        m = np.sqrt(lo * hi); lo, hi = (m, hi) if spread(body(Ms, a, m, h), a) < sig else (lo, m)
    return m


def ball(r, k):
    c = 2 * np.random.rand(len(r)) - 1; p = 2 * np.pi * np.random.rand(len(r)); s = np.sqrt(1 - c * c); return np.c_[r * s * np.cos(p), r * s * np.sin(p), r * c]


def run(Ms, Rh, sig, tab, foot, K=500., q=.15, N=5000, ns=1500, seed=1, a=None, light=False, deep=False, push=False, fine=1., trace=False, wind=1.):
    a = a or Rh; np.random.seed(seed); rh = 1.3048 * a
    a0s = A0[foot] if light else gift(Ms, a, sig); b = body(Ms, a, a0s, 0. if light else 3.); r, Mc, g, re, s2, nu = b
    m = Mc[-1] / N; rc = np.interp((np.arange(N) + .5) / N * Mc[-1], Mc[:np.argmax(Mc >= Mc[-1]) + 1], r[:np.argmax(Mc >= Mc[-1]) + 1]); C = np.c_[ball(rc, 0), np.zeros((N, 3))]
    u = np.random.rand(ns) * .985; rs = a / np.sqrt(u ** (-2 / 3) - 1); S = np.c_[ball(rs, 0), np.random.randn(ns, 3) * np.sqrt(np.interp(rs, r, s2))[:, None]]
    rr = min(rh, re); vc = np.sqrt(rr * np.interp(rr, r, g)); dt = min(.04 * rr / vc, .3 * rr / 250) / fine; Rb = 1.1 * re; tab = tab.copy(); tab[:, 1] *= wind
    Mx = (34 / 13.5 - 1) * (Mc[-1] + Ms) if deep else 0.
    H = [m, K * CM * 200, q, a0s, D0, EPS, Ms, a, rh, Rb, max(3 * Rb, 6 * re if deep else 0), dt, re, Mx, Rh, float(push), 0.] + [0.] * 7
    fd, p = tempfile.mkstemp(prefix="sdr1_"); os.close(fd)
    with open(p, "wb") as f: f.write(struct.pack("3i", N, ns, len(tab)) + np.array(H).tobytes() + C.tobytes() + S.tobytes() + np.ascontiguousarray(tab).tobytes())
    out = subprocess.run([BIN, p, str(seed)] + (["t"] if trace else []), capture_output=True, text=True).stdout; os.remove(p)
    if trace: return out
    out = out.split()
    k = "t size sig Min own touch dv off thalf tsize bp be steps".split(); o = dict(zip(k, map(float, out)))
    o.update(a0s=a0s, re=re, Mc=Mc[-1], vesc=np.sqrt(2 * G * (Mc[-1] + Ms) / re), start=spread(b, a), T=tab[-1, 0], Mhalf=np.interp(rh, r, Mc)); return o


def broken(o, sig): return o["size"] > 2 or o["sig"] < .6 * sig
