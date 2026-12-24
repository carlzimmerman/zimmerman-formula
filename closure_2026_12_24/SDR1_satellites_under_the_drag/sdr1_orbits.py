"""SDR1: the host the law gives, the satellites chosen by rule, and their latest arrival (FROZEN_CRITERIA.md sections 1, 2, 4).
Units kpc, km/s, Msun; time kpc/(km/s) = 0.9778 Gyr. Information only; adopts nothing."""
import numpy as np, csv, os, math
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = HERE + "/../../_external_data/sdr1/lvdb_dwarf_mw.csv"
TZ = getattr(np, "trapezoid", None) or np.trapz
G, CM, TU = 4.30091e-6, 2.0891e-10, 0.977792
A0 = {k: v * 3.0856776e13 for k, v in dict(canonical=9.3603e-11, alt=1.1312e-10).items()}   # (km/s)^2/kpc
D0, OUT = 0.0741, ("sagittarius_1", "tucana_3", "bootes_3", "crater_2", "antlia_2", "lmc", "smc")


class Host:
    def __init__(s, foot, Mb=6.6e10, X=20.):
        s.a0, s.Mb = A0[foot], Mb
        r = np.geomspace(.5, 600, 4000); gn = G * Mb / (r + 3) ** 2
        g = .5 * (gn + np.sqrt(gn ** 2 + 4 * s.a0 * gn)); gc = s.a0 * g / (s.a0 + g); Mc = gc * r * r / G
        i = np.argmax((gc < D0 * s.a0) & (r > 10)); s.edge = r[i]; s.Me = Mc[i]
        rho = np.gradient(Mc, r) / (4 * np.pi * r * r); rho[r >= s.edge] = 0
        far = s.Me + (X * Mb - s.Me) * np.clip(np.log(r / s.edge) / np.log(300 / s.edge), 0, 1)
        s.r, s.rho, s.g, s.gc = r, rho, np.where(r < s.edge, g, gn + G * far / r ** 2), np.where(r < s.edge, g, 0.)
    def acc(s, x): r = math.sqrt(x @ x); return -np.interp(r, s.r, s.g) * x / r
    def dens(s, x): return np.interp(math.sqrt(x @ x), s.r, s.rho, right=0.)


def matrix():
    ra, de, th = np.radians([266.4051, -28.936175, 58.5986320306])
    c, s = np.cos, np.sin
    R1 = np.array([[c(de), 0, s(de)], [0, 1, 0], [-s(de), 0, c(de)]]) @ np.array([[c(ra), s(ra), 0], [-s(ra), c(ra), 0], [0, 0, 1]])
    return np.array([[1, 0, 0], [0, c(th), s(th)], [0, -s(th), c(th)]]) @ R1


M_ = matrix(); SUN = 8.178; H = np.array([[math.cos(.0208 / SUN), 0, math.sin(.0208 / SUN)], [0, 1, 0], [-math.sin(.0208 / SUN), 0, math.cos(.0208 / SUN)]])


def sixd(ra, de, d, pa, pd, rv):
    a, b = math.radians(ra), math.radians(de); ca, sa, cb, sb = math.cos(a), math.sin(a), math.cos(b), math.sin(b)
    r, e, n = np.array([cb * ca, cb * sa, sb]), np.array([-sa, ca, 0]), np.array([-sb * ca, -sb * sa, cb])
    return H @ (M_ @ (d * r) - np.array([SUN, 0, 0])), H @ (M_ @ (rv * r + 4.74047 * d * (pa * e + pd * n))) + np.array([12.9, 245.6, 7.78])


def follow(x, v, host, k=0., T=10., lmc=None):
    """backward from today for T Gyr; k: K q, whole satellite dragged. Rows: age, x, v, frame acceleration by drag, (in the Galaxy's frame)"""
    dr = .5 * k * CM * 200
    Y = [np.array(x, float), np.array(v, float)]
    if lmc: Y += [lmc[0].copy(), lmc[1].copy()]
    def F(Y):
        a = host.acc(Y[0]) - dr * host.dens(Y[0]) * Y[1]
        if not lmc: return [Y[1], a]
        d = Y[0] - Y[2]; al = host.acc(Y[2]); c = G * 1.4e11 / (Y[2] @ Y[2] + 100) ** 1.5 * Y[2]
        return [Y[1], a - G * 1.4e11 * d / (d @ d + 100) ** 1.5 - c, Y[3], al - c]
    t, R = 0., []
    while t < T / TU:
        r = math.sqrt(Y[0] @ Y[0]); R.append(np.r_[t, Y[0], Y[1]])
        if r > 550 or r < 5: break
        h = -.01 * r / max(math.sqrt(Y[1] @ Y[1]), 60.)
        a = F(Y); b = F([y + .5 * h * q for y, q in zip(Y, a)]); c = F([y + .5 * h * q for y, q in zip(Y, b)]); d = F([y + h * q for y, q in zip(Y, c)])
        Y = [y + h / 6 * (p + 2 * q + 2 * s + u) for y, p, q, s, u in zip(Y, a, b, c, d)]; t -= h
    return np.array(R)


def arrival(P, host):
    """the piece of a backward path since the last entry; None if it never was outside, 'never' if never inside"""
    r = np.linalg.norm(P[:, 1:4], axis=1); ins = r < host.edge
    if not ins.any(): return "never"
    i = np.argmax(ins); out = np.nonzero(~ins[i:])[0]
    return P[:i + out[0] + 1] if len(out) else None


def met(P, host, K=500.):
    rho = np.interp(np.linalg.norm(P[:, 1:4], axis=1), host.r, host.rho, right=0.); return K * CM * 200 * TZ(rho, P[:, 0])


def f(x, k):
    try: return float(x[k])
    except ValueError: return float("nan")


def satellites():
    h, Z = Host("canonical"), []
    for x in csv.DictReader(open(DATA)):
        n = x["key"]; sg, e = f(x, "vlos_sigma"), .5 * (f(x, "vlos_sigma_em") + f(x, "vlos_sigma_ep"))
        if n in OUT or x["confirmed_real"] != "1" or x["confirmed_galaxy"] != "1" or not e / sg < .35: continue
        d, pe = f(x, "distance"), max(.5 * (f(x, "pmra_em") + f(x, "pmra_ep")), .5 * (f(x, "pmdec_em") + f(x, "pmdec_ep")))
        if not (4.74 * d * pe < 60 and f(x, "distance_gc") < 300 and f(x, "rhalf_physical") > 0 and f(x, "M_V") < 0): continue
        X, V = sixd(f(x, "ra"), f(x, "dec"), d, f(x, "pmra"), f(x, "pmdec"), f(x, "vlos_systemic"))
        P = follow(X, V, h); r = np.linalg.norm(P[:, 1:4], axis=1)
        if r.min() < 20: continue
        Z.append(dict(name=n, X=X, V=V, Rh=f(x, "rhalf_physical") / 1e3, sig=sg, esig=e, Ms=2 * 10 ** (.4 * (4.83 - f(x, "M_V"))), MV=f(x, "M_V"), peri=r.min(), apo=r.max(), classical=f(x, "M_V") < -7.7))
    return Z


def lmc_now():
    for x in csv.DictReader(open(DATA)):
        if x["key"] == "lmc": return sixd(f(x, "ra"), f(x, "dec"), f(x, "distance"), f(x, "pmra"), f(x, "pmdec"), f(x, "vlos_systemic"))


def latest(z, host, qK=75., K=500., lmc=None):
    """the arrival that has met less; returns (path oldest first with columns of the program, meetings per charge, Gyr, kind)"""
    B = []
    for k in (0., qK):
        P = arrival(follow(z["X"], z["V"], host, k, lmc=lmc), host)
        if isinstance(P, str): return None
        if P is not None: B.append((met(P, host, K), k, P))
    m, k, P = min(B, key=lambda b: b[0]); return table(P, host, k), m, P[-1, 0] * TU, "dragged" if k else "free"


def table(P, host, k):
    P = P[::-1]; x, v = P[:, 1:4], P[:, 4:7]; r = np.linalg.norm(x, axis=1); rho = np.interp(r, host.r, host.rho, right=0.)
    return np.c_[P[0, 0] - P[:, 0], rho, v, -.5 * k * CM * 200 * rho[:, None] * v, np.interp(r, host.r, host.gc)[:, None] * x / r[:, None]]
