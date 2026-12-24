"""Stars (Sersic, deprojected), job files for halo2.c, isotropic Jeans."""
from common2 import *
from scipy.special import gammaincinv, gamma
from scipy.integrate import quad
import subprocess

NP = 48
PR = 10 ** (-1.7 + 3.4 * np.arange(NP) / (NP - 1))        # radii of the profiles, in Re


def deproject(n):
    """density (total mass 1, Re = 1) and mass inside r of a round Sersic body, by the Abel integral"""
    b = gammaincinv(2 * n, 0.5)
    norm = 1 / (2 * np.pi * n * b ** (-2 * n) * gamma(2 * n))
    dI = lambda R: -norm * np.exp(-b * R ** (1 / n)) * b / n * R ** (1 / n - 1)
    lr = np.linspace(np.log(1e-5), np.log(3e3), 1500)
    r = np.exp(lr)
    # R = r cosh(t): rho = -1/pi Int dI/dR dt
    t = np.linspace(0, 1, 2001)
    rho = np.empty(len(r))
    for i, q in enumerate(r):
        tm = np.arccosh(max(2.0, 1e5 / q)) if q < 1e4 else 3.0
        tt = tm * t ** 1.5
        f = -dI(q * np.cosh(tt)) / np.pi
        rho[i] = np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(tt))
    f = 4 * np.pi * r ** 3 * rho
    M = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(lr))])
    M += f[0] / (3 - 1 + 1 / n if n > 1 else 3)
    return r, rho, M


def starfile(n):
    p = os.path.join(OUT, "stars_n%g.txt" % n)
    r, rho, M = deproject(n)
    if not os.path.exists(p):
        q = np.linspace(0, 1, 40001)
        with np.errstate(divide="ignore"):
            x = q ** 2 / (1 - q ** 2)
        y = np.interp(np.log(np.clip(x, 1e-300, 1e300)), np.log(r), M / M[-1])
        y[0] = 0
        small = x < r[0]
        y[small] = M[0] / M[-1] * (x[small] / r[0]) ** 2
        y[-1] = 1.0
        np.savetxt(p, np.c_[np.minimum(x, 1e300), y], fmt="%.10g")
    return p, r, rho, M / M[-1]


def binary():
    b = os.path.join(OUT, "halo2")
    src = os.path.join(HERE, "halo2.c")
    if not os.path.exists(b) or os.path.getmtime(b) < os.path.getmtime(src):
        subprocess.check_call(["cc", "-O3", "-ffast-math", "-o", b, src, "-lm"])
    return b


def job(id_, x, u, gam_gyr, main=True, T=(3.2, 5.3, 7.1), N=4000, dtf=1.0, U0=0.0, s=None, drag=True, broken=False, fout=None):
    """x = Re/r_M; u = V/a0 in kpc/(km/s) (time unit); gam in 1/Gyr"""
    fout = fout or (0.25 if main else 0.125)
    edge = min(13.0, 0.25 / u) * fout / 0.25
    s = s if s is not None else (0.35 if main else 0.7)
    kd = K_DRAG * CM2G * 200 / (G * u) if drag else 0.0
    tu = u * GYR
    g = -1 if broken else gam_gyr * tu
    return "%s %.8g %.8g %.8g %.4g %.8g %d %.4g %.6g %d %s %.8g" % (
        id_, x, edge, g, s, kd, N, dtf, U0, len(T), " ".join("%.8g" % (t / tu) for t in T), 0.25 / tu)


def run(jobs, n=4, procs=3):
    """run the jobs in up to three processes; returns {id: [(T, Mb, Mc0, Mc1, calm, prof0, prof1), ...]}"""
    st = starfile(n)[0]
    b = binary()
    ps = []
    for k in range(min(procs, len(jobs))):
        p = subprocess.Popen(["nice", "-n", "8", b, st], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
        ps.append((p, jobs[k::procs]))
    import threading
    res = [None] * len(ps)

    def go(i):
        res[i] = ps[i][0].communicate("\n".join(ps[i][1]) + "\n")[0]
    th = [threading.Thread(target=go, args=(i,)) for i in range(len(ps))]
    [t.start() for t in th]
    [t.join() for t in th]
    out = {}
    for r in res:
        for ln in r.splitlines():
            w = ln.split()
            v = np.array(w[1:], float)
            out.setdefault(w[0], []).append((v[0], v[1], v[2], v[3], v[4], v[5:5 + NP], v[5 + NP:5 + 2 * NP]))
    return out


_J = {}


def jeans(n, prof):
    """light-weighted squared line-of-sight random speed inside Re (isotropic); prof: cold mass at PR; stars mass 1, Re = 1"""
    if n not in _J:
        _J[n] = starfile(n)[1:]
    r, rho, Ms = _J[n]
    Mc = np.exp(np.interp(np.log(r), np.log(PR), np.log(np.maximum(prof, 1e-12))))
    lo = r < PR[0]
    Mc[lo] = prof[0] * (r[lo] / PR[0]) ** 2
    g = (Ms + Mc) / r ** 2
    f = rho * g * r
    lr = np.log(r)
    seg = 0.5 * (f[1:] + f[:-1]) * np.diff(lr)
    P = np.concatenate([np.cumsum(seg[::-1])[::-1], [0]])
    w = r - np.sqrt(np.maximum(r * r - 1, 0))
    top = P * r * w * r
    bot = rho * r * w * r
    return np.sum(0.5 * (top[1:] + top[:-1]) * np.diff(lr)) / np.sum(0.5 * (bot[1:] + bot[:-1]) * np.diff(lr))


def FS(rec, n=4):
    """F and F_s of one record (whole effect, before the share that is really inside)"""
    T, Mb, M0, M1, cc, p0, p1 = rec
    return np.log10((Mb + M1) / (Mb + M0)), np.log10(jeans(n, p1) / jeans(n, p0))
