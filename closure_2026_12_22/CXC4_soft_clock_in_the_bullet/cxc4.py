"""CXC4: two clusters whose halos are the clock that is soft where it is held, in the Bullet's scene. FROZEN_CRITERIA.md (b1da62cf63).
  python3 -W ignore -B cxc4.py halos | checks | run NPROC [part] | rows NPROC | grade [MUTATE]
Gas, gravity, galaxies and crossing streams from ../CXC3_other_collisions/cxc3_lib.py, unchanged; the clock's push from cxc4_clock.c; reading and score from ../CXC2_bullet_scene/cxc2.py.
Units: Mpc, 1000 km/s, 1e14 Msun. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time, ctypes, subprocess, hashlib
import numpy as np
from scipy.ndimage import gaussian_filter
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); sys.path[:0] = [UP + "/CXC3_other_collisions", UP + "/CXC2_bullet_scene"]; import cxc3_lib as L, cxc2 as X
BIG = os.path.dirname(UP) + "/_external_data/cxc4"; os.makedirs(BIG + "/cases", exist_ok=True); G, GYR, P, f_, n_, d_ = L.G0, L.GYR, L.P, L.f_, L.n_, L.d_; A0 = dict(canonical=2.888307771, alt=3.49054384); DIST, TOL, ML = X.DIST, X.TOL, X.ML; VLO, VHI = 2.7 * (1 - TOL), 4.74 * (1 + TOL)
def lib():
    src = open(HERE + "/cxc4_clock.c", "rb").read(); p = BIG + "/cxc4_clock_%s.dylib" % hashlib.md5(src).hexdigest()[:8]
    if not os.path.exists(p): t = p + ".%d" % os.getpid(); subprocess.check_call(["cc", "-O3", "-ffast-math", "-mcpu=native", "-shared", "-o", t, HERE + "/cxc4_clock.c"]); os.replace(t, p)
    C = ctypes.CDLL(p); C.relax.restype = ctypes.c_double; return C
C = lib()
# ---------------------------------------------------------------- the halo at rest
_u = np.r_[0, np.logspace(-6, 5, 40000)]; _q = np.where(_u < 1e-3, 2 / 3 * _u ** 3, _u - np.log1p(_u) - (_u / (1 + _u)) ** 2 / 2)
def term(u, S, th):
    """f, df/du, df/dS, w, uc of the term"""
    u1 = float(np.interp(S * S / (2 * th), _q, _u)); uc = u1 * u1 / (1 + u1); A = u / (1 + u); Ap = 1 / (1 + u) ** 2
    if u < uc: return A * (1 - th), (1 - th) * Ap, 0., 1., uc
    if u < u1: return A - th * (uc - (u - A)), Ap + th * (1 - Ap), -S * (1 + u1) / u1, (u1 - u) / (u1 - uc), uc
    return A, Ap, 0., 0., uc
def inner(psi0, mu, th, a0, gm, rho, dr=.0004, rmax=1.6):
    """charge at rest from the centre outward, grad Xi = grad Phi"""
    def der(r, M, psi):
        g = G * (M + gm(r)) / r ** 2; u = g / a0; S = mu * max(psi, 0) / a0; f, fu, fS, w, uc = term(u, S, th); return (fu * (4 * math.pi * G * rho(r) - 2 * g / r) - fS * mu * g + 2 * a0 * f / r + mu * mu * w * max(psi, 0)) / (1 - fu) / (4 * math.pi * G), g, f
    r = dr; N = ((1 - th) * rho(0) + mu * mu * psi0 / (4 * math.pi * G)) / th; M = 4 * math.pi / 3 * N * r ** 3; psi = psi0 - 2 * math.pi * G * (N + rho(0)) / 3 * r * r; out = []
    while r < rmax and psi > 0:
        n, g, f = der(r, M, psi); out.append((r, M, psi, n, g, f))
        if n < 0: break
        rm = r + dr / 2; n2, g2, _ = der(rm, M + 2 * math.pi * r * r * n * dr, psi - g * dr / 2); M += 4 * math.pi * rm * rm * max(n2, 0) * dr; psi -= g2 * dr; r += dr
    return np.array(out)
def outer(R, psi, f, mu, th, a0, rmax=4., dr=.004):
    """no charge outside: +1 the clock turns up again (edge too far in), -1 it falls through nought (too far out)"""
    r, F = R, R * R * f
    while r < rmax:
        S = mu * max(psi, 0) / a0; t = F / (r * r); u1 = float(np.interp(S * S / (2 * th), _q, _u)); uc = u1 * u1 / (1 + u1); u = t / (1 - th - t) if t < 1 - th else 1e9
        if u >= uc: c = t + th * uc; u = (c - 1 + math.sqrt((1 - c) ** 2 + 4 * th * c)) / (2 * th); u = t / (1 - t) if u >= u1 else u
        w = 1. if u < uc else (u1 - u) / (u1 - uc) if u < u1 else 0.; psi -= a0 * u * dr; F -= mu * mu * w * max(psi, 0) * r * r / a0 * dr; r += dr
        if psi <= 0: return -1
        if F <= 0: return 1
    return 1
def rest(mu, th, a0, M300, rcg, fgas=.17, Rg=1.):
    """the halo of the term with lens mass M300 inside 300 kpc: dict as cxc3_lib.halo"""
    k0 = Rg / rcg - math.atan(Rg / rcg); lo, hi = .3, 40.; Mg = fgas * 1.3 * M300; H = None
    for it in range(34):
        p0 = math.sqrt(lo * hi)
        for _ in range(3 if it < 6 else 2):
            c = Mg / k0; gm = lambda r: c * (min(r, Rg) / rcg - math.atan(min(r, Rg) / rcg)); rho = lambda r: c / (4 * math.pi * rcg ** 3) / (1 + (r / rcg) ** 2) if r < Rg else 0.; o = inner(p0, mu, th, a0, gm, rho); a, b = len(o) // 4, len(o) - 1
            if outer(o[b, 0], max(o[b, 2], 0), o[b, 5], mu, th, a0) < 0:
                while b - a > 1: m = (a + b) // 2; a, b = (m, b) if outer(o[m, 0], o[m, 2], o[m, 5], mu, th, a0) > 0 else (a, m)
            Mc = o[a, 1]; new = fgas * Mc; done = abs(new / Mg - 1) < 1e-4; Mg = new
            if done: break
        r = np.linspace(0, max(o[a, 0], Rg), 6001); rm = .5 * (r[1:] + r[:-1]); vol = 4 * np.pi / 3 * (r[1:] ** 3 - r[:-1] ** 3); Mr = np.interp(r, np.r_[0, o[:a + 1, 0]], np.r_[0, o[:a + 1, 1]]); H = dict(r=rm, vol=vol, rho=np.diff(Mr) / vol, rhog=np.where(rm < Rg, 1 / (1 + (rm / rcg) ** 2), 0.), R=float(o[a, 0]), Mc=float(Mc), Mg=float(fgas * Mc), psi0=p0, n=1.); H["rhog"] *= H["Mg"] / (H["rhog"] * vol).sum()
        lo, hi = (p0, hi) if L.lensmass(H) < M300 else (lo, p0)
        if hi / lo - 1 < 1e-4: break
    M = np.r_[0, np.cumsum((H["rho"] + H["rhog"]) * H["vol"])]; g = np.zeros(6001); g[1:] = G * M[1:] / r[1:] ** 2; Pg = np.r_[np.cumsum((H["rhog"] * .5 * (g[1:] + g[:-1]) * r[1])[::-1])[::-1], 0.]; H.update(Pg=.5 * (Pg[1:] + Pg[:-1]), h=np.zeros(6000), K=1e-4, psi=np.interp(r, o[:a + 1, 0], o[:a + 1, 2]), push=np.interp(r, o[:a + 1, 0], o[:a + 1, 4]), redge=r, stiff=float(np.interp(1, [0, 1], [0, 1]))); return H
def halo(mu, th, foot, i, fgas=.17, ml=1.):
    p = BIG + "/halo_mu%g_th%g_%s_%d_g%g_m%g.npz" % (mu, th, foot, i, fgas, ml)
    if not os.path.exists(p): H = rest(mu, th, A0[foot], ml * ML[i], (.15, .10)[i], fgas); np.savez(p + ".%d.npz" % os.getpid(), **H); os.replace(p + ".%d.npz" % os.getpid(), p)
    z = np.load(p); return {k: (float(z[k]) if z[k].ndim == 0 else z[k]) for k in z.files}
def spread(H, h):
    """the same halo with its mass spread over half a cell in and out, so that the thin outer layer does not fall between the places of the grid"""
    r = np.r_[0, np.cumsum(np.full(6000, H["r"][1] - H["r"][0]))]; M = np.r_[0, np.cumsum(H["rho"] * H["vol"])]; q = H["r"]; up, dn = q + h, np.maximum(q - h, 0); H = dict(H); H["rho"] = (np.interp(up, r, M) - np.interp(dn, r, M)) / (4 * np.pi / 3 * (up ** 3 - dn ** 3)); return H
# ---------------------------------------------------------------- the collision
class Soft(L.Sim):
    """the clock's own push in place of a pressure. clk = (mu, theta, a0), or None: CXC2's clock (push = grad of 2 K N, the check (c))"""
    def __init__(s, halos, box, dx, clk, mg, q=6):
        s.clk, s.psi, s.q, s.worst = clk, None, q, 0.; halos = [(dict(H, K=H["K"] * 1e-3) if clk is None else H, x, v) for H, x, v in halos]
        if clk: C.table(d_(clk[1]))
        super().__init__(halos, box, dx, "clock", G, mg)
    def force(s):
        super().force(); N = s.N; sh = s.sh
        if s.psi is None: s.psi, s.nu, s.w, s.gc = np.zeros(N, np.float32), np.ones(N, np.float32), np.ones(N, np.float32), np.empty(3 * N, np.float32); first = True
        else: first = False
        if s.clk is None: s.psi[:] = 2e3 * s.fl[0][0][4 * N:] ; res = 0.
        else:
            mu, th, a0 = s.clk; b = (4 * np.pi * G * s.rc).astype(np.float32)
            if first: s.psi[:] = b / mu ** 2 * .5
            for k in range(150 if first else 25):
                C.coefs(*sh, f_(s.dx), P(s.psi), f_(mu), f_(th), f_(a0), f_(1. if first and k == 0 else .6), P(s.nu), P(s.w)); res = C.relax(*sh, f_(s.dx), P(s.psi), P(b), P(s.nu), P(s.w), f_(mu), f_(1.45), s.q)
                if k >= (20 if first else 1) and res < (.004 if first else .01): break
        s.res = res; s.worst = max(s.worst, res); C.minusgrad(*sh, P(s.psi), f_(s.dx), P(s.g), P(s.gc))
    def step(s, cfl=.5, dtmax=.01):
        U, m, g, rf, pf = s.fl[0]; V, mV, gV, rV, pV = s.fl[-1]; r = U[:s.N]; ok = r > 1e-3 * r.max(); cs = float(np.sqrt(np.max(s.psi[ok]))) if ok.any() else 1.; sp = max(L._L.speed(n_(s.N), P(U), m, f_(g), f_(rf), f_(pf)) + 1.0 * cs, L._L.speed(n_(s.N), P(V), mV, f_(gV), f_(rV), f_(pV))); dt = min(cfl * 1.7 * s.dx / sp, dtmax); h = .5 * dt
        for (U, m, g, rf, pf), a in zip(s.fl, (s.gc, s.g)): L._L.kick(n_(s.N), P(U), P(a), m, f_(rf), f_(h))
        s.v += s.a * h; s.x += s.v * dt
        for U, m, g, rf, pf in s.fl: L._L.step(*s.sh, P(U), m, f_(g), f_(rf), f_(pf), f_(dt / s.dx), P(s.W))
        s.force()
        for (U, m, g, rf, pf), a in zip(s.fl, (s.gc, s.g)): L._L.kick(n_(s.N), P(U), P(a), m, f_(rf), f_(h))
        s.v += s.a * h; s.t += dt; s.n += 1; return dt
def peaks(m, dx, frac=.1):
    """CXC1's: every cell above its eight neighbours and above a tenth of the highest"""
    a = m[1:-1, 1:-1]; ok = a > frac * m.max(); out = []
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            if i or j: ok &= a > m[1 + i:m.shape[0] - 1 + i, 1 + j:m.shape[1] - 1 + j]
    for i, j in np.argwhere(ok) + 1:
        q = []
        for lo, mi, hi in ((m[i - 1, j], m[i, j], m[i + 1, j]), (m[i, j - 1], m[i, j], m[i, j + 1])): c = lo - 2 * mi + hi; q.append(.5 * (lo - hi) / c if c < 0 else 0.)
        out.append(((i + q[0] + .5 - m.shape[0] / 2) * dx, (j + q[1] + .5 - m.shape[1] / 2) * dx))
    return out
def look(S):
    """CXC2's look() on the processor"""
    sh, dx = S.sh, S.dx; x = S.x[:, :2]; tot = S.tot.reshape(sh).sum(2, dtype=float) * dx; g = S.fl[-1][0][:S.N].reshape(sh).astype(float); sm = lambda m, q: gaussian_filter(m, q / dx, mode="constant"); XX, Y = np.meshgrid(*[(np.arange(k) + .5 - k / 2) * dx for k in sh[:2]], indexing="ij"); px = peaks(sm((g * g).sum(2) * dx, .03), dx); near = lambda Q, p: min(Q, key=lambda q: math.hypot(q[0] - p[0], q[1] - p[1])); gas = [near(px, p) for p in x]; e = (x[1] - x[0]) / np.linalg.norm(x[1] - x[0]); at = [x[0] + X.GASAT[0] * e, x[1] - X.GASAT[1] * e]
    out = dict(gal=x.tolist(), gas=[list(map(float, p)) for p in gas], s=[float(math.hypot(p[0] - q[0], p[1] - q[1])) for p, q in zip(x, gas)], maps={}, npeaks_gas=len(px), m300=[float(tot[np.hypot(XX - p[0], Y - p[1]) < .3].sum() * dx ** 2) for p in x])
    for sig in (0., .05, .1):
        t = sm(tot, sig) if sig else tot; v = []
        for p in (x[0], x[1], gas[0], gas[1], at[0], at[1]): w = sum((np.hypot(XX + a * dx - p[0], Y + b * dx - p[1]) < .1) for a in (-.375, -.125, .125, .375) for b in (-.375, -.125, .125, .375)) / 16.; v.append(float((t * w).sum() / w.sum()))
        pl = peaks(sm(tot, max(sig, .05)), dx); lens = [near(pl, p) for p in x]; out["maps"]["%d" % (1000 * sig)] = dict(k=v, d=[float(math.hypot(p[0] - q[0], p[1] - q[1])) for p, q in zip(x, lens)], npeaks=len(pl))
    return out, tot
def pair(s):
    """the two halos of a case and the largest edge"""
    if s["kind"] in ("local", "twin"): H = [L.halo_lens(1., s["R"], s["ml"] * m, rc, fgas=s["fgas"]) for m, rc in zip(ML, (.15, .10))]; return H, s["R"]
    H = [halo(s["mu"], s["th"], s["foot"], i, s["fgas"], s["ml"]) for i in (0, 1)]; return H, max(h["R"] for h in H)
def one(s, vf):
    """one collision; stops where the galaxies, moving apart, pass the distance of the scene"""
    (A, B), R = pair(s); dx = (.03 if R >= .42 else .026) * s["dx"]; MA, MB = A["Mc"] + A["Mg"], B["Mc"] + B["Mg"]; M = MA + MB; b = s["b"]; dist = 2.; e = 1.; v0 = vf * math.sqrt(2 * G * M / math.hypot(dist, b)); half = max(dist * MA / M, dist * MB / M) + e + .3; box = (2 * half, 2 * (e + b * max(MA, MB) / M + .3), 2 * (e + .3))
    if s["kind"] == "soft": A, B = spread(A, dx / 2), spread(B, dx / 2)
    ha = (A, (-dist * MB / M, -b * MB / M, 0.), (v0 * MB / M, 0., 0.)); hb = (B, (dist * MA / M, b * MA / M, 0.), (-v0 * MA / M, 0., 0.)); S = L.Sim([ha, hb], box, dx, "bodies", G, s["m"]) if s["kind"] == "twin" else Soft([ha, hb], box, dx, (s["mu"], s["th"], A0[s["foot"]]) if s["kind"] == "soft" else None, s["m"]); dmin, tp, top, vp = 9e9, 0., 0., 0.
    while S.n < 4000 and S.t < 5:
        S.step(); w = S.x[1] - S.x[0]; q = float(np.linalg.norm(w)); v = float(w @ (S.v[1] - S.v[0]) / q)
        if q < dmin: dmin, tp, top, vp = q, S.t, 0., float(np.linalg.norm(S.v[1] - S.v[0]))
        else: top = max(top, q)
        if S.t > tp and q > dmin + .05 and dmin < .6:
            m, p = S.totals(); k = dict(near=dmin, vp=vp, v0=v0, dx=dx, steps=S.n, kept=float(m / S.M0), mom=float(np.abs(p - S.p0).max() / (MA * MB / M * v0)), res=float(getattr(S, "worst", 0.)), t=(S.t - tp) * GYR)
            if q >= DIST: return dict(k, S=S, v=v, sep=q)
            if v < 0: return dict(k, S=None, top=top)
    return dict(S=None, top=top, near=dmin, vp=vp, v0=v0, dx=dx, steps=S.n)
def do(name, s, save=False):
    """tune the start until the galaxies move apart at s['v']; every try inside the published speeds is read"""
    t0 = time.time(); want = s["v"] / 1000.; tried, reads, lo, hi = [], [], None, None; R = pair(s)[1]; vf = s.get("vf") or float(np.interp(R, (.3, .35, .5, .7), (3.4, 3.2, 2.68, 1.82) if s["b"] >= .3 else (4.4, 4.1, 3.0, 1.89))) * (1. if want < 3.5 else float(np.interp(R, (.35, .5, .7), (1.2, 1.24, 1.38)))) * (1. if s["kind"] != "twin" else .56); hit = None
    for it in range(9):
        r = one(s, vf); v = r["v"] if r["S"] else -1.; tried.append((vf, v if r["S"] else -r["top"]))
        if r["S"] and VLO <= v <= VHI or r["S"] and s["kind"] in ("twin", "local") and abs(v / want - 1) <= TOL:
            q, tot = look(r["S"]); o = dict(vf=vf, v=1000 * v, sep=1000 * r["sep"], near=1000 * r["near"], v_pass=1000 * r["vp"], **{k: r[k] for k in ("t", "kept", "mom", "res", "steps", "dx")}, scene=True, set=s, **q); o["score"] = {n: X.score(o, *a) for n, a in dict(main=("50",), sm0=("0",), sm100=("100",), place=("50", X.EF, True)).items()}; reads.append(o)
            if save: np.savez_compressed(BIG + "/map_%s.npz" % name, mass=tot.astype(np.float32), gal=np.array(q["gal"]), gas=np.array(q["gas"]), dx=r["dx"])
        if r["S"] and abs(v / want - 1) <= TOL: hit = it; break
        if v < want: lo = vf if lo is None else max(lo, vf)
        else: hi = vf if hi is None else min(hi, vf)
        if lo is not None and lo >= X.VFMAX or hi is not None and hi <= .23: break
        good = sorted((p for p in tried if p[1] > 0), key=lambda p: abs(p[1] - want))[:2]
        if v < 0 and not good: new = 1.15 * vf
        elif len(good) == 1: new = math.sqrt(max(.05, good[0][0] ** 2 + (want ** 2 - good[0][1] ** 2) / (r["v0"] / vf) ** 2 * .5))
        else: (a, va), (b, vb) = good; new = math.sqrt(max(.05, a * a + (want ** 2 - va ** 2) * (b * b - a * a) / (vb ** 2 - va ** 2))) if abs(vb - va) > 1e-3 else 1.1 * a
        if lo is not None and hi is not None and not lo < new < hi: new = .5 * (lo + hi)
        elif lo is not None and hi is None and new <= lo: new = 1.1 * lo
        elif hi is not None and lo is None and new >= hi: new = .9 * hi
        vf = min(new, X.VFMAX)
    o = dict(name=name, set=s, tried=tried, hit=hit, reads=reads, seconds=round(time.time() - t0)); json.dump(o, open(BIG + "/cases/%s.json" % name, "w"), default=float); return line(o)
def line(o):
    h = "%-34s" % o["name"]; t = " ".join("%.2f:%.2f" % tuple(q) for q in o["tried"])
    if not o["reads"]: return h + " NO SCENE (tried %s)" % t
    r = []
    for q in o["reads"]: z = q["score"]["main"]; k = q["maps"]["50"]["k"]; u = 31.; r.append("%4.0f km/s: " % q["v"] + ("no reading, gas lags %.0f %.0f" % (1000 * q["s"][0], 1000 * q["s"][1]) if not z else "chi2 %.1f (mass %.1f, peaks %.1f) %s, galaxy less gas %+.2f %+.2f, lags %.2f %.2f, gas lags %.0f %.0f, passed %.0f kpc at %.0f km/s, start x%.2f, mass %.3f, momentum %.3f, residue %.3f" % (z["c"], z["mass"], z["peaks"], z["word"], (k[0] - k[2]) / u, (k[1] - k[3]) / u, *z["f"], 1000 * q["s"][0], 1000 * q["s"][1], q["near"], q["v_pass"], q["vf"], q["kept"], q["mom"], q["res"])))
    return h + " " + "\n".join((" " * 35 if i else "") + a for i, a in enumerate(r)) + " | %d s" % o["seconds"]
def spec():
    r = {}; base = dict(kind="soft", m=.015, dx=1., fgas=.17, ml=1., vote=True)
    def add(mu, th, foot, b, v, name=None, **k): r[name or "mu%g_th%g_%s_b%d_v%d" % (mu, th, foot, 1000 * b, v)] = dict(base, mu=mu, th=th, foot=foot, b=b, v=v, **k)
    for b in (.3, 0., .15):
        for foot in A0:
            for mu in (5., 8., 3.5, 6.3):
                for v in (2700, 4740): add(mu, .5, foot, b, v)
            if b == .3:
                for mu, th in ((10., .5), (5., .8), (8., .8)):
                    for v in (2700, 4740): add(mu, th, foot, b, v)
    return r
def rows(at, tag):
    """the rows of FRAGILE at one case"""
    s = dict(at, vote=False); return {"%s_%s" % (tag, k): dict(s, **a) for k, a in dict(finer=dict(dx=1 / 1.5), gal3e12=dict(m=.03), gas12=dict(fgas=.12), gas22=dict(fgas=.22), light=dict(ml=.8)).items()}
def controls():
    r = {}
    for b, v1, v2 in ((.3, 2.68, 1.58), (0., 3.03, 1.67)): r["local_b%d" % (1000 * b)] = dict(kind="local", R=.5, b=b, v=2700, m=.015, dx=1., fgas=.17, ml=1., vf=v1, vote=False); r["twin_b%d" % (1000 * b)] = dict(kind="twin", R=.5, b=b, v=2700, m=0., dx=1., fgas=.17, ml=1., vf=v2, vote=False)
    return r
def load(): return {f[:-5]: json.load(open(BIG + "/cases/" + f)) for f in sorted(os.listdir(BIG + "/cases")) if f.endswith(".json")}
def _go(a):
    os.nice(3)
    try: return do(*a)
    except Exception as e: import traceback; return "FAILED %s: %s" % (a[0], traceback.format_exc()[-600:])
def many(sp, n):
    from multiprocessing import Pool; have = load(); todo = [(k, s) for k, s in sp.items() if k not in have]
    with Pool(n, maxtasksperchild=1) as p:
        for i, t in enumerate(p.imap_unordered(_go, todo, chunksize=1)): print("%d/%d %s" % (i + 1, len(todo), t), flush=True)
if __name__ == "__main__":
    A = sys.argv[1:]
    LG = []; END = "CXC4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
    def out(x=""): print(x, flush=True); LG.append(x)
    if A[0] == "run": sp = dict(controls(), **spec()); many({k: s for k, s in sp.items() if len(A) < 3 or A[2] in k}, int(A[1]))
    if A[0] == "checks":
        bad = 0
        for mu, foot in ((5., "canonical"), (8., "canonical"), (3.5, "alt")):
            for i in (0, 1):
                H = halo(mu, .5, foot, i); dx = .03 if H["R"] >= .42 else .026; S = Soft([(spread(H, dx / 2), (0.,) * 3, (0.,) * 3)], (2.6,) * 3, dx, (mu, .5, A0[foot]), .015); sh = S.sh; Y = [(np.arange(n) + .5 - n / 2) * dx for n in sh]; r = np.sqrt(Y[0][:, None, None] ** 2 + Y[1][None, :, None] ** 2 + Y[2][None, None] ** 2).ravel(); q = (S.gc - S.g).reshape(3, -1); pr = (q[0] * np.repeat(Y[0], sh[1] * sh[2]) + q[1] * np.tile(np.repeat(Y[1], sh[2]), sh[0]) + q[2] * np.tile(Y[2], sh[0] * sh[1])) / r; at = np.arange(.1, H["R"] - dx, .025); e = [float(pr[np.abs(r - a) < dx / 3].mean() / np.interp(a, H["redge"], H["push"]) - 1) for a in at]; ok = max(map(abs, e)) < .05; bad += not ok
                out(("PASS " if ok else "FAIL ") + f"(a) {foot} mu {mu:g}, half {i + 1}, edge {H['R']:.3f} Mpc, cold mass {H['Mc']:.2f}e14: push on the grid against the round solution, 100 kpc to the edge: " + " ".join(f"{x:+.3f}" for x in e) + f"; residue {S.res:.4f}")
                XX = np.hypot(*np.meshgrid(Y[0], Y[1], indexing="ij")) < .3; lens = lambda: float((S.rc + S.fl[-1][0][:S.N]).reshape(sh).sum(2, dtype=float)[XX].sum() * dx ** 3); l0 = lens(); far = 0.
                while S.t * GYR < .9: S.step(); far = max(far, abs(lens() / l0 - 1))
                ok = far < .10; bad += not ok; out(("PASS " if ok else "FAIL ") + f"(b) the same halo alone for 0.9 Gyr: lens mass inside 300 kpc never off by more than {100 * far:.1f} per cent; mass {S.totals()[0] / S.M0:.4f}; worst residue {S.worst:.4f}")
        D = load()
        for k, w in (("local_b300", 257.), ("local_b0", 452.)): z = min((q for q in D[k]["reads"]), key=lambda q: abs(q["v"] - 2700)); c = z["score"]["main"]["c"]; ok = abs(c / w - 1) < .25; bad += not ok; out(("PASS " if ok else "FAIL ") + f"(c) CXC2's clock in this program, {k}: {c:.0f} at {z['v']:.0f} km/s, CXC2 has {w:.0f}")
        for k in ("twin_b300", "twin_b0"): z = min((q for q in D[k]["reads"]), key=lambda q: abs(q["v"] - 2700)); c = z["score"]["main"]; ok = c["word"] == "WINDOW"; bad += not ok; out(("PASS " if ok else "FAIL ") + f"(d) crossing streams, {k}: {c['c']:.1f} {c['word']} at {z['v']:.0f} km/s")
        out("ALL PASS" if not bad else "%d FAIL" % bad); out(END); open(HERE + "/cxc4_checks.out", "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)
    if A[0] in ("rows", "grade"):
        D = load(); SP = spec(); rd = lambda k: [q for q in D.get(k, {}).get("reads", []) if q["score"]["main"]]; best = {}
        for f in A0: v = [(q["score"]["main"]["c"], k, q) for k, s in SP.items() if s["foot"] == f for q in rd(k)]; best[f] = min(v, key=lambda x: x[0]) if v else None
        R = {}
        for f in A0:
            if best[f]: q = best[f][2]; R.update(rows(dict(q["set"], v=min((2700, 4740), key=lambda v: abs(v - q["v"])), vf=q["vf"]), "kind_" + f))
            z = rd("mu5_th0.5_%s_b300_v2700" % f); R.update(rows(dict(SP["mu5_th0.5_%s_b300_v2700" % f], vf=z[-1]["vf"]), "mu5_" + f) if z else {})
        if A[0] == "rows": many(R, int(A[1]))
    if A[0] == "grade":
        MUT = "MUTATE" in A; T = json.load(open(HERE + "/cxc4_galaxies.json")) if os.path.exists(HERE + "/cxc4_galaxies.json") else {}; ALLQ = [q for o in D.values() for q in o["reads"]]; out("controls"); [out("  " + line(D[k])) for k in controls() if k in D]; W = {}
        for f in A0:
            C_ = [k for k, s in SP.items() if s["foot"] == f]; out(f"\n{f}: {sum(k in D for k in C_)} of {len(C_)} cases run"); [out("  " + line(D[k])) for k in C_ if k in D]; V = {k: rd(k) for k in C_}; n = sum(bool(v) for v in V.values()); allw = [q["score"]["main"]["word"] for v in V.values() for q in v]
            if MUT: allw = [q["score"]["main"]["word"] for k in ("twin_b300", "twin_b0") for q in rd(k)]
            live = lambda k: any(T.get(f, {}).get(sky, {}).get("%g" % SP[k]["mu"], 9) < 3 for sky in T.get(f, {})) and SP[k]["th"] == .5; win = [k for k in C_ for q in V[k] if q["score"]["main"]["word"] == "WINDOW" and live(k)]
            w = "NOT EVALUABLE" if n * 2 < len(C_) else "WINDOW SHUT" if allw and set(allw) == {"SHUT"} else "WINDOW STAYS" if win or MUT and "WINDOW" in allw else "CANNOT TELL"; W[f] = w; c, k, q = best[f]; out(f"  {n} of {len(C_)} cases have a reading, {sum(len(v) for v in V.values())} readings; misfit {c:.1f} to {max(q['score']['main']['c'] for v in V.values() for q in v):.0f}, mass part {min(q['score']['main']['mass'] for v in V.values() for q in v):.1f} at the least"); out(f"  kindest: {k} at {q['v']:.0f} km/s, misfit {c:.1f} (mass {q['score']['main']['mass']:.1f})"); fr = []
            for tag, q0 in (("kind_" + f, q), ("mu5_" + f, (rd("mu5_th0.5_%s_b300_v2700" % f) or [None])[-1])):
                if not q0: continue
                g = {n_2: q0["score"][a] for n_2, a in (("map smoothed by 0", "sm0"), ("map smoothed by 100 kpc", "sm100"), ("mass where the Bullet's gas sits", "place"))}; g.update({n_2[len(tag) + 1:]: min((x["score"]["main"] for x in rd(n_2)), key=lambda z: z["c"]) if rd(n_2) else None for n_2 in R if n_2.startswith(tag)}); out(f"  rows at {'the kindest case' if tag[0] == 'k' else '5 per Mpc, theta 0.5, 300 kpc'}: " + "; ".join(f"{a} " + (f"{z['c']:.0f} (mass {z['mass']:.1f}) {z['word']}" if z else "no reading") for a, z in g.items())); fr += [a for a, z in g.items() if z and z["word"] != q0["score"]["main"]["word"]] if tag[0] == "k" else []
            out("  all readings with the mass where the Bullet's gas sits: least misfit %.1f, least mass part %.1f" % (min(q["score"]["place"]["c"] for v in V.values() for q in v), min(q["score"]["place"]["mass"] for v in V.values() for q in v)))
            for mu in (3.5, 5., 6.3, 8., 10.): z = [q["score"]["main"]["c"] for k in C_ if SP[k]["mu"] == mu and SP[k]["th"] == .5 for q in V[k]]; out(f"  {mu:g} per Mpc: Bullet's misfit {min(z):.0f} to {max(z):.0f}" + "".join(f"; lone galaxies, {sky}: {T[f][sky]['%g' % mu]:.1f} errors" for sky in T.get(f, {})) if z else f"  {mu:g} per Mpc: no reading")
            out(f"  WORD {f}: {w}" + (", FRAGILE (" + "; ".join(fr) + ")" if fr else ", no row turns it"))
        out(f"\nmass kept to {max(abs(q['kept'] - 1) for q in ALLQ):.4f}, momentum to {max(q['mom'] for q in ALLQ):.4f} of one half's, residue of the hold equation at most {max(q['res'] for q in ALLQ):.4f}"); bad = max(abs(q["kept"] - 1) for q in ALLQ) > .02 or max(q["mom"] for q in ALLQ) > .02 or max(q["res"] for q in ALLQ) > .02; out("(e) " + ("FAIL" if bad else "PASS")); out(END); open(HERE + "/cxc4_grade%s.out" % ("_MUTATE" if MUT else ""), "w").write("\n".join(LG) + "\n"); json.dump({f: dict(word=W[f], kindest=best[f][1], c=best[f][0]) for f in A0}, open(HERE + "/cxc4_grade.json", "w")) if not MUT else None; sys.exit(1 if MUT and "WINDOW STAYS" in W.values() else 0)
