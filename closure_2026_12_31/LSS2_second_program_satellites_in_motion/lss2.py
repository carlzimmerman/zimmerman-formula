"""LSS2: small satellites in a settled host under LTF1's RULES.md, an independent second program. Written from RULES.md and
SSF1's frozen page with its addendum; no line of LTF1's second program is used. Fits nothing.

    python3 -B lss2.py SET NAME WHERE GYR [key=value ...]

SET    P or J (the two sets of the rules), N (set P with meetings off: every bit stays G), O (ordinary cold matter)
WHERE  alone or host
keys   dt=0.2 (Myr)  draw=1  body=T|R  ncold=40000  L=4  quiet=1  move=0.5|0.25  out=FILE.json  look=0.1 (Gyr)

Everything is taken about the middle of ALL bits. Pull: mass inside each bit's own distance, plus harmonics l = 1..L from
rings of equal bit count. Push: the exact slope of F, solved in the same harmonics on a grid of spheres; the round part
is taken bit by bit. Units kpc, km/s, Msun. Set J's shapes are not written yet (stage c).
LSS2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, re, sys, json, math, time
import numpy as np
from scipy.spatial import cKDTree
ME = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(ME))
G, A0, GYR = 4.30197e-6, 3490.54, 1.022712
D0, EPS, B, KMEET = 0.0740741, 0.003, 0.0752, 2.0889e-5; E1 = D0 / (1 - D0)
STAR, CG, CC, CX = 0, 1, 2, 3
LIST = os.environ.get("LSS2_LIST") or ROOT + "/closure_2026_12_24/SDR1_satellites_under_the_drag/sdr1_list.out"      # the queue runs a copy of this file from another folder and says where the list is
PAT = re.compile(r"^(\S+)\s+(\S+)\s+Rh ([\d.]+) kpc, spread ([\d.]+) \+- ([\d.]+), stars ([\d.e+]+) Msun, now at (\d+) kpc, orbit without drag (\d+) to (\d+)")


def sats():
    z = {}
    for l in open(LIST):
        m = PAT.match(l)
        if m: z[m.group(1)] = dict(kind=m.group(2), Rh=float(m.group(3)), spread=float(m.group(4)), err=float(m.group(5)), stars=float(m.group(6)), near=float(m.group(8)), far=min(float(m.group(9)), 300.))
    return z


# ---------------------------------------------------------------- the law (RULES section 2)
def E_of_D(D):
    D = np.asarray(D, float); q = 1 + EPS - D; root = (-q + np.sqrt(q * q + 4 * EPS * D)) / (2 * EPS)
    return np.where(D <= D0, 0., np.minimum((D - D0) / EPS, root))


def wall(D):
    t = np.clip(2 * np.asarray(D, float) / D0 - 1, 0, 1); return 12 * B * t * (1 - t) / D0


def U_of_D(D):
    """the integral of E from 0 to D"""
    D = np.asarray(D, float); E = E_of_D(D); soft = E * D - E + np.log1p(E) - EPS * E * E / 2; soft1 = E1 * (D0 + EPS * E1) - E1 + math.log1p(E1) - EPS * E1 * E1 / 2
    return np.where(D <= D0, 0., np.where(E <= E1, (D - D0)**2 / (2 * EPS), EPS * E1 * E1 / 2 + soft - soft1))


def S_of_D(D):
    t = np.clip(2 * np.asarray(D, float) / D0 - 1, 0, 1); return t * t * (3 - 2 * t)


def solve_E(g):
    """E with E - D = g and D = max(D0, E/(1+E)) + eps E (section 5); g = the pull of the ordinary matter over a0"""
    lo = np.zeros_like(g); hi = 10 + 10 * g
    for _ in range(80):
        mid = .5 * (lo + hi); f = mid - np.maximum(D0, mid / (1 + mid)) - EPS * mid - g
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return .5 * (lo + hi)


def outward(f, r):
    """integral of f from each r to the last r"""
    return np.concatenate([np.cumsum((.5 * (f[1:] + f[:-1]) * np.diff(r))[::-1])[::-1], [0.]])


# ---------------------------------------------------------------- harmonics l = 1..L as polynomials of the direction
def _df(n):
    r = 1.
    while n > 1: r *= n; n -= 2
    return r


def _sph(p):
    return 0. if any(k % 2 for k in p) else 4 * math.pi * _df(p[0] - 1) * _df(p[1] - 1) * _df(p[2] - 1) / _df(sum(p) + 1)


def _kernel():
    """compile lss2_kernel.c once (beside the system's temporary files, named by the hash of its text) and load it; None if that cannot be done or LSS2_NOKERNEL is set"""
    import ctypes, hashlib, subprocess, tempfile
    if os.environ.get("LSS2_NOKERNEL"): return None
    try:
        src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "lss2_kernel.c"); so = os.path.join(tempfile.gettempdir(), "lss2_kernel_%s.so" % hashlib.sha256(open(src, "rb").read()).hexdigest()[:16])
        if not os.path.exists(so): tmp = "%s.%d" % (so, os.getpid()); subprocess.run(["cc", "-O3", "-fPIC", "-shared", "-o", tmp, src, "-lm"], check=True, capture_output=True); os.replace(tmp, so)
        lib = ctypes.CDLL(so)
    except Exception: return None
    nd = np.ctypeslib.ndpointer; dp, ip, lp, bp = (nd(t_, flags="C") for t_ in (np.float64, np.int32, np.int64, np.uint8)); i64, ci, cd = ctypes.c_int64, ctypes.c_int, ctypes.c_double
    lib.k_harm.argtypes = [i64, ci, ci, ci, dp, dp, cd, ip, ip, ip, ip, ip, dp, ip, dp, dp, dp, dp, dp, dp]
    lib.k_pull.argtypes = [i64, ci, ci, lp, dp, dp, dp, dp, dp, dp, ip, cd, dp, dp, dp, dp]
    lib.k_nodes.argtypes = [i64, ci, ci, lp, bp, dp, dp, dp, dp, ip, i64, dp, lp, dp, dp, dp, dp, dp]
    lib.k_back.argtypes = [i64, ci, ci, bp, dp, dp, dp, dp, ip, lp, dp, dp, dp, dp, dp, dp, dp, dp]
    lib.k_shapes.argtypes = [i64, ci, dp, dp, lp, bp, dp, bp, cd, dp, dp, dp, dp, dp]
    for f in (lib.k_harm, lib.k_pull, lib.k_nodes, lib.k_back, lib.k_shapes): f.restype = None
    return lib


KERN = _kernel()
NOTAB = (0,) + (np.zeros(1, np.int32),) * 5 + (np.zeros(1),) + (np.zeros(1, np.int32),)


class Harm:
    """an orthonormal set of real harmonics for each l, built as harmonic polynomials; any such set gives the same sums"""
    def __init__(s, L=4, nth=10, nph=20):
        ex, blocks, lk = [], [], []
        for l in range(1, L + 1):
            e = [(a, b, l - a - b) for a in range(l, -1, -1) for b in range(l - a, -1, -1)]
            lo = [(a, b, l - 2 - a - b) for a in range(l - 2, -1, -1) for b in range(l - 2 - a, -1, -1)] if l >= 2 else []
            Lap = np.zeros((len(lo), len(e)))
            for j, p in enumerate(e):
                for ax in range(3):
                    if p[ax] >= 2:
                        t = list(p); t[ax] -= 2; Lap[lo.index(tuple(t)), j] += p[ax] * (p[ax] - 1)
            Bn = np.linalg.svd(Lap)[2][len(lo):].T if lo else np.eye(len(e))
            Gm = np.array([[_sph(tuple(int(v) for v in np.add(p, q))) for q in e] for p in e])
            blocks.append(Bn @ np.linalg.inv(np.linalg.cholesky(Bn.T @ Gm @ Bn)).T); ex += e; lk += [l] * (2 * l + 1)
        s.L, s.K = L, len(lk); s.lk = np.array(lk, float); ex = np.array(ex); s.ea, s.eb, s.ec = ex[:, 0], ex[:, 1], ex[:, 2]
        s.C = np.zeros((len(ex), s.K)); i = j = 0
        for b in blocks: s.C[i:i + b.shape[0], j:j + b.shape[1]] = b; i += b.shape[0]; j += b.shape[1]
        mu, wm = np.polynomial.legendre.leggauss(nth); ph = (np.arange(nph) + .5) * 2 * math.pi / nph; st = np.sqrt(1 - mu * mu)
        s.nq = np.stack([np.outer(st, np.cos(ph)).ravel(), np.outer(st, np.sin(ph)).ravel(), np.repeat(mu, nph)], 1); s.wq = np.repeat(wm, nph) * 2 * math.pi / nph
        s.Yq, s.Tq = s.ev(s.nq); s.Tqc = np.ascontiguousarray(s.Tq.transpose(0, 2, 1).reshape(-1, s.K)); i32 = lambda v: np.ascontiguousarray(v, np.int32); off = np.concatenate([[0], np.cumsum([(l + 1) * (l + 2) // 2 for l in range(1, L + 1)])])
        s.tab = (len(ex), i32(s.ea), i32(s.eb), i32(s.ec), i32([off[l - 1] for l in lk]), i32([off[l] for l in lk]), np.ascontiguousarray(s.C), i32(lk))   # for the compiled kernel

    def ev(s, n):
        """Y (N, K) and r grad Y (N, K, 3) at unit vectors n"""
        pw = np.ones((s.L + 1, len(n), 3))
        for k in range(1, s.L + 1): pw[k] = pw[k - 1] * n
        X, Y_, Z = pw[s.ea, :, 0], pw[s.eb, :, 1], pw[s.ec, :, 2]; Y = (X * Y_ * Z).T @ s.C
        g = np.stack([(s.ea[:, None] * pw[np.maximum(s.ea - 1, 0), :, 0] * Y_ * Z).T @ s.C, (s.eb[:, None] * X * pw[np.maximum(s.eb - 1, 0), :, 1] * Z).T @ s.C,
                      (s.ec[:, None] * X * Y_ * pw[np.maximum(s.ec - 1, 0), :, 2]).T @ s.C], -1)
        return Y, g - (s.lk * Y)[:, :, None] * n[:, None, :]


# ---------------------------------------------------------------- the host
class Host:
    """6.6e10 Msun, Hernquist of scale 3 kpc; settled charge on the law to its edge; loose beyond, straight to 20 times at 300 kpc"""
    def __init__(s):
        R = np.geomspace(1e-3, 3000., 12000); s.R = R; ms = 6.6e10 * (R / (R + 3.))**2; g = G * ms / (R**2 * A0)
        mc = (solve_E(g) - g) * A0 * R**2 / G; ie = int(np.argmax(g < E1 - (D0 + EPS * E1))); s.edge = float(R[ie]); me = float(mc[ie]); ins = R <= s.edge
        s.Mset = np.where(ins, mc, me); s.Mloose = np.where(ins, 0., (20 * 6.6e10 - me) * np.clip((R - s.edge) / (300. - s.edge), 0, 1)); s.M = ms + s.Mset + s.Mloose
        s.rho = np.gradient(s.Mset + s.Mloose, R) / (4 * math.pi * R * R); s.rho[R > 300.] = 0.
        s.D0h = G * s.Mloose / (R * R * A0); s.Dch = G * s.Mset / (R * R * A0); assert s.D0h.max() < D0     # so a0 E(D_0) on bits in G is nil everywhere
        Et = np.where(R > 300., 0., E_of_D(s.D0h + s.Dch)); s.pushC = A0 * (Et - wall(s.Dch)); s.Hc = outward(s.pushC, R); s.yl = outward(A0 * Et, R)
        f = G * s.M / (R * R); s.phi = -(outward(f, R) + G * s.M[-1] / R[-1]); s.vround = np.sqrt(G * s.M / R)
        s.sig = np.sqrt(outward(s.rho * f, R) / np.maximum(s.rho, 1e-300)); s.sig[s.rho <= 0] = 0.; s.dD0h = np.gradient(s.D0h, R)

    def at(s, tab, R): return np.interp(R, s.R, tab)

    def acc(s, x):
        R = np.sqrt((x * x).sum(-1)); return (-G * np.interp(R, s.R, s.M) / np.maximum(R, 1e-9)**3)[..., None] * x

    def vec(s, tab, x):
        """a field of the host that points outward from its middle, with the size tab(R)"""
        R = np.sqrt((x * x).sum(-1)); return (np.interp(R, s.R, tab) / np.maximum(R, 1e-9))[..., None] * x

    def start(s, far, near):
        pa, pp = np.interp([far, near], s.R, s.phi); return math.sqrt(2 * (pp - pa) / (1 - far * far / (near * near)))


# ---------------------------------------------------------------- the body
class Body:
    def __init__(s, name, kind="P", draw=1, body="T", ncold=40000, nstar=4000, L=4, quiet=True, nb=128, move=None, sab=None):
        z = sats()[name]; s.name, s.z, s.kind, s.Rh, s.L, s.nb = name, z, kind, z["Rh"], L, nb; a = s.Rh / 1.8153; rc = 60 * a; rng = np.random.default_rng(7919 * draw + len(name)); s.rng = rng
        r = np.geomspace(1e-4 * s.Rh, rc, 20000); ms = z["stars"] * (r / (r + a))**2 / (rc / (rc + a))**2; g = G * ms / (r * r * A0)
        mc = np.maximum.accumulate((solve_E(g) - g) * A0 * r * r / G); rend = 4 * s.Rh if body == "T" else float(r[np.argmax(g < E1 - (D0 + EPS * E1))])
        mend = float(np.interp(rend, r, mc)); mc = np.minimum(mc, mend); s.rend, s.mcold = rend, mend
        rs = np.interp(rng.random(nstar) * ms[-1], ms, r); rcold = np.interp((np.arange(ncold) + .5) / ncold * mend, mc, r)
        def dirs(n): q = rng.normal(size=(n, 3)); return q / np.sqrt((q * q).sum(1))[:, None]
        if quiet:                                    # directions evenly spread at every depth, so the bits start without lumps
            pl = 1.32471795724474602596; i = np.arange(ncold); zc = 2 * ((.5 + i / pl) % 1) - 1; ph = 2 * math.pi * ((.5 + i / pl**2) % 1); sc = np.sqrt(1 - zc * zc)
            dc = np.stack([sc * np.cos(ph), sc * np.sin(ph), zc], 1) @ np.linalg.qr(rng.normal(size=(3, 3)))[0]
        else: dc = dirs(ncold)
        mt = ms + mc; f = G * mt / (r * r); psi = outward(f, r) + G * mt[-1] / r[-1]
        def speeds(rad, mtr):                        # isotropic, Jeans, for the bits whose mass inside r is mtr; none above 0.95 of escape
            rho = np.gradient(mtr, r) / (4 * np.pi * r * r) + 1e-300; sig = np.sqrt(outward(rho * f, r) / rho)
            v = rng.normal(size=(len(rad), 3)) * np.interp(rad, r, sig)[:, None]; sp = np.sqrt((v * v).sum(1)); top = .95 * np.sqrt(2 * np.interp(rad, r, psi))
            return v * np.minimum(1., top / np.maximum(sp, 1e-12))[:, None]
        s.x = np.concatenate([rs[:, None] * dirs(nstar), rcold[:, None] * dc]); s.v = np.concatenate([speeds(rs, ms), speeds(rcold, mc) if kind == "O" else np.zeros((ncold, 3))])
        s.m = np.concatenate([np.full(nstar, ms[-1] / nstar), np.full(ncold, mend / ncold)]); s.mc1 = mend / ncold
        s.k = np.concatenate([np.zeros(nstar, int), np.full(ncold, CX if kind == "O" else CG)])
        s.x -= np.average(s.x, 0, s.m); s.v -= np.average(s.v, 0, s.m); s.cen = np.zeros(3); s.vcen = np.zeros(3)
        s.smin, s.sden = .1 * s.Rh, .1 * s.Rh; s.host = None; s.pt = None; s.t = 0.; s.H = Harm(L) if L else None
        s.meetings = kind in "PJ"; s.limit = kind in "PN"; s.move = move if move is not None else (.25 if kind == "J" else .5)
        s.count = dict(own=0, own_touch=0, host=0, host_touch=0, let_go=0, joinG=0, toC=0, broke=0, guard=0); s.warm = s.paid = s.thrown = 0.
        s.sab = sab; s.fast = True; s.wk = None; s.wfield = False; s.nbl = None; s.nbt = 0.; s.nbref = 20e-3 * GYR; s.nbskin = .2; s.nbn = 0; s.shaped = kind == "J"; s.hs = np.tile(np.eye(3), (len(s.m), 1, 1)); s.has = np.zeros(len(s.m), bool); s.S2 = (0., 0.)
        if kind != "O": s.set_spheres()

    def into_host(s, host):
        s.host = host; x0 = np.array([s.z["far"], 0., 0.]); v0 = np.array([0., host.start(s.z["far"], s.z["near"]), 0.]); s.x += x0; s.v += v0; s.cen = x0.copy(); s.pt = [x0.copy(), v0.copy()]

    def middle(s):
        """mean place and velocity of all bits within 10/3 R_h of the last middle, repeated until it stands still.
        If no bit is left there (a body torn apart), the middle moves on as it last moved."""
        rb2 = (10 / 3 * s.Rh)**2
        for _ in range(30):
            k = ((s.x - s.cen)**2).sum(1) < rb2
            if not k.any(): return
            c = np.average(s.x[k], 0, s.m[k]); done = ((c - s.cen)**2).sum() < (1e-5 * s.Rh)**2; s.cen = c
            if done: break
        s.vcen = np.average(s.v[k], 0, s.m[k])

    # ------------------------------------------------------------ pull and push
    def set_spheres(s):
        """the spheres on which the lumpy part of the push is worked out: fixed distances from the middle, laid where the cold bits start"""
        rc = np.sort(np.sqrt(((s.x[s.k != STAR] - s.cen)**2).sum(1))); e = .5 * (rc[s.nb - 1:-1:s.nb] + rc[s.nb::s.nb]); step = e[-1] - e[-2]; out = [e[-1]]
        while out[-1] < 2.3 * rc[-1]: step *= 1.05; out.append(out[-1] + step)
        s.rn = np.concatenate([e, out[1:]]); dr = np.gradient(s.rn); dr[0] *= .5; dr[-1] *= .5; s.wr = s.rn**2 * dr

    def acc(s, energy=False, raw=False, flow=0.):
        """acceleration of every bit. Pull: exact sums in the order of distance from the middle, l = 0..L, and no net pull of the body on itself.
        Push: bit by bit for the round part; for the lumps the exact slope of the energy F laid on the fixed spheres."""
        N = len(s.m); m = s.m; isG, isC = s.k == CG, s.k == CC; mG = np.where(isG, m, 0.); anyC = bool(isC.any()) and s.host is not None; en = {}; H = s.H; L = s.L; K = H.K if L else 0; fast = s.fast and KERN is not None
        if L: lk = H.lk; ck = 4 * math.pi * G / (2 * lk + 1)
        if fast:                                     # the sums over the bits by the compiled kernel
            w = s.wk; ht = H.tab if L else NOTAB
            if w is None or len(w["r"]) != N: w = s.wk = dict(r=np.empty(N), rs=np.empty(N), n=np.empty((N, 3)), Y=np.empty((N, K)), T=np.empty((N, K, 3)), rp=np.empty((N, L + 2)), Ma=np.empty(N), Mg=np.empty(N), jn=np.zeros(N, np.int64), S=np.zeros(N), dS=np.zeros(N), W=np.zeros(1))
            r, rs, n, Y, Tn, rp = (w[q_] for q_ in ("r", "rs", "n", "Y", "T", "rp")); KERN.k_harm(N, L, K, ht[0], np.ascontiguousarray(s.x, float), np.ascontiguousarray(s.cen, float), s.smin, *ht[1:], r, rs, n, Y, Tn, rp)
            o = np.argsort(r, kind="stable"); a = np.empty((N, 3)); KERN.k_pull(N, K, L, o, m, mG, n, Y, Tn, rp, ht[-1], G, a, w["Ma"], w["Mg"], w["W"]); D1 = G * w["Mg"] / (rs * rs * A0)
            if energy: en["K"] = float(.5 * (m * ((s.v - s.vcen)**2).sum(1)).sum()); en["W"] = float(w["W"][0])
        else:                                        # the reference: the same sums line by line
            d = s.x - s.cen; r = np.sqrt((d * d).sum(1)); rs = np.maximum(r, s.smin); r1 = rs[:, None]; n = d / np.maximum(r, 1e-12)[:, None]; o = np.argsort(r, kind="stable")
            def strict(w): z = np.empty(N); z[o] = np.cumsum(w[o]) - w[o]; return z
            Ma = strict(m); Mg = strict(mG) + .5 * mG; D1 = G * Mg / (rs * rs * A0); ar = -G * Ma / (rs * rs); at = np.zeros((N, 3))
            if energy: en["K"] = float(.5 * (m * ((s.v - s.vcen)**2).sum(1)).sum()); en["W"] = float(-G * (m * Ma / rs).sum())
            if L:
                Y, Tn = H.ev(n); rl = r1**lk; qa = rl * Y; qb = Y / (rl * r1)
                wa = (m[:, None] * qa)[o]; wb = (m[:, None] * qb)[o]; A_ = np.empty((N, K)); B_ = np.empty((N, K)); A_[o] = np.cumsum(wa, 0) - wa; B_[o] = np.cumsum(wb[::-1], 0)[::-1] - wb
                ar -= (-ck * (-(lk + 1) * A_ / (rl * r1 * r1) + lk * B_ * rl / r1) * Y).sum(1); at -= np.einsum("nk,nkc->nc", -ck * (A_ / (rl * r1) + B_ * rl) / r1, Tn)
                if energy: en["W"] += float((m[:, None] * (-ck * A_ / (rl * r1)) * Y).sum())
            a = ar[:, None] * n + at
        if not raw: a -= (m[:, None] * a).sum(0) / m.sum()
        def lumps(sel, V_of, round_too):
            """the slope of the energy on the spheres with respect to each bit of one kind; each bit is spread over one spacing of the spheres"""
            rn = s.rn; J = len(rn)
            def inner(z): return np.cumsum(z, 0) - z
            def outer(z): return np.cumsum(z[::-1], 0)[::-1] - z
            if fast: selb = sel.astype(np.uint8); M0 = np.empty(J); An = np.empty((J, K)); Bn = np.empty((J, K)); KERN.k_nodes(N, K, L, o, selb, m, rs, Y, rp, ht[-1], J, rn, w["jn"], w["S"], w["dS"], M0, An, Bn)
            else:
                ii = o[sel[o]]; rr = rs[ii]; jj = np.clip(np.searchsorted(rn, rr) - 1, 0, J - 2); du = 1 / (rn[jj + 1] - rn[jj]); u = jj + (rr - rn[jj]) * du
                jn = np.clip(np.rint(u), 0, J - 1).astype(int); tau = np.clip(jn - u + .5, 0, 1); S = tau * tau * (3 - 2 * tau); dS = -6 * tau * (1 - tau) * du; mm = m[ii]; lo = np.searchsorted(jn, np.arange(J), "left"); hi = np.searchsorted(jn, np.arange(J), "right")
                ne = hi > lo; st = lo[ne]            # sums sphere by sphere first, then inward or outward over the spheres: no small sum is taken as the difference of two large ones
                def node(w): z = np.zeros((J,) + w.shape[1:]); z[ne] = np.add.reduceat(w, st, axis=0); return z
                Yi, Ti, rli, ri = Y[ii], Tn[ii], rl[ii], rr[:, None]; ma = mm[:, None] * qa[ii]; mb = mm[:, None] * qb[ii]; Sa = S[:, None]
                M0 = inner(node(mm)) + node(mm * S); An = inner(node(ma)) + node(Sa * ma); Bn = outer(node(mb)) + node((1 - Sa) * mb)
            x_ = rn[:, None]
            ph = -ck * (An / x_**(lk + 1) + Bn * x_**lk); dp = -ck * (-(lk + 1) * An / x_**(lk + 2) + lk * Bn * x_**(lk - 1))
            Dv = ((G * M0 / rn**2)[:, None] + dp @ H.Yq.T)[:, :, None] / A0 * H.nq[None] + ((ph / x_) @ H.Tqc.T).reshape(J, -1, 3) / A0
            V, dens, ext = V_of(Dv, s.cen + rn[:, None, None] * H.nq[None]); Lam = (A0 / (4 * math.pi * G)) * s.wr[:, None, None] * H.wq[None, :, None] * V; Lr = (Lam * H.nq[None]).sum(-1); l0 = Lr.sum(1)
            if round_too:                            # the round part is taken bit by bit, so here only what the lumps add to it
                D1n = G * M0 / (rn**2 * A0); l0 = l0 - (A0 / G) * s.wr * (E_of_D(D1n) - wall(D1n)); dens = dens - 4 * math.pi * (U_of_D(D1n) - B * S_of_D(D1n))
            lr = Lr @ H.Yq; lt = Lam.reshape(J, -1) @ H.Tqc; g0 = G * l0 / rn**2; gA = -ck * (lt - (lk + 1) * lr) / x_**(lk + 2); gB = -ck * (lt + lk * lr) * x_**(lk - 1)
            CA, CB = outer(gA), inner(gB); out = np.zeros((N, 3))
            if fast: KERN.k_back(N, K, L, selb, n, Y, Tn, rp, ht[-1], w["jn"], w["S"], w["dS"], g0, np.ascontiguousarray(gA), np.ascontiguousarray(gB), CA, CB, out)
            else:
                PAi = CA[jn] + Sa * gA[jn]; PBi = CB[jn] + (1 - Sa) * gB[jn]
                dpsi = dS * (g0[jn] + (Yi * (rli * gA[jn] - gB[jn] / (rli * ri))).sum(1)) + (Yi * (lk * rli / ri * PAi - (lk + 1) * PBi / (rli * ri * ri))).sum(1)
                out[ii] = -(dpsi[:, None] * n[ii] + np.einsum("nk,nkc->nc", (rli * PAi + PBi / (rli * ri)) / ri, Ti))
            return out[sel], float((A0 * A0 / (4 * math.pi * G)) * (s.wr * dens).sum()), ext
        def unit(v): q = np.sqrt((v * v).sum(-1)); return q, v / np.maximum(q, 1e-300)[..., None]
        if isG.any():
            hD = (.5 * G * m / (rs * rs * A0))[isG]; Dm = D1[isG]    # each bit raises the round field by 2 hD at its own distance; the push on it is the exact slope of F across that step,
            pg = (A0 * ((U_of_D(Dm + hD) - B * S_of_D(Dm + hD)) - (U_of_D(Dm - hD) - B * S_of_D(Dm - hD))) / (2 * hD))[:, None] * n[isG]   # not E - b S' at its middle: E has a sharp bend at D0 and where its two branches meet
            if energy:                               # the round part of F, shell by shell between the bits in G, and its tail beyond the last one
                rg = rs[o][isG[o]]; Mi = np.cumsum(m[o][isG[o]]); f_ = lambda M_, r_: r_ * r_ * (U_of_D(G * M_ / (r_ * r_ * A0)) - B * S_of_D(G * M_ / (r_ * r_ * A0)))
                tail = rg[-1] * np.geomspace(1., max(1.001, 1.01 * math.sqrt(G * Mi[-1] / (rg[-1]**2 * A0) / (.5 * D0))), 400); ft = f_(Mi[-1], tail)
                mid, half = .5 * (rg[1:] + rg[:-1]), .5 * np.diff(rg); g3 = math.sqrt(.6)      # three points in each shell: the field falls by as much across a gap as one bit adds
                shells = (half * (5 * f_(Mi[:-1], mid - g3 * half) + 8 * f_(Mi[:-1], mid) + 5 * f_(Mi[:-1], mid + g3 * half)) / 9).sum()
                en["F"] = float((A0 * A0 / G) * (shells + (.5 * (ft[1:] + ft[:-1]) * np.diff(tail)).sum()))
            if s.kind == "S":                        # known answer K3: one push shared by host and body as on the old record: the two fields added, no wall, no meetings
                tq, tu = unit(D1[isG, None] * n[isG] + (s.host.vec(s.host.D0h + s.host.Dch, s.x[isG]) if s.host is not None else 0.)); pg = (A0 * E_of_D(tq))[:, None] * tu
            elif L:
                def Vg(Dg, Xn):
                    if s.host is not None:
                        Lv = s.host.vec(s.host.D0h, Xn); Tq, Tu = unit(Lv + Dg); Ev = E_of_D(Tq); Rn = np.sqrt((Xn * Xn).sum(-1)); Xu = Xn / Rn[..., None]; dl = s.host.at(s.host.D0h, Rn); dd = s.host.at(s.host.dD0h, Rn); P = Ev[..., None] * Tu
                        ext = ((s.wr[:, None] * H.wq[None])[..., None] * ((dl / Rn)[..., None] * P + ((dd - dl / Rn) * (P * Xu).sum(-1))[..., None] * Xu)).sum((0, 1)) * A0 * A0 / (4 * math.pi * G)
                    else: Tq, Tu = unit(Dg); Ev = E_of_D(Tq); ext = np.zeros(3)
                    Dq, Du = unit(Dg); return Ev[:, :, None] * Tu - wall(Dq)[:, :, None] * Du, ((U_of_D(Tq) - B * S_of_D(Dq)) * H.wq).sum(1), ext
                lg, dF, ext = lumps(isG, Vg, True); pg = pg + lg; MG = mG.sum()
                if not raw: pg += -(mG[isG, None] * pg).sum(0) / MG - ext / MG   # the push moves no body as a whole; only the slope of the host's loose field does
                if energy: en["Fround"] = en["F"]; en["Flumps"] = dF; en["F"] += dF
            if s.sab == "pull": pg = -pg             # sabotage: a push that pulls
            a[isG] += pg
            if s.shaped:
                if s.wfield: Dw = D1                 # the letter of section 6: the stiffness W from the round field as it stands at the bit
                else:                                # as run: W from the field the bit has AT REST under the round pull it feels now (the same thing for a body at rest; see PLAN.md)
                    Eb = G * (w["Ma"] if fast else Ma) / (rs * rs * A0); Dw = np.maximum(D0, Eb / (1 + Eb)) + EPS * Eb
                aj, ej = s.shapes(Dw, flow); a += aj
                if energy: en["J"] = ej
        if anyC and s.L:                             # bits in C: the host's own part bit by bit (below), and here what the body's bits in C add to it
            def Vc(Dc, Xn):
                Bv = s.host.vec(s.host.Dch, Xn); Lv = s.host.vec(s.host.D0h, Xn)
                def field(Dk): tq, tu = unit(Lv + Dk); dq, du = unit(Dk); return E_of_D(tq)[:, :, None] * tu - wall(dq)[:, :, None] * du
                return field(Bv + Dc) - field(Bv), np.zeros(len(s.rn)), None
            a[isC] += lumps(isC, Vc, False)[0]
        if s.host is not None:
            a = a + s.host.acc(s.x)
            if anyC: a[isC] += s.host.vec(s.host.pushC, s.x[isC])
        return (a, en) if energy else a

    # ------------------------------------------------------------ set J: a cold part that remembers its shape (RULES section 6)
    def lists(s, car):
        """The 16 nearest carriers of every carrier. Made afresh for all of them every s.nbref (20 million years). Between, at every call, made afresh for each bit that has
        moved, against the middle, by more than s.nbskin of the reach of its list since the list was made; that has such a bit in its list; that has a bit in its list
        which carries no more; or that has begun to carry. (Lists a million years old are too old in the smallest bodies: their innermost bits cross their neighbours'
        distance in half a million years, and a list that has drifted apart gives a wrong flow and a volume many times too large.)"""
        N = len(s.m); idx = np.flatnonzero(car); rel = s.x - s.cen
        if s.nbl is None or not (0. <= s.t - s.nbt < s.nbref):
            s.nbl = np.full((N, 16), -1, np.int64); s.nbt = s.t; s.nbx = rel.copy(); s.nbd = np.zeros(N)
            if len(idx) > 40: dd, ii = cKDTree(s.x[idx], balanced_tree=False, compact_nodes=False).query(s.x[idx], k=17); s.nbl[idx] = idx[ii[:, 1:]]; s.nbd[idx] = dd[:, -1]
            return
        if s.nbskin is None or len(idx) <= 40: return
        mv = np.zeros(N, bool); dx = rel[idx] - s.nbx[idx]; mv[idx] = (dx * dx).sum(1) > (s.nbskin * s.nbd[idx])**2
        nb = s.nbl[idx]; nbc = np.maximum(nb, 0); need = mv[idx] | (nb[:, 0] < 0) | (mv[nbc] | ~car[nbc]).any(1)
        if need.any(): q = idx[need]; dd, ii = cKDTree(s.x[idx], balanced_tree=False, compact_nodes=False).query(s.x[q], k=17); s.nbl[q] = idx[ii[:, 1:]]; s.nbd[q] = dd[:, -1]; s.nbx[q] = rel[q]; s.nbn += int(need.sum())

    def shapes(s, D1, flow=0.):
        """Bits in G at or below 30 km/s carry the metric h of their shape, 1 when set. The flow carries it, dh/dt = -(L^T h + h L), L = dv/dx from the neighbours
        that carry a shape. Shape energy: volume x W x S^2. The force is the partner of the flow, pair by pair. Returns accelerations and the energy.
        The neighbours: the 16 nearest carriers, from the lists kept by lists(); of those, the ones that carry a shape now."""
        N = len(s.m); w = s.v - s.vcen; car = (s.k == CG) & ((w * w).sum(1) <= 900.); s.lists(car)
        car &= s.nbl[:, 0] >= 0; s.has &= car; Wd = np.where(car, (A0 * A0 / (4 * math.pi * G)) * U_of_D(D1), 0.); out = np.zeros((N, 3))
        if s.fast and KERN is not None:
            res = np.zeros(6); KERN.k_shapes(N, 16, np.ascontiguousarray(s.x, float), np.ascontiguousarray(s.v, float), s.nbl, car.astype(np.uint8), s.hs, s.has.astype(np.uint8), float(flow), np.ascontiguousarray(s.cen, float), Wd, 1. / s.m, out, res)
            s.has = car; s.count["guard"] += int(res[2]); s.thrown += float(res[1]); s.S2 = (float(res[3]), float(res[4])); return out, float(res[0])
        idx = np.flatnonzero(car)                    # the reference: the same, line by line
        if not len(idx): return out, 0.
        nb = np.maximum(s.nbl[idx], 0); ok = (s.nbl[idx] >= 0) & car[nb]; nv = ok.sum(1); act = nv >= 6; x = s.x[idx]; dj = (s.x[nb] - x[:, None, :]) * ok[:, :, None]; dist = np.sqrt((dj * dj).sum(-1)); dl = dist.max(1)
        wt = np.where(ok, (1 - (dist / (1.0001 * np.maximum(dl, 1e-300))[:, None])**2)**2, 0.); M = np.einsum("nj,nja,njb->nab", wt, dj, dj); M += (1e-10 * np.trace(M, axis1=1, axis2=2))[:, None, None] * np.eye(3); M[~act] = np.eye(3)
        c = np.einsum("nab,njb->nja", np.linalg.inv(M), wt[:, :, None] * dj); old = s.has[idx]; h = s.hs[idx]
        if flow:                                     # carried through one step: h -> A^T h A, A = (1 - L dt/2)(1 + L dt/2)^-1, a turn stays a turn
            L = np.einsum("nja,njb->nab", (s.v[nb] - s.v[idx][:, None, :]) * ok[:, :, None], c); A = (np.eye(3) - .5 * flow * L) @ np.linalg.inv(np.eye(3) + .5 * flow * L)
            go = old & act; h[go] = np.einsum("nba,nbc,ncd->nad", A[go], h[go], A[go])
        h[~old] = np.eye(3); d = x - s.cen; n = d / np.maximum(np.sqrt((d * d).sum(1)), 1e-12)[:, None]
        e1 = np.cross(n, np.where((np.abs(n[:, 2]) < .9)[:, None], [0., 0., 1.], [1., 0., 0.])); e1 /= np.sqrt((e1 * e1).sum(1))[:, None]; e2 = np.cross(n, e1)
        VW = np.where(act, 4 / 3 * math.pi * dl**3 / np.maximum(nv, 1) * Wd[idx], 0.)
        def parts(h):
            hn, h1, h2 = (np.einsum("nab,nb->na", h, v_) for v_ in (n, e1, e2)); hnn = (hn * n).sum(1); k1, k2 = (hn * e1).sum(1), (hn * e2).sum(1); H11, H12, H22 = (h1 * e1).sum(1), (h1 * e2).sum(1), (h2 * e2).sum(1)
            T = H11 + H22; Dl = H11 * H22 - H12 * H12; i11, i12, i22 = H22 / Dl, -H12 / Dl, H11 / Dl; p1, p2 = i11 * k1 + i12 * k2, i12 * k1 + i22 * k2; q = k1 * p1 + k2 * p2; den = hnn - q
            return T, Dl, i11, i12, i22, p1, p2, q, den, hnn, (T * T - 4 * Dl) / (8 * Dl) + q / (2 * den)
        S2 = parts(h)[-1]; bad = act & ~(S2 <= 100.)  # the guard: a fresh shape beyond S^2 = 100, counted, and the shape energy thrown away added up
        if bad.any(): s.count["guard"] += int(bad.sum()); s.thrown += float((VW[bad] * np.where(np.isfinite(S2[bad]), S2[bad], 100.)).sum()); h[bad] = np.eye(3)
        s.hs[idx] = h; s.has = car; T, Dl, i11, i12, i22, p1, p2, q, den, hnn, S2 = parts(h); s.S2 = (float(S2[act].mean()), float(S2[act].max())) if act.any() else (0., 0.); Bq, Bn = hnn / (2 * den * den), -q / (2 * den * den)
        a11, a12, a22 = (T / (4 * Dl) * u_ - T * T / (8 * Dl) * i_ - Bq * pp for u_, i_, pp in ((1., i11, p1 * p1), (0., i12, p1 * p2), (1., i22, p2 * p2)))
        def o_(c_, u_, v_): return c_[:, None, None] * u_[:, :, None] * v_[:, None, :]
        Gm = o_(a11, e1, e1) + o_(a12, e1, e2) + o_(a12, e2, e1) + o_(a22, e2, e2) + o_(Bq * p1, n, e1) + o_(Bq * p1, e1, n) + o_(Bq * p2, n, e2) + o_(Bq * p2, e2, n) + o_(Bn, n, n)
        g = np.einsum("nab,nja->njb", (2 * VW)[:, None, None] * (Gm @ h), c); F = np.zeros((N, 3)); F[idx] = -g.sum(1); fl = nb.ravel()
        for ax in range(3): F[:, ax] += np.bincount(fl, weights=g[:, :, ax].ravel(), minlength=N)
        return F / s.m[:, None], float((VW * S2).sum())

    # ------------------------------------------------------------ heights, held, at rest (RULES sections 2 and 3)
    def state(s):
        N = len(s.m); d = s.x - s.cen; r = np.sqrt((d * d).sum(1)); rs = np.maximum(r, s.smin); o = np.argsort(r, kind="stable"); ro = rs[o]; w = s.v - s.vcen; u2 = (w * w).sum(1)
        def inside(wt): return np.cumsum(wt[o]) - .5 * wt[o]
        MG, MC, MA = inside(np.where(s.k == CG, s.m, 0.)), inside(np.where(s.k == CC, s.m, 0.)), inside(s.m)
        def height(Min, with_wall):                  # the integral outward on spheres, carried beyond the last bit as long as the field is above D0/2
            D = G * Min / (ro * ro * A0); tail = ro[-1] * np.geomspace(1.0001, max(1.001, 1.01 * math.sqrt(max(D[-1], 1e-300) / (.5 * D0))), 64)
            rr = np.concatenate([ro, tail]); DD = np.concatenate([D, D[-1] * (ro[-1] / tail)**2]); f = A0 * (E_of_D(DD) - (wall(DD) if with_wall else 0.))
            z = np.empty(N); z[o] = outward(f, rr)[:N]; return z
        D1 = np.empty(N); D1[o] = G * MG / (ro * ro * A0); Hg, yg, y2 = height(MG, True), height(MG, False), height(MC, False); Ma = np.empty(N); Ma[o] = MA
        if s.host is not None:
            R = np.sqrt((s.x * s.x).sum(1)); Hc = s.host.at(s.host.Hc, R) + y2; yl = s.host.at(s.host.yl, R); restC = (s.v * s.v).sum(1) <= (s.host.at(s.host.vround, R) / 6)**2
        else: R = np.full(N, np.inf); Hc = np.full(N, np.inf); yl = np.zeros(N); restC = np.zeros(N, bool)
        restG = u2 <= G * Ma / rs / 36.
        held = np.ones(N, bool); h = np.where(s.k == CG, Hg, 0.); mo = s.m[o]
        for _ in range(500):                         # held: bound to the middle by all that the body holds itself
            mh = np.where(held[o], mo, 0.); Min = np.cumsum(mh) - .5 * mh; out = np.cumsum((mh / ro)[::-1])[::-1] - .5 * mh / ro; phi = np.empty(N); phi[o] = -G * (Min / ro + out)
            new = held & (.5 * u2 + phi + h < 0)
            if new.sum() == held.sum(): break
            held = new
        return dict(r=r, R=R, D1=D1, Hg=Hg, yg=yg, Hc=Hc, yc=yl + y2, yl=yl, restG=restG, restC=restC, held=held)

    # ------------------------------------------------------------ meetings (RULES section 4)
    def meet(s, h):
        q = s.state(); rng = s.rng; k = s.k; c = s.count
        lg = (k == CG) & ~q["held"] & (q["D1"] < D0 / 2) & (np.abs(q["Hg"]) < 1); k[lg] = CX; c["let_go"] += int(lg.sum())
        cold = np.flatnonzero(k != STAR); xc = s.x[cold]; tree = cKDTree(xc); dd, ii = tree.query(xc, k=17); d16 = dd[:, 16]; rho = 16 * s.mc1 / (4 / 3 * math.pi * np.maximum(d16, 1e-300)**3)
        fine = d16 < s.sden
        if fine.any(): rho[fine] = (tree.query_ball_point(xc[fine], s.sden, return_length=True) - 1) * s.mc1 / (4 / 3 * math.pi * s.sden**3)
        hit = rng.random(len(cold)) < 1 - np.exp(-KMEET * rho * h); pa = cold[hit]; pb = cold[ii[hit, rng.integers(1, 17, int(hit.sum()))]]; p = rng.permutation(len(pa)); pa, pb = pa[p], pb[p]
        while len(pa):                               # pairs are taken in their drawn order; those that share no bit with an earlier one go together
            idx = np.arange(len(pa)); first = np.full(len(k), len(pa)); np.minimum.at(first, pa, idx); np.minimum.at(first, pb, idx); free = (first[pa] == idx) & (first[pb] == idx)
            s.own(pa[free], pb[free], q); pa, pb = pa[~free], pb[~free]
        if s.host is not None: s.with_host(q, h)

    def may_join(s, i, halo, q): return np.where(halo == CG, q["held"][i], ~q["held"][i] & (s.host is not None))

    def own(s, a, b, q):
        k = s.k; c = s.count; ka, kb = k[a].copy(), k[b].copy(); wv = s.v[a] - s.v[b]; w = np.sqrt((wv * wv).sum(1)); w2 = w * w; wn = w.copy(); c["own"] += len(a)
        Hown = lambda i, ki: np.where(ki == CG, q["Hg"][i], q["Hc"][i]); rest = lambda i, ki: np.where(ki == CG, q["restG"][i], q["restC"][i]); depth = lambda i, ki: np.where(ki == CG, q["yg"][i], q["yc"][i])
        calm_a, calm_b = ka != CX, kb != CX
        # 2. broken and calm: the broken one settles in the calm one's halo if it is slow enough, may join and can pay
        for x_, kx, ky in ((a, ka, kb), (b, kb, ka)):
            m = (kx == CX) & (ky != CX) & (w < 375)
            if m.any():
                m &= s.may_join(x_, ky, q); Hk = np.where(ky == CG, q["Hg"][x_], q["Hc"][x_]); new2 = (.85 * w)**2 - 4 * np.maximum(Hk, 0); m &= new2 >= 0
                wn[m] = np.sqrt(new2[m]); k[x_[m]] = ky[m]; c["joinG"] += int((m & (ky == CG)).sum()); s.warm += float((s.mc1 * (1 - .85**2) * w2[m] / 4).sum()); s.paid += float((s.mc1 * np.maximum(Hk[m], 0)).sum())
        both = calm_a & calm_b; same = ka == kb
        # 3. both calm, slow
        m = both & (w < 750); blocked = ~same & (rest(a, ka) | rest(b, kb))
        if s.limit: blocked |= w2 < .2 * .5 * (depth(a, ka) + depth(b, kb))
        t = m & ~blocked; wn[t] = .85 * w[t]; c["own_touch"] += int(t.sum()); s.warm += float((s.mc1 * (1 - .85**2) * w2[t] / 4).sum())
        x_ = t & ~same
        if x_.any():
            fa = np.where(ka == CG, q["Hg"][a] - q["Hc"][a], q["Hc"][a] - q["Hg"][a]); fb = np.where(kb == CG, q["Hg"][b] - q["Hc"][b], q["Hc"][b] - q["Hg"][b]); first = fa >= fb
            ga = x_ & first & (fa > 0) & s.may_join(a, kb, q); gb = x_ & ~first & (fb > 0) & s.may_join(b, ka, q); k[a[ga]] = kb[ga]; k[b[gb]] = ka[gb]; c["toC"] += int((ga & (kb == CC)).sum() + (gb & (ka == CC)).sum())
        # 4. both calm, fast: those that move break if the pair can pay
        m = both & (w >= 750)
        if m.any():
            ma, mb = m & ~rest(a, ka), m & ~rest(b, kb); cost = np.where(ma, np.maximum(-Hown(a, ka), 0), 0.) + np.where(mb, np.maximum(-Hown(b, kb), 0), 0.); ok = (ma | mb) & (w2 / 4 >= cost)
            wn[ok] = np.sqrt(w2[ok] - 4 * cost[ok]); k[a[ok & ma]] = CX; k[b[ok & mb]] = CX; c["broke"] += int((ok & ma).sum() + (ok & mb).sum()); s.paid += float((s.mc1 * cost[ok]).sum())
        fr = (w > 30) & ((wn != w) | (k[a] != ka) | (k[b] != kb)); s.has[a[fr]] = False; s.has[b[fr]] = False   # set J: a meeting above 30 km/s that changes something sets the shapes afresh
        ch = wn != w
        if ch.any():
            vm = .5 * (s.v[a[ch]] + s.v[b[ch]]); hw = (.5 * wn[ch] / np.maximum(w[ch], 1e-300))[:, None] * wv[ch]; s.v[a[ch]] = vm + hw; s.v[b[ch]] = vm - hw

    def with_host(s, q, h):
        k = s.k; c = s.count; rng = s.rng; ho = s.host; i = np.flatnonzero(k != STAR); R = q["R"][i]; hit = rng.random(len(i)) < 1 - np.exp(-KMEET * ho.at(ho.rho, R) * h); i, R = i[hit], R[hit]
        if not len(i): return
        c["host"] += len(i); loose = R > ho.edge; sg = ho.at(ho.sig, R) * np.where(loose, 1.25, 1.); vp = rng.normal(size=(len(i), 3)) * sg[:, None]; s.host_rules(i, vp, loose, loose | (rng.random(len(i)) < s.move), q)

    def host_rules(s, i, vp, loose, pmoves, q):
        """rules 5, 7 and 8 for the bits i, each with a drawn partner of velocity vp that is loose or settled and moves or not"""
        k = s.k; c = s.count; ki = k[i].copy(); wv = s.v[i] - vp; w = np.sqrt((wv * wv).sum(1)); w2 = w * w; wn = w.copy(); held = q["held"][i]
        # 5. a broken bit: with settled charge it can only join the host, with loose charge the halo it may join
        halo = np.where(loose & held, CG, CC); Hk = np.where(halo == CG, q["Hg"][i], q["Hc"][i]); new2 = (.85 * w)**2 - 4 * np.maximum(Hk, 0); m = (ki == CX) & (w < 375) & np.where(halo == CG, held, ~held) & (new2 >= 0)
        wn[m] = np.sqrt(new2[m]); k[i[m]] = halo[m]; c["joinG"] += int((m & (halo == CG)).sum())
        # 7. calm and slow: a touch if the partner is loose, if both are C, or if both move
        calm = ki != CX; bmoves = ~np.where(ki == CG, q["restG"][i], q["restC"][i]); t = calm & (w < 750) & (loose | ((ki == CC) & ~loose) | (bmoves & pmoves))
        if s.limit: t &= w2 >= .2 * .5 * (np.where(ki == CG, q["yg"][i], q["yc"][i]) + q["yl"][i])
        wn[t] = .85 * w[t]; c["host_touch"] += int(t.sum()); go = t & (ki == CG) & ~loose & (q["Hc"][i] < q["Hg"][i]) & ~held; k[i[go]] = CC; c["toC"] += int(go.sum())
        # 8. calm and fast, the bit moves: it breaks if it can pay; a settled partner that moves cannot be paid for
        cost = np.maximum(-np.where(ki == CG, q["Hg"][i], q["Hc"][i]), 0); m = calm & (w >= 750) & bmoves & (loose | ~pmoves) & (w2 / 4 >= cost)
        wn[m] = np.sqrt(w2[m] - 4 * cost[m]); k[i[m]] = CX; c["broke"] += int(m.sum())
        s.has[i[(w > 30) & ((wn != w) | (k[i] != ki))]] = False
        ch = wn != w; s.v[i[ch]] += (.5 * (wn[ch] - w[ch]) / np.maximum(w[ch], 1e-300))[:, None] * wv[ch]

    # ------------------------------------------------------------ the run and what is read
    def run(s, gyr, dt_myr, look=0.1, tmeet=4., say=True):
        dt = dt_myr * 1e-3 * GYR; nl = max(1, round(look * GYR / dt)); nm = max(1, round(tmeet / dt_myr)); steps = round(gyr * GYR / dt); s.middle(); out = [s.read()]; a = s.acc(); s.rmin = out[0]["R"]; s.pmin = s.rmin
        for i in range(1, steps + 1):
            s.v += .5 * dt * a; s.x += dt * s.v; s.t += dt; s.cen = s.cen + dt * s.vcen; s.middle(); a = s.acc(flow=dt); s.v += .5 * dt * a   # the search for the middle starts where the last one has drifted to
            if s.pt is not None:                     # a single point, moved with the same step in the host's pull alone
                p, q = s.pt; q = q + .5 * dt * s.host.acc(p); p = p + dt * q; q = q + .5 * dt * s.host.acc(p); s.pt = [p, q]
                s.rmin = min(s.rmin, float(np.sqrt((s.cen**2).sum()))); s.pmin = min(s.pmin, float(np.sqrt((p * p).sum())))
            if s.meetings and i % nm == 0: s.meet(nm * dt); a = s.acc()
            if i % nl == 0:
                out.append(s.read())
                if say: z = out[-1]; print("  t %.2f  off %.3f R_h  R %.1f  half-light %.4f  spread %.3f  inner cold %.4e  G %.4f C %.4f X %.4f  at rest %.3f  held %.3f" % (z["t"], z["off"] / s.Rh, z["R"], z["rh"], z["sp"], z["cold"], *z["share"], z["rest"], z["held"]), flush=True)
        return out

    def read(s):
        d = s.x - s.cen; r = np.sqrt((d * d).sum(1)); st = s.k == STAR; rp = np.sqrt(d[:, 0]**2 + d[:, 1]**2); inn = st & (rp < s.Rh); wz = s.v[inn, 2] - s.vcen[2]; cold = ~st; q = s.state(); isG = s.k == CG; nG = max(int(isG.sum()), 1)
        radii = np.array([4 / 3, 10 / 3, 10., 100 / 3, 100.]) * s.Rh; off = s.cen - (s.pt[0] if s.pt is not None else 0.)
        com = np.average(s.x, 0, s.m) - (s.pt[0] if s.pt is not None else 0.)       # the centre of mass of all bits, wherever they have gone
        b10 = r < 10 * s.Rh; bnd = s.cen - np.average(s.x[b10], 0, s.m[b10]) if b10.any() else np.full(3, np.nan)        # the middle against the centre of mass of the bits still within 10 R_h of it (addendum 1)
        return dict(t=s.t / GYR, off=float(np.sqrt((off**2).sum())), com=float(np.sqrt((com**2).sum())), bnd=float(np.sqrt((bnd**2).sum())), gone=int((cold & ~b10).sum()), R=float(np.sqrt((s.cen**2).sum())), rh=float(np.median(rp[st])), sp=float(np.sqrt((wz * wz).mean())) if inn.sum() > 5 else 0.,
                    r3=float(np.median(r[st])), cold=float(s.m[cold & (r < 4 / 3 * s.Rh)].sum()), all=[float(s.m[r < x].sum()) for x in radii], stars=[float(s.m[st & (r < x)].sum()) for x in radii],
                    share=[float((s.k[cold] == j).mean()) for j in (CG, CC, CX)], rest=float(q["restG"][isG].sum() / nG), held=float(q["held"][isG].sum() / nG), count=dict(s.count), warm=s.warm, paid=s.paid, S2=s.S2, thrown=s.thrown)


def main():
    kind, name, where, gyr = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]); kw = dict(a.split("=") for a in sys.argv[5:]); dtm = float(kw.get("dt", .2)); t0 = time.time()
    b = Body(name, kind, draw=int(kw.get("draw", 1)), body=kw.get("body", "T"), ncold=int(kw.get("ncold", 40000)), nstar=int(kw.get("nstar", 4000)), L=int(kw.get("L", 4)), quiet=kw.get("quiet", "1") == "1", move=float(kw["move"]) if "move" in kw else None, sab=kw.get("sab"))
    if "near" in kw: b.z = dict(b.z, near=float(kw["near"]))     # sabotage: another closest approach
    print("%s set %s %s: R_h %.3f kpc, stars %.2e, cold %.3e Msun out to %.3f kpc, step %.3f Myr, l up to %d" % (name, kind, where, b.Rh, b.z["stars"], b.mcold, b.rend, dtm, b.L), flush=True)
    if where == "host":
        h = Host(); b.into_host(h); print("host: edge %.1f kpc, settled %.3e, cold inside 300 kpc %.3e Msun; start at %.0f kpc with %.1f km/s for a near point of %.0f" % (h.edge, h.Mset[-1], h.Mset[-1] + h.Mloose[-1], b.z["far"], b.pt[1][1], b.z["near"]), flush=True)
    out = b.run(gyr, dtm, look=float(kw.get("look", .1)))
    if where == "host": print("near point: the body %.2f kpc, the single point %.2f (asked %.0f); largest distance from the point %.3f kpc = %.4f of its distance from the host" % (b.rmin, b.pmin, b.z["near"], max(o["off"] for o in out), max(o["off"] / o["R"] for o in out)))
    else: print("middle moved at most %.4f R_h" % (max(o["off"] for o in out) / b.Rh))
    print("half-light %.4f to %.4f; spread %.3f to %.3f; inner cold %.4e to %.4e; counts %s; %.0f s" % (out[0]["rh"], out[-1]["rh"], out[0]["sp"], out[-1]["sp"], out[0]["cold"], out[-1]["cold"], b.count, time.time() - t0))
    if "out" in kw:                                  # written whole or not at all; the stamp tells which text of the program and of the kernel made it
        import hashlib
        stamp = [hashlib.sha256(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f), "rb").read()).hexdigest()[:16] for f in ("lss2.py", "lss2_kernel.c")]
        json.dump(dict(set=kind, name=name, where=where, gyr=gyr, dt=dtm, kw={k: v for k, v in kw.items() if k != "out"}, kernel=KERN is not None, stamp=stamp, sec=time.time() - t0, near=[getattr(b, "rmin", None), getattr(b, "pmin", None)], out=out), open(kw["out"] + ".part", "w"))
        os.replace(kw["out"] + ".part", kw["out"])


if __name__ == "__main__": main()
