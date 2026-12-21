#!/usr/bin/env python3
"""SYL2: can a catalogued cluster or dwarf make the Sylgr bend in form B's field?

Criteria: FROZEN_CRITERIA.md (committed alone); departures D1 to D6 in DEPARTURES.md (each committed
alone before the version it governs ran). The source's code (Zenodo 10.5281/zenodo.25418494) is read as text
and never executed; its sweep and flyby are re-implemented here. Machinery and fitted orbits come
from SYL1 (syl1.py, syl1.json). Information only; kappa = 1/2 FITTED; footings never pooled.

Run:  python3 -I -B syl2.py                       (graded)
      SYL2_MUTATE=M1|M2|M3 python3 -I -B syl2.py   (mutation twins; separate outputs)
"""
import os, sys, json, math, time, io, contextlib, importlib.util
import numpy as np
from scipy import ndimage
from scipy.interpolate import RegularGridInterpolator as RGI
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
S1DIR = os.path.join(HERE, "..", "SYL1_sylgr_stream_form_b_eighth_model")
BND = os.path.join(ROOT, "_external_data", "alba_sylgr_zenodo_25418494", "extracted", "gaia-dr4-desi-sylgr-6d-stream-bend")
MUT = os.environ.get("SYL2_MUTATE", "")
assert MUT in ("", "M1", "M2", "M3")
TAG = "syl2" if not MUT else f"syl2_MUTATE_{MUT}"
T0 = time.time(); LOG = []


def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)


os.environ.pop("MUTATE", None)                       # SYL1's own switch must stay off
_sp = importlib.util.spec_from_file_location("syl1_for_syl2", os.path.join(S1DIR, "syl1.py"))
S1 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(S1)
G, KK, K_PM = S1.G, S1.KPC_MYR_PER_KMS, S1.K_PM
G_PULL = G * (10.0 if MUT == "M3" else 1.0)          # mutation M3: G times ten in the perturber's pull only
MASS_X = 1.0e4 if MUT == "M1" else 1.0
SEED, N_MC, NSTEP, DT = 20261220, 100, 4000, 0.25
NODE_P1 = np.arange(-7.0, 24.01, 0.5)
RECOIL = 3.0                                         # kpc, the recipe's disc scale length (departure D3)
TD, TRMAX, TZMAX, NPAD = 0.05, 45.0, 35.0, 4
KEYS = ("p2", "m1", "m2", "rv")
NL_DT, NL_NEAR, NL_FAR, NL_SKIP = 0.05, 120, 800, 8   # departure D6: nodes every 0.05 Myr within 6 Myr, every 0.4 Myr out to 40 Myr behind
NL_HALF = np.array([5.0, 2.0, 8.0, 8.0, 80.0]); NL_STEP = np.array([1e-4, 1e-4, 1e-4, 1e-4, 1e-3])


def to_gc_vec(gc, ra, dec, d, pmra, pmdec, rv):
    a, b = np.deg2rad(ra), np.deg2rad(dec); ca, sa, cb, sb = np.cos(a), np.sin(a), np.cos(b), np.sin(b)
    Ph = np.stack([d * cb * ca, d * cb * sa, d * sb], 1); vra, vde = pmra * d * K_PM, pmdec * d * K_PM
    Vh = np.stack([rv * cb * ca - vra * sa - vde * sb * ca, rv * cb * sa + vra * ca - vde * sb * sa, rv * sb + vde * cb], 1)
    return Ph @ gc.M.T + gc.pos, Vh @ gc.M.T + gc.vel


def halo_vec(Pq):
    x, y, z = Pq[:, 0], Pq[:, 1], Pq[:, 2]; R2 = x * x + y * y; r = np.sqrt(R2 + z * z + 1e-12)
    fb = -G * 5.0e9 / (r * (r + 0.6) ** 2); zb = np.sqrt(z * z + 0.28 * 0.28); az = 3.0 + zb
    gd = -G * 6.8e10 / (R2 + az * az) ** 1.5; m = np.sqrt(R2 + z * z + 1e-12); um = m / 16.0
    fh = -G * 4.37e11 * (np.log(1.0 + um) - um / (1.0 + um)) / m ** 3
    return np.stack([(fb + fh + gd) * x, (fb + fh + gd) * y, (fb + fh) * z + gd * z * (az / zb)], 1)


def hfun(Rq, zq):
    A = halo_vec(np.stack([Rq, np.zeros_like(Rq), zq], 1)); return -A[:, 0], -A[:, 2]


def node_fun(Rn, zn, gR, gz):
    fR = RGI((Rn, zn), gR, bounds_error=False, fill_value=None); fz = RGI((Rn, zn), gz, bounds_error=False, fill_value=None)
    return lambda Rq, zq: (fR(np.column_stack([Rq, zq])), fz(np.column_stack([Rq, zq])))


class Field:
    """smooth field: SYL1's scalar reader for the track and the refit; a vectorised reader for the sweeps
    (analytic, or a table from R = 0 read with a cubic spline, continued outside the box by `far`)."""

    def __init__(self, name, scalar, par, obs, tabfun=None, far=None, a0=None):
        self.name, self.scalar, self.par, self.obs, self.far, self.a0 = name, scalar, np.array(par, float), abs(obs), far, a0
        self.c = None; self.last_out = None
        if tabfun is not None:
            Rg = np.arange(0.0, TRMAX + 1e-9, TD); zg = np.arange(0.0, TZMAX + 1e-9, TD); RR, ZZ = np.meshgrid(Rg, zg, indexing="ij")
            gR, gz = tabfun(RR.ravel(), ZZ.ravel()); gR = np.array(gR).reshape(RR.shape); gz = np.array(gz).reshape(RR.shape); gR[0, :] = 0.0; gz[:, 0] = 0.0
            aR = np.concatenate([-gR[:, :0:-1], -gR], 1); az = np.concatenate([gz[:, :0:-1], -gz], 1)        # across the plane: aR even, az odd
            aR = np.concatenate([-aR[NPAD:0:-1], aR], 0); az = np.concatenate([az[NPAD:0:-1], az], 0)        # across the axis: aR odd, az even
            self.c = [ndimage.spline_filter(T, order=3, mode="mirror") for T in (aR, az)]

    def vec(self, Pq):
        if self.c is None:
            self.last_out = np.zeros(len(Pq), bool); return halo_vec(Pq)
        x, y, z = Pq[:, 0], Pq[:, 1], Pq[:, 2]; Rr = np.hypot(x, y); out = (Rr > TRMAX - 1e-6) | (np.abs(z) > TZMAX - 1e-6)
        co = np.vstack([np.minimum(Rr, TRMAX) / TD + NPAD, (np.clip(z, -TZMAX, TZMAX) + TZMAX) / TD])
        aR = ndimage.map_coordinates(self.c[0], co, order=3, mode="mirror", prefilter=False)
        az = ndimage.map_coordinates(self.c[1], co, order=3, mode="mirror", prefilter=False); Rs = np.maximum(Rr, 1e-12)
        A = np.stack([aR * x / Rs, aR * y / Rs, az], 1)
        if out.any():
            A[out] = self.far(Pq[out])
        self.last_out = out
        return A


def pull(r, GM, soft):
    """Plummer pull on a point at displacement r from the perturber."""
    q = (r * r).sum(-1) + soft ** 2
    return -GM[..., None] * r / q[..., None] ** 1.5


def full_track(gc, Rf, F):
    o = S1.orbit(gc, F.scalar, F.par, 0.15)
    ra, dec, d, pmra, pmdec, rv = gc.to_icrs(o[:, :3], o[:, 3:]); p1, p2, m1, m2 = S1.to_stream(ra, dec, pmra, pmdec, Rf)
    ok = (p1 >= -15.0) & (p1 <= 26.0) & (np.abs(p2) <= 18.0); oo = np.argsort(p1[ok])
    return {k: v[ok][oo] for k, v in dict(xp=p1, p2=p2, m1=m1, m2=m2, ra=ra, dec=dec, d=d, pmra=pmra, pmdec=pmdec, rv=rv).items()}


def at_phi1(gc, tr, p1):
    return to_gc_vec(gc, *[np.interp(p1, tr["xp"], tr[k]) for k in ("ra", "dec", "d", "pmra", "pmdec", "rv")])


def sweep(F, Pn, Vn, Pp, Vp, nstep, dt):
    """nodes and perturbers back in time in the smooth field; the source's closest-approach bookkeeping."""
    N = len(Pn); npert = len(Pp); Pa = np.vstack([Pn, Pp]); Va = np.vstack([Vn, Vp]); A = F.vec(Pa); exits = int(F.last_out[:N].sum())
    XP = np.empty((nstep + 1, npert, 3)); XP[0] = Pp; h = -dt; ar = np.arange(npert)
    b = np.full(npert, 1e9); t = np.zeros(npert); v = np.zeros(npert); bfar = np.full(npert, 1e9); pos = np.zeros((npert, 3))
    for st in range(1, nstep + 1):
        Vh = Va + 0.5 * h * A * KK; Pa = Pa + h * Vh * KK; A = F.vec(Pa); Va = Vh + 0.5 * h * A * KK
        exits += int(F.last_out[:N].sum()); XP[st] = Pa[N:]
        diff = Pa[N:, None, :] - Pa[None, :N, :]; dist = np.sqrt((diff * diff).sum(-1)); mj = dist.argmin(1); md = dist[ar, mj]
        ii = np.flatnonzero(md < b)
        if len(ii):
            b[ii] = md[ii]; t[ii] = st * h; bfar[ii] = dist[ii].max(1); v[ii] = np.linalg.norm(Va[N + ii] - Va[mj[ii]], axis=1); pos[ii] = Pa[mj[ii]]
    return dict(XP=XP, Pn0=Pn, Pb=Pa[:N].copy(), Vb=Va[:N].copy(), b=b, t=t, v=v, bfar=bfar, pos=pos, exits=exits)


def respond(gc, Rf, F, tr, sw, mass, soft, boost, nstep, dt, sp1, point=False):
    """nodes forward from the far end of the sweep to today, each copy pulled by one perturber. The pull enters as the tide:
    pull at the node minus the Galaxy's recoil (an extended body of scale RECOIL; `point` = the frozen origin-point form).
    Row 0 is a zero-mass copy. Returns the displacement of the four observables at the members' phi1 (read at the nodes'
    present-day phi1), the largest along-stream shift, the reversibility of the zero-mass copy and the box exits."""
    XP = np.concatenate([sw["XP"][:, :1], sw["XP"]], axis=1); GM = np.concatenate([[0.0], G_PULL * mass * MASS_X]); sf = np.concatenate([[1.0], soft])
    npert = len(GM); N = len(sw["Pb"]); Pq = np.broadcast_to(sw["Pb"], (npert, N, 3)).copy(); Vq = np.broadcast_to(sw["Vb"], (npert, N, 3)).copy()
    GMb, sfb = GM[:, None], sf[:, None]; exits = 0

    def acc(Pq, k):
        A = F.vec(Pq.reshape(-1, 3)); ex = int(F.last_out.sum()); Xp = XP[k][:, None, :]
        tide = pull(Pq - Xp, GMb, sfb) - pull(-Xp, GMb, sfb if point else RECOIL)
        if boost:
            tide = tide * (1.0 + F.a0 / np.sqrt((A * A).sum(1)).reshape(npert, N))[..., None]
        return A.reshape(npert, N, 3) + tide, ex
    A, ex = acc(Pq, nstep); exits += ex
    for s in range(nstep):
        Vh = Vq + 0.5 * dt * A * KK; Pq = Pq + dt * Vh * KK; A, ex = acc(Pq, nstep - s - 1); Vq = Vh + 0.5 * dt * A * KK; exits += ex
    rev = float(np.abs(Pq[0] - sw["Pn0"]).max())
    ra, dec, d, pmra, pmdec, rv = gc.to_icrs(Pq.reshape(-1, 3), Vq.reshape(-1, 3)); p1, p2, m1, m2 = S1.to_stream(ra, dec, pmra, pmdec, Rf)
    dl = np.stack([(o - np.interp(p1, tr["xp"], tr[k])).reshape(npert, N) for o, k in zip((p2, m1, m2, rv), KEYS)], 1); dl = dl - dl[:1]
    p1 = p1.reshape(npert, N); shift = np.abs(p1[1:] - p1[:1]).max(1); D = np.empty((npert - 1, 4, len(sp1)))
    for i in range(1, npert):
        o = np.argsort(p1[i])
        for k in range(4):
            D[i - 1, k] = np.interp(sp1, p1[i][o], dl[i, k][o])
    return D, shift, rev, exits


def loci(gc, Rf, F, pars, XPk, GMk, softk, boost):
    """departures D4 and D5: the perturbed stream today for each parameter set. The reference point (ra = RA0 with the
    parameters) goes back 1 Gyr with one object's pull; the stream then is the smooth-field orbit through it, sampled from
    6 Myr ahead to 40 Myr behind (departure D6); all nodes come forward with the pull (same tide, recoil and bracket as `respond`)."""
    st = [gc.to_gc(S1.RA0, *q) for q in pars]; Pq = np.array([x[0] for x in st], float); Vq = np.array([x[1] for x in st], float); m = len(pars)

    def acc(Pq, k):
        A = F.vec(Pq); Xp = XPk[k][None, :]; tide = pull(Pq - Xp, GMk, softk) - pull(-Xp, GMk, RECOIL)
        if boost:
            tide = tide * (1.0 + F.a0 / np.sqrt((A * A).sum(1)))[:, None]
        return A + tide
    h = -DT; A = acc(Pq, 0)
    for s in range(1, NSTEP + 1):
        Vh = Vq + 0.5 * h * A * KK; Pq = Pq + h * Vh * KK; A = acc(Pq, s); Vq = Vh + 0.5 * h * A * KK
    seg = {}
    for sg in (-1.0, 1.0):
        Pa, Va = Pq.copy(), Vq.copy(); hh = sg * NL_DT; Aa = F.vec(Pa); seg[sg] = []
        for st in range(1, (NL_FAR if sg < 0 else NL_NEAR) + 1):
            Vh = Va + 0.5 * hh * Aa * KK; Pa = Pa + hh * Vh * KK; Aa = F.vec(Pa); Va = Vh + 0.5 * hh * Aa * KK
            if st <= NL_NEAR or st % NL_SKIP == 0:
                seg[sg].append((Pa.copy(), Va.copy()))
    Pq = np.stack([x[0] for x in seg[-1.0][::-1]] + [Pq] + [x[0] for x in seg[1.0]], 1).reshape(-1, 3)
    Vq = np.stack([x[1] for x in seg[-1.0][::-1]] + [Vq] + [x[1] for x in seg[1.0]], 1).reshape(-1, 3); n = len(seg[-1.0]) + 1 + len(seg[1.0])
    A = acc(Pq, NSTEP)
    for s in range(NSTEP):
        Vh = Vq + 0.5 * DT * A * KK; Pq = Pq + DT * Vh * KK; A = acc(Pq, NSTEP - s - 1); Vq = Vh + 0.5 * DT * A * KK
    ra, dec, d, pmra, pmdec, rv = gc.to_icrs(Pq, Vq); p1, p2, m1, m2 = S1.to_stream(ra, dec, pmra, pmdec, Rf); out = []
    for j in range(m):
        sl = slice(j * n, (j + 1) * n); ok = (p1[sl] >= -12.0) & (p1[sl] <= 29.0) & (np.abs(p2[sl]) <= 18.0); o = np.argsort(p1[sl][ok])
        out.append(dict(p1=p1[sl][ok][o], p2=p2[sl][ok][o], m1=m1[sl][ok][o], m2=m2[sl][ok][o], rv=rv[sl][ok][o]))
    return out


def nl_refit(gc, Rf, F, XPk, GMk, softk, boost, S0, sp1, wall, tail):
    """departure D4: fit the orbit parameters so that the perturbed stream matches the unperturbed sample; what is left is the bend."""
    n = len(sp1); lo = F.par - NL_HALF; hi = F.par + NL_HALF; lo[1] = max(lo[1], 0.5); cache = {}

    def res_of(L):
        if len(L["p1"]) < 10:
            return np.full(4 * n, 100.0)
        return np.concatenate([(np.interp(sp1, L["p1"], L[k]) - S0[k]) / S1.SCALES[j] for j, k in enumerate(KEYS)])

    def fun(q):
        r = res_of(loci(gc, Rf, F, [q], XPk, GMk, softk, boost)[0]); cache["x"], cache["r"] = q.copy(), r; return r

    def jac(q):
        r0 = cache["r"] if "x" in cache and np.array_equal(cache["x"], q) else fun(q); hs = np.where(q + NL_STEP <= hi, NL_STEP, -NL_STEP)
        Ls = loci(gc, Rf, F, [q + np.eye(5)[k] * hs[k] for k in range(5)], XPk, GMk, softk, boost)
        return np.stack([(res_of(L) - r0) / hs[k] for k, L in enumerate(Ls)], 1)
    sol = least_squares(fun, F.par.copy(), jac=jac, bounds=(lo, hi), loss="soft_l1", max_nfev=60)
    L = loci(gc, Rf, F, [sol.x], XPk, GMk, softk, boost)[0]; ok = len(L["p1"]) >= 10
    dp = (np.interp(sp1, L["p1"], L["p2"]) - S0["p2"]) if ok else np.full(n, np.nan)
    return dict(bend=float(np.median(dp[tail]) - np.median(dp[wall])), cost=float(2.0 * sol.cost), par=[float(v) for v in sol.x], nfev=int(sol.nfev),
                on_bound=bool(np.any(sol.x - lo < 1e-6) or np.any(hi - sol.x < 1e-6)), cover=bool(ok and L["p1"][0] <= sp1.min() and L["p1"][-1] >= sp1.max()))


def hern_I(B, a):
    x, w = np.polynomial.legendre.leggauss(64); th = 0.25 * math.pi * (x + 1.0); wt = 0.25 * math.pi * w; c = np.cos(th)
    return np.sum((c[None, :] / (np.maximum(1e-8, B)[:, None] + a * c[None, :]) ** 2) * wt[None, :], axis=1)


def flyby(gc, Rf, F, tr, kick=True):
    """the source's flyby: 500 noisy tracers, back 880 Myr, one Hernquist impulse at phi1 = 14, forward to today."""
    rng = np.random.default_rng(2026); p1s = np.linspace(-7.5, 24.0, 500); P0, V0 = at_phi1(gc, tr, p1s)
    P0 = P0 + rng.normal(0.0, 0.04, P0.shape); V0 = V0 + rng.normal(0.0, 2.0, V0.shape); dt = 0.8; n = int(round(880.0 / dt))

    def leap(Pi, Vi, sg):
        Pq, Vq = Pi.copy(), Vi.copy(); h = sg * dt; A = F.vec(Pq)
        for _ in range(n):
            Vh = Vq + 0.5 * h * A * KK; Pq = Pq + h * Vh * KK; A = F.vec(Pq); Vq = Vh + 0.5 * h * A * KK
        return Pq, Vq
    Pb, Vb = leap(P0, V0, -1.0); Msub, bk, vrel = 3.0e7, 0.50, 120.0; ah = 0.15 * (Msub / 1.0e7) ** 0.35; dvmax = 0.0
    if kick:
        ix = int(np.argmin(np.abs(p1s - 14.0))); xs, vs = Pb[ix], Vb[ix]; th = vs / np.linalg.norm(vs)
        zh = np.cross(xs, vs); zh /= np.linalg.norm(zh); rh = np.cross(th, zh); rel = Pb - (xs - bk * zh)[None, :]
        dperp = rel - (rel @ rh)[:, None] * rh[None, :]; I = hern_I(np.linalg.norm(dperp, axis=1), ah)
        dv = -(2.0 * G * Msub / vrel) * dperp * I[:, None] * (-1.0 if MUT == "M2" else 1.0)
        Vb = Vb + dv; dvmax = float(np.linalg.norm(dv, axis=1).max())
    Pf, Vf = leap(Pb, Vb, +1.0); ra, dec, d, pmra, pmdec, rv = gc.to_icrs(Pf, Vf); f1, f2, _, _ = S1.to_stream(ra, dec, pmra, pmdec, Rf)
    w = (f1 >= -7.5) & (f1 <= 24.0) & (np.abs(f2) <= 18.0); dp = f2[w] - np.interp(f1[w], tr["xp"], tr["p2"]); f1 = f1[w]
    mw = (f1 >= 7.5) & (f1 < 10.0); mt = (f1 >= 10.0) & (f1 <= 24.0)
    return float(np.median(dp[mt]) - np.median(dp[mw])), dvmax


def main():
    P("=" * 100)
    P(f"SYL2 {'GRADED RUN' if not MUT else 'MUTATION ' + MUT}: catalogued clusters and satellites as perturbers of the Sylgr stream in form B's field")
    P("information only; kappa = 1/2 FITTED; footings never pooled; the source's code is not executed")
    P("=" * 100)
    CTRL = {}; RES = dict(tag=TAG, mutate=MUT, fields={}, words={}, controls={})
    gc = S1.GC("latest"); Rf = S1.build_frame(*S1.load_track())
    J1 = json.load(open(os.path.join(S1DIR, "syl1.json"))); assert not J1["partial"]
    led = S1.read_csv(os.path.join(BND, "results", "sylgr_105_id_ledger.csv")); sp1 = S1.fcol(led, "phi1")
    wall = (sp1 >= 7.5) & (sp1 < 10.0); tail = (sp1 >= 10.0) & (sp1 <= 24.0)
    bend_of = lambda D: np.median(D[:, 0][:, tail], 1) - np.median(D[:, 0][:, wall], 1)
    gcs = S1.read_csv(os.path.join(BND, "inputs", "baumgardt_exact_165_gcs_6d.csv")); sat = S1.read_csv(os.path.join(BND, "inputs", "mw_satellites_6d.csv"))
    src = {r["name"]: r for r in S1.read_csv(os.path.join(BND, "results", "sylgr_perturbers_1gyr_exact.csv"))}
    names = [r["name"] for r in gcs] + [r["name"] for r in sat]; kind = np.array(["GC"] * len(gcs) + ["SAT"] * len(sat)); ng = len(gcs); idx = {n: i for i, n in enumerate(names)}
    cat = {k: np.concatenate([S1.fcol(gcs, k), S1.fcol(sat, k)]) for k in ("ra", "dec", "dist", "pmra", "pmdec", "rv", "mass_msun")}
    soft = np.array([0.005] * len(gcs) + [1.0] * len(sat)); mass = cat["mass_msun"]
    Pp, Vp = to_gc_vec(gc, cat["ra"], cat["dec"], cat["dist"], cat["pmra"], cat["pmdec"], cat["rv"])
    P(f"inputs: {len(gcs)} clusters, {len(sat)} satellites, {len(src)} rows in the source's sweep table; members: Wall {int(wall.sum())}, Tail {int(tail.sum())}; nodes {len(NODE_P1)}")

    # ---- fields
    hsc = S1.halo_field(1.0, 1.0); L0 = J1["lines"]["H0"]; FIELDS = {"H0": Field("H0", hsc, L0["par"], L0["bend"])}; H0TAB = H0GRID = None
    if MUT in ("", "M1"):
        pth = os.path.join(ROOT, "closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations", "psr1_field.py")
        sp = importlib.util.spec_from_file_location("psr1_field_for_syl2", pth); M = importlib.util.module_from_spec(sp)
        with contextlib.redirect_stdout(io.StringIO()):
            sp.loader.exec_module(M); grd = M.Grid(2.0); rho, _ = M.census_density("mcm"); Mc = grd.cell_mass(rho)
        for foot in ("canonical", "alt"):
            with contextlib.redirect_stdout(io.StringIO()):
                sol = M.solve(grd, Mc, a0=M.A0[foot]); Rr, zr, gRr, gzr = M.out_arrays(grd, sol, Rlo=0.05, Rhi=46.0, zhi=36.0)
            pos = zr > 0; fun = node_fun(Rr, zr[pos], -gRr[:, pos] / M.ACC, -gzr[:, pos] / M.ACC)
            a0 = float(M.A0[foot]); Mtot = float(sol["Mtot"])                     # M.A0 is already in (km/s)^2/kpc (departure D1)

            def far(Pq, a0=a0, Mtot=Mtot):
                r = np.sqrt((Pq * Pq).sum(1)); gN = M.G * Mtot / r ** 2; g = 0.5 * (gN + np.sqrt(gN * gN + 4.0 * gN * a0)); return -(g / r)[:, None] * Pq
            key = f"FB-A|{foot}"; L = J1["lines"][key]
            FIELDS[key] = F = Field(key, S1.table_field(*S1.tabulate(fun)), L["par"], L["bend"], tabfun=fun, far=far, a0=a0)
            edge = np.array([[44.9, 0.0, 0.0], [10.0, 0.0, 34.9], [44.9, 0.0, 34.9]]); gt = np.linalg.norm(F.vec(edge), axis=1); gf = np.linalg.norm(far(edge), axis=1)
            P(f"field {key}: a0 = {a0:.1f} (km/s)^2/kpc, total baryonic mass {Mtot:.4e} Msun; table against the point-mass law at the box edge (R,z) (44.9,0) (10,34.9) (44.9,34.9): "
              + ", ".join(f"{(a - b) / b:+.3f}" for a, b in zip(gt, gf)) + f"; solver grid nodes {len(Rr)} x {int(pos.sum())}")
        if not MUT:
            H0TAB = Field("H0 tabulated", hsc, L0["par"], L0["bend"], tabfun=hfun, far=halo_vec)
            Rm, Zm = np.meshgrid(Rr, zr[pos], indexing="ij"); hR, hz = hfun(Rm.ravel(), Zm.ravel())
            H0GRID = Field("H0 through the solver grid", hsc, L0["par"], L0["bend"], tabfun=node_fun(Rr, zr[pos], hR.reshape(Rm.shape), hz.reshape(Rm.shape)), far=halo_vec)

    # ---- K7 straight-line kick in zero field
    bb, aa, vv, Mk, Tk = 1.0, 0.2, 200.0, 1.0e6, 500.0; nk = int(2 * Tk / DT); x = np.zeros(3); v = np.zeros(3)
    Xp = lambda tt: np.array([bb, vv * tt * KK, 0.0]); GMk = np.array(G_PULL * Mk); sk = np.array(aa); A = pull(x - Xp(-Tk), GMk, sk)
    for s in range(nk):
        vh = v + 0.5 * DT * A * KK; x = x + DT * vh * KK; A = pull(x - Xp(-Tk + (s + 1) * DT), GMk, sk); v = vh + 0.5 * DT * A * KK
    Y = vv * Tk * KK; expk = 2.0 * G * Mk * bb / ((bb * bb + aa * aa) * vv) * (Y / math.sqrt(Y * Y + bb * bb + aa * aa))
    CTRL["K7"] = abs(v[0] / expk - 1.0) < 0.01
    P(f"K7 straight-line kick in zero field: {v[0]:.6f} km/s against 2GMb/((b^2+a^2)v) = {expk:.6f} (ratio {v[0] / expk:.5f}) -> {'PASS' if CTRL['K7'] else 'FAIL'}")

    # ---- per field: track, nodes, sweep, direct response, refit
    quick = bool(MUT); OUT = {}
    for key, F in FIELDS.items():
        tr = full_track(gc, Rf, F); Pn, Vn = at_phi1(gc, tr, NODE_P1); sw = sweep(F, Pn, Vn, Pp, Vp, NSTEP, DT); fb = F.a0 is not None
        dv_abs = 2.0 * G * mass / (np.maximum(0.01, sw["b"]) * np.maximum(10.0, sw["v"])); dv_far = 2.0 * G * mass / (np.maximum(0.01, sw["bfar"]) * np.maximum(10.0, sw["v"]))
        o = OUT[key] = dict(F=F, tr=tr, Pn=Pn, Vn=Vn, sw=sw, dv_abs=dv_abs, dv_diff=np.maximum(0.0, dv_abs - dv_far), D={}, bend={}, eff={}, refit={})
        o["D"]["N"], o["shift"], rev, ex = respond(gc, Rf, F, tr, sw, mass, soft, False, NSTEP, DT, sp1); exits = sw["exits"] + ex
        o["boost_enc"] = np.ones(len(mass))
        if fb:
            o["D"]["U"], sh2, rev2, ex2 = respond(gc, Rf, F, tr, sw, mass, soft, True, NSTEP, DT, sp1); exits += ex2; rev = max(rev, rev2)
            o["shift"] = np.maximum(o["shift"], sh2); o["boost_enc"] = 1.0 + F.a0 / np.linalg.norm(F.vec(sw["pos"]), axis=1)
        o["rev"], o["exits"], o["wb"] = rev, exits, ("U" if fb else "N")
        S0 = dict(p1=sp1, **{k: np.interp(sp1, tr["xp"], tr[k]) for k in KEYS}); base = None
        for br, D in o["D"].items():
            o["bend"][br] = bend_of(D); o["eff"][br] = o["bend"][br].copy(); o["refit"][br] = {}
            if quick:
                continue
            if base is None:
                base = S1.grade(gc, Rf, F.scalar, S0, S1.fit(gc, Rf, F.scalar, S0, x0=F.par))["bend"]; o["base"] = base
            ab = np.abs(o["bend"][br]); sel = set(int(i) for i in np.argsort(-np.where(kind == "GC", ab, -1.0))[:10]) | set(int(i) for i in np.flatnonzero(ab / F.obs >= 0.10))
            for i in sorted(sel):
                sc = min(1.0, 0.5 / max(1e-12, float(np.abs(D[i, 0]).max()))); S = dict(p1=sp1, **{k: S0[k] + sc * D[i, j] for j, k in enumerate(KEYS)})
                par = S1.fit(gc, Rf, F.scalar, S, x0=F.par); rb = (S1.grade(gc, Rf, F.scalar, S, par)["bend"] - base) / sc
                onb = bool(np.any(par - S1.B_LO < 1e-6) or np.any(S1.B_HI - par < 1e-6)); o["refit"][br][i] = dict(bend=float(rb), scale=sc, on_bound=onb); o["eff"][br][i] = rb
        o["nl"] = {br: {} for br in o["D"]}; o["nlset"] = []
        if not quick:
            big = o["shift"] > 1.0
            for D in o["D"].values():
                big = big | (np.abs(D[:, 0]).max(1) > 0.5)
            o["nlset"] = [int(i) for i in np.flatnonzero(big)]; zero = nl_refit(gc, Rf, F, sw["XP"][:, 0], np.array(0.0), 1.0, False, S0, sp1, wall, tail); o["nl_null"] = zero

            def nl(i, br, mfac=1.0):
                r = nl_refit(gc, Rf, F, sw["XP"][:, i], np.array(G_PULL * mass[i] * MASS_X * mfac), soft[i], br == "U", S0, sp1, wall, tail); r["bend"] -= zero["bend"]; return r
            for br in o["D"]:
                for i in o["nlset"]:
                    o["nl"][br][i] = nl(i, br); o["eff"][br][i] = o["nl"][br][i]["bend"]
            W = o["wb"]; ic = int(np.argmax(np.where((kind == "GC") & ~big, np.abs(o["bend"][W]), -1.0)))
            o["k8"] = dict(name=names[ic], nl=nl(ic, W)["bend"], lin=o["refit"][W][ic]["bend"], null=zero["bend"], null_cost=zero["cost"])
            if fb:
                o["lmc_light"] = nl(idx["LMC"], "U", mfac=3.0e9 / mass[idx["LMC"]])
            o["lmc_half"] = nl(idx["LMC"], W, mfac=0.5)
        wb = o["bend"][o["wb"]]; order = np.argsort(-np.abs(wb)); o["order"] = order; rfw = o["refit"][o["wb"]]; nlw = o["nl"][o["wb"]]
        P(f"\n--- {key}: observed bend {-F.obs:+.3f} deg; nodes return after 1 Gyr back and forward to {rev:.1e} kpc; node evaluations outside the table box: {exits}"
          + ("" if quick else f"; refit of the unperturbed sample leaves {base:+.5f} deg"))
        P(f"    closest cluster: {names[int(np.argmin(sw['b'][:ng]))]} at {sw['b'][:ng].min():.3f} kpc; largest cluster impulse 2GM/(bv): {dv_abs[:ng].max():.4f} km/s"
          + (f"; times form B's factor there: {(dv_abs * o['boost_enc'])[:ng].max():.4f} km/s" if fb else ""))
        P("    ten largest bends without refit: object, kind, mass, closest approach kpc, when Myr, rel. speed km/s, impulse km/s, form B factor, shift along the stream deg |"
          " bend, Newtonian pull | bend, upper bracket | bend after refit (word bracket) | share of the observed bend")
        for i in order[:10]:
            rf = rfw.get(int(i)); eff = abs(o["eff"][o["wb"]][i]) / F.obs
            P(f"    {names[i]:13s} {kind[i]:3s} {mass[i]:8.2e} b {sw['b'][i]:7.3f} t {sw['t'][i]:7.1f} v {sw['v'][i]:6.1f} dv {dv_abs[i]:8.4f} x{o['boost_enc'][i]:.2f} sh {o['shift'][i]:7.4f} | {o['bend']['N'][i]:+.5f} | "
              + (f"{o['bend']['U'][i]:+.5f}" if fb else "   n/a  ") + " | " + (f"{nlw[int(i)]['bend']:+.5f} (non-linear refit)" if int(i) in nlw else (f"{rf['bend']:+.5f} (linearised{', ON A BOUND' if rf['on_bound'] else ''})" if rf else "not refitted")) + f" | {eff:.5f}")
        if not quick:
            P("    non-linear refits (D4 to D6): object, bracket, bend deg (the observed bend is negative), cost left, evaluations, flags")
            for br in o["nl"]:
                for i, r in o["nl"][br].items():
                    P(f"      {names[i]:13s} {'upper' if br == 'U' else 'Newtonian':9s} {r['bend']:+.5f}  cost {r['cost']:.3e}  nfev {r['nfev']:3d}" + ("  ON A BOUND" if r["on_bound"] else "") + ("" if r["cover"] else "  NODES DO NOT COVER THE MEMBERS"))
            k8 = o["k8"]; P(f"    K8 pieces: zero-mass refit {k8['null']:+.6f} deg (cost {k8['null_cost']:.2e}); {k8['name']}: non-linear {k8['nl']:+.6f}, linearised {k8['lin']:+.6f} deg")
            r = o["lmc_half"]; P(f"    information: the LMC at half its catalogue mass, word bracket, non-linear refit: {r['bend']:+.5f} deg (cost {r['cost']:.2e}); the observed bend is negative")
            if fb:
                r = o["lmc_light"]; P(f"    information: the LMC at 3e9 solar masses, upper bracket, non-linear refit: {r['bend']:+.5f} deg (cost {r['cost']:.2e}), share {abs(r['bend']) / F.obs:.5f}")
        P(f"    elapsed {time.time() - T0:.0f} s")

    # ---- K1 sweep reproduction (H0), K2 flyby (H0), K3
    o = OUT["H0"]; ten = sorted([r for r in src.values() if r["kind"] == "GC"], key=lambda r: float(r["b_min_kpc"]))[:10]; k1 = True; worst = [0.0, 0.0]
    for r in ten:
        i = idx[r["name"]]; db = abs(o["sw"]["b"][i] - float(r["b_min_kpc"])); rv_ = abs(o["dv_abs"][i] / float(r["dv_abs_kms"]) - 1.0); k1 &= db < 0.05 and rv_ < 0.05
        worst = [max(worst[0], db), max(worst[1], rv_)]
    dsg = o["sw"]["b"][idx["Sagittarius"]] - float(src["Sagittarius"]["b_min_kpc"]); k1 &= abs(dsg) < 0.5; CTRL["K1"] = bool(k1)
    P(f"\nK1 sweep in H0 against the source's table, ten closest clusters: largest closest-approach difference {worst[0]:.4f} kpc, largest impulse difference {100 * worst[1]:.3f} percent; "
      f"Sagittarius {dsg:+.3f} kpc -> {'PASS' if k1 else 'FAIL'}")
    f0, _ = flyby(gc, Rf, FIELDS["H0"], o["tr"], kick=False); f1, dvm = flyby(gc, Rf, FIELDS["H0"], o["tr"], kick=True)
    CTRL["K2"] = abs(f0 - (-0.0482)) < 0.02 and abs(f1 - (-0.6809)) < 0.02
    P(f"K2 flyby in H0: no kick {f0:+.4f} (source -0.0482), kicked {f1:+.4f} (source -0.6809), largest kick {dvm:.3f} km/s -> {'PASS' if CTRL['K2'] else 'FAIL'}")
    RES["flyby"] = {"H0": dict(no_kick=f0, kicked=f1, dv_max=dvm)}
    for key in [k for k in FIELDS if k != "H0"]:
        a, _ = flyby(gc, Rf, FIELDS[key], OUT[key]["tr"], kick=False); b_, dvb = flyby(gc, Rf, FIELDS[key], OUT[key]["tr"], kick=True)
        RES["flyby"][key] = dict(no_kick=a, kicked=b_, dv_max=dvb)
        P(f"   the same dark clump in {key} (information): no kick {a:+.4f}, kicked {b_:+.4f} deg, largest kick {dvb:.3f} km/s")
    CTRL["K3"] = all(OUT[k]["rev"] < 1e-6 for k in OUT) and all(OUT[k]["exits"] == 0 for k in OUT if k != "H0")
    P(f"K3 reversibility (largest {max(OUT[k]['rev'] for k in OUT):.1e} kpc) and nodes inside the table box -> {'PASS' if CTRL['K3'] else 'FAIL'}")

    CTRL["K8"] = None if quick else all(abs(OUT[k]["k8"]["null"]) < 0.002 and abs(OUT[k]["k8"]["nl"] - OUT[k]["k8"]["lin"]) < 0.002 for k in OUT)
    if not quick:
        P(f"K8 non-linear refit: zero mass returns no bend and the linear-regime cluster agrees with the linearised refit, in every field -> {'PASS' if CTRL['K8'] else 'FAIL'}")

    def sub(key, F, ii, nstep, dt, mfac=1.0, boost=None, point=False):
        oo = OUT[key]; sw = sweep(F, oo["Pn"], oo["Vn"], Pp[ii], Vp[ii], nstep, dt)
        return bend_of(respond(gc, Rf, F, oo["tr"], sw, mass[ii] * mfac, soft[ii], (F.a0 is not None) if boost is None else boost, nstep, dt, sp1, point=point)[0])

    close = lambda new, ref, frac: (np.abs(new - ref) < 0.002) | (np.abs(new - ref) < frac * np.abs(ref))
    if not quick:
        # ---- K4 step halving, K5 tabulated field, K6 linearity, the frozen point form
        k4 = True; w4 = 0.0
        for key, F in FIELDS.items():
            oo = OUT[key]; ii = oo["order"][:10]; ref = oo["bend"][oo["wb"]][ii]; half = sub(key, F, ii, 2 * NSTEP, 0.5 * DT); k4 &= bool(np.all(close(half, ref, 0.05))); w4 = max(w4, float(np.abs(half - ref).max()))
        CTRL["K4"] = k4; P(f"K4 step halving: largest change of a top-ten bend {w4:.2e} deg -> {'PASS' if k4 else 'FAIL'}")
        oo = OUT["H0"]; ii = oo["order"][:10]; ref = oo["bend"]["N"][ii]; tb = sub("H0", H0TAB, ii, NSTEP, DT, boost=False); CTRL["K5"] = bool(np.all(close(tb, ref, 0.10)))
        P(f"K5 H0 tabulated like form B's field against analytic H0, ten largest bends: largest difference {np.abs(tb - ref).max():.2e} deg, largest relative {np.max(np.abs(tb - ref) / np.abs(ref)):.4f} -> {'PASS' if CTRL['K5'] else 'FAIL'}")
        tg = sub("H0", H0GRID, ii, NSTEP, DT, boost=False); RES["k5b"] = dict(max_abs=float(np.abs(tg - ref).max()), max_rel=float(np.max(np.abs(tg - ref) / np.abs(ref))))
        P(f"K5b (information, not a control) H0 passed through the solver's own grid: largest difference {RES['k5b']['max_abs']:.2e} deg, largest relative {RES['k5b']['max_rel']:.4f}"
          + f"; for {names[ii[0]]}: {tg[0]:+.5f} against {ref[0]:+.5f}")
        key = "FB-A|canonical"; oo = OUT[key]; ic = int(np.argmax(np.where(kind == "GC", np.abs(oo["bend"]["U"]), -1.0))); il = idx["LMC"]; ii = np.array([ic, il]); two = sub(key, FIELDS[key], ii, NSTEP, DT, mfac=2.0)
        r6 = two / oo["bend"]["U"][ii]; CTRL["K6"] = abs(r6[0] - 2.0) < 0.04
        P(f"K6 linearity in {key}: doubling the mass of {names[ic]} gives {r6[0]:.4f} times its bend -> {'PASS' if CTRL['K6'] else 'FAIL'}; the LMC (information): {r6[1]:.4f}")
        hN = OUT["H0"]["bend"]["N"]; pt = sub("H0", FIELDS["H0"], np.arange(len(names)), NSTEP, DT, boost=False, point=True); ip = int(np.argmax(np.where(kind == "GC", np.abs(pt), -1.0)))
        RES["point_form_H0"] = dict(F=float(np.abs(pt).max() / FIELDS["H0"].obs), top_cluster=names[ip], top_cluster_bend=float(pt[ip]), top_cluster_bend_extended=float(np.abs(hN[:ng]).max()))
        P(f"information: the frozen origin-point recoil in H0, no refit: largest share {RES['point_form_H0']['F']:.5f}; largest cluster bend {pt[ip]:+.5f} deg ({names[ip]}), against "
          f"{np.abs(hN[:ng]).max():.5f} deg with the extended recoil")

        # ---- errors: 100 draws for the ten clusters with the largest nominal bend in each field (no refit)
        for key, F in FIELDS.items():
            oo = OUT[key]; wb = oo["bend"][oo["wb"]]; gi = [int(i) for i in oo["order"] if kind[i] == "GC"][:10]; rng = np.random.default_rng(SEED)
            dr = {k: [] for k in ("ra", "dec", "dist", "pmra", "pmdec", "rv", "m")}
            for i in gi:
                e = lambda k, r=gcs[i]: float(r[k])
                dr["ra"].append(np.full(N_MC, e("ra"))); dr["dec"].append(np.full(N_MC, e("dec")))
                dr["dist"].append(np.maximum(0.5, e("dist") + rng.normal(0, max(0.02, e("e_dist")), N_MC)))
                dr["pmra"].append(e("pmra") + rng.normal(0, max(0.005, e("e_pmra")), N_MC)); dr["pmdec"].append(e("pmdec") + rng.normal(0, max(0.005, e("e_pmdec")), N_MC))
                dr["rv"].append(e("rv") + rng.normal(0, max(0.2, e("e_rv")), N_MC)); dr["m"].append(np.maximum(1e4, e("mass_msun") + rng.normal(0, max(1e4, e("e_mass_msun")), N_MC)))
            c = {k: np.concatenate(v_) for k, v_ in dr.items()}; Pm, Vm = to_gc_vec(gc, c["ra"], c["dec"], c["dist"], c["pmra"], c["pmdec"], c["rv"])
            sw = sweep(F, oo["Pn"], oo["Vn"], Pm, Vm, NSTEP, DT)
            bm = bend_of(respond(gc, Rf, F, oo["tr"], sw, c["m"], np.full(len(Pm), 0.005), F.a0 is not None, NSTEP, DT, sp1)[0]).reshape(len(gi), N_MC); bmin = sw["b"].reshape(len(gi), N_MC)
            oo["mc"] = {names[i]: dict(p95=float(np.percentile(np.abs(bm[j]), 95)), nominal=float(wb[i]), b_min_p05=float(np.percentile(bmin[j], 5))) for j, i in enumerate(gi)}
            P(f"\n--- {key}: error draws ({N_MC} each, no refit) for the ten clusters with the largest nominal bend: 95th percentile of |bend| deg; 5th percentile of the closest approach kpc")
            for n_, v_ in oo["mc"].items():
                P(f"    {n_:13s} nominal {v_['nominal']:+.6f}  p95 {v_['p95']:.6f}  closest approach p05 {v_['b_min_p05']:.3f}")
            P(f"    elapsed {time.time() - T0:.0f} s")
    else:
        for k in ("K4", "K5", "K6"):
            CTRL[k] = None

    # ---- words
    P("\n--- F = largest share of the observed bend that any catalogued object reaches (after the refit where one was run; D1, D4 to D6)")
    for key, F in FIELDS.items():
        oo = OUT[key]; W = oo["wb"]; fe = np.abs(oo["eff"][W]) / F.obs; iF = int(np.argmax(fe)); Fw = float(fe[iF]); fn = np.abs(oo["bend"][W]) / F.obs; iN = int(np.argmax(fn))
        Fmc = max((v_["p95"] / F.obs for v_ in oo.get("mc", {}).values()), default=0.0); FnewtE = float(np.abs(oo["eff"]["N"]).max() / F.obs); Fgc = float(fe[:ng].max()); Fgc_n = float(fn[:ng].max())
        word = None
        if key != "H0" and not quick:
            word = "SYL2-NO-KNOWN-PERTURBER" if Fw < 0.10 else ("SYL2-MINOR-CONTRIBUTOR" if Fw < 0.50 else "SYL2-CANDIDATE-PERTURBER"); RES["words"][key.split("|")[1]] = word
        rf = {br: {names[i]: v_ for i, v_ in d.items()} for br, d in oo["refit"].items()}
        RES["fields"][key] = dict(obs=F.obs, F=Fw, F_object=names[iF], F_bend=float(oo["eff"][W][iF]), F_norefit=float(fn[iN]), F_norefit_object=names[iN], F_norefit_bend=float(oo["bend"][W][iN]), F_mc=Fmc,
                                  F_newtonian=FnewtE, F_clusters=Fgc, F_clusters_norefit=Fgc_n, provisional=bool(Fmc >= 0.10), base=oo.get("base"), rev=oo["rev"], exits=oo["exits"], word=word,
                                  closest_gc=float(oo["sw"]["b"][:ng].min()), closest_gc_name=names[int(np.argmin(oo["sw"]["b"][:ng]))], mc=oo.get("mc", {}), refit=rf, nl={br: {names[i]: v_ for i, v_ in d.items()} for br, d in oo["nl"].items()}, nl_null=oo.get("nl_null"), k8=oo.get("k8"), lmc_light=oo.get("lmc_light"), lmc_half=oo.get("lmc_half"),
                                  objects={names[i]: dict(kind=str(kind[i]), mass=float(mass[i]), b_min=float(oo["sw"]["b"][i]), t_enc=float(oo["sw"]["t"][i]), v_rel=float(oo["sw"]["v"][i]),
                                                          dv_abs=float(oo["dv_abs"][i]), dv_diff=float(oo["dv_diff"][i]), boost=float(oo["boost_enc"][i]), shift=float(oo["shift"][i]),
                                                          bend_newton=float(oo["bend"]["N"][i]), bend_upper=(float(oo["bend"]["U"][i]) if "U" in oo["bend"] else None)) for i in range(len(names))})
        P(f"  {key:15s} F = {Fw:.5f} ({names[iF]}, bend {oo['eff'][W][iF]:+.5f} deg); without refit {fn[iN]:.5f} ({names[iN]}); clusters alone {Fgc:.6f} (without refit {Fgc_n:.6f}); "
          f"error draws on clusters {Fmc:.6f}; Newtonian pull {FnewtE:.5f}" + (f"  ->  {word}" if word else "  (no word)"))
    if MUT == "M1":
        Jg = json.load(open(os.path.join(HERE, "syl2.json")))
        for key in ("FB-A|canonical", "FB-A|alt"):
            ratio = RES["fields"][key]["F_norefit"] / Jg["fields"][key]["F_norefit"]; RES["fields"][key]["m1_ratio"] = ratio
            P(f"M1 (all masses x 10,000) {key}: F without refit is {ratio:.1f} times the graded value; bites if >= 100 -> {'BITES' if ratio >= 100 else 'DOES NOT BITE'}")
            rc = RES["fields"][key]["F_clusters_norefit"] / Jg["fields"][key]["F_clusters_norefit"]; RES["fields"][key]["m1_ratio_clusters"] = rc
            P(f"   information (print-only addition after the graded run): the graded value is already of order one (the Magellanic Clouds), so a hundredfold rise cannot happen; "
              f"clusters alone, without refit: {rc:.1f} times the graded value ({RES['fields'][key]['F_clusters_norefit']:.4f} against {Jg['fields'][key]['F_clusters_norefit']:.6f})")
    P("\n--- controls")
    for k in ("K1", "K2", "K3", "K4", "K5", "K6", "K7", "K8"):
        P(f"  {k}: {'PASS' if CTRL[k] else ('not run under mutation' if CTRL[k] is None else 'FAIL')}")
    ok = all(v_ for v_ in CTRL.values() if v_ is not None); RES["controls"] = CTRL
    if not MUT:
        P("  ALL CONTROLS PASS: the words above stand as frozen" if ok else "  CONTROLS DO NOT ALL PASS: the lane reads NOT EVALUABLE")
    P(f"\nelapsed {time.time() - T0:.0f} s"); P(f"EXIT {0 if ok else 1}")
    json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=lambda x: bool(x) if isinstance(x, np.bool_) else float(x))
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(LOG) + "\n"); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
