#!/usr/bin/env python3
"""SYL1: the Sylgr stream bend with form B's own Milky Way field as an eighth model.

Criteria: FROZEN_CRITERIA.md (committed alone); departures: DEPARTURES.md (D1, before this script).
The source's recipe (Zenodo 10.5281/zenodo.25418494) is re-implemented here from its text;
the source's code is never imported or executed. kappa = 1/2 is FITTED; footings never pooled;
information only; no gate word moves.

Run:  python3 -I -B syl1.py            (graded)
      MUTATE=M1|M2|M3|M4 python3 -I -B syl1.py   (mutation twins; separate outputs)
"""
import os, sys, json, math, time, csv, io, contextlib, hashlib, importlib.util
import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
EXT = os.path.join(ROOT, "_external_data", "alba_sylgr_zenodo_25418494")
BND = os.path.join(EXT, "extracted", "gaia-dr4-desi-sylgr-6d-stream-bend")
TARBALL = os.path.join(EXT, "gaia-dr4-desi-sylgr-6d-stream-bend-v1.0.0.tar.gz")
MUT = os.environ.get("MUTATE", "")
assert MUT in ("", "M1", "M2", "M3", "M4")
TAG = "syl1" if not MUT else f"syl1_MUTATE_{MUT}"
T0 = time.time()
LOG = []
STATE = {"partial": False, "missing": None}


def P(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


# ---------------------------------------------------------------- constants (the source's values)
KPC_MYR_PER_KMS = 1.0 / 977.79222168
G = 4.30091727e-6                      # kpc (km/s)^2 / Msun
K_PM = 4.740470463533348               # km/s per (mas/yr kpc)
A0_SI = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
SEED = 20261220
B_BOOT = 300
N_MOCK = 200
RA0 = 178.313
P_INIT = np.array([-2.15, 3.55, -14.85, -13.70, -188.5])
B_LO = np.array([-5.0, 2.2, -20.0, -18.0, -210.0])
B_HI = np.array([1.0, 5.5, -10.0, -10.0, -165.0])
SCALES = (1.0, 0.40, 0.30, 5.0)
SEED_ORBIT = (178.313, -2.041, 3.60, -14.83, -13.68, -189.1)


# ---------------------------------------------------------------- data
def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def fcol(rows, k):
    return np.array([float(r[k]) if r[k] not in ("", "nan", "None") else np.nan for r in rows])


def load_track():
    ra, dec = [], []
    with open(os.path.join(BND, "inputs", "sylgr_galstreams_track.ecsv")) as f:
        head = None
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            if head is None:
                head = line.strip().split(","); ia, idc = head.index("ra"), head.index("dec"); continue
            q = line.strip().split(","); ra.append(float(q[ia])); dec.append(float(q[idc]))
    return np.array(ra), np.array(dec)


def build_frame(ra_deg, dec_deg, flip=False):
    r, d = np.deg2rad(ra_deg), np.deg2rad(dec_deg)
    xyz = np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])
    _, _, vt = np.linalg.svd(xyz, full_matrices=False)
    ez = vt[2].copy()
    if ez[2] < 0:
        ez = -ez
    mid = xyz[len(xyz) // 2]
    ex = mid - np.dot(mid, ez) * ez; ex /= np.linalg.norm(ex)
    ey = np.cross(ez, ex); ey /= np.linalg.norm(ey)
    rm = math.atan2(mid[1], mid[0]); era = np.array([-math.sin(rm), math.cos(rm), 0.0])
    if np.dot(ey, era) < 0:
        ez = -ez; ey = np.cross(ez, ex)
    if flip:                                   # mutation M4: pole reversed, handedness kept
        ez = -ez; ey = np.cross(ez, ex)
    return np.vstack([ex, ey, ez])


def to_stream(ra_deg, dec_deg, pmra, pmdec, R):
    ra, dec = np.deg2rad(ra_deg), np.deg2rad(dec_deg)
    cra, sra, cd, sd = np.cos(ra), np.sin(ra), np.cos(dec), np.sin(dec)
    x, y, z = cd * cra, cd * sra, sd
    xs, ys, zs = (R[i, 0] * x + R[i, 1] * y + R[i, 2] * z for i in range(3))
    p1 = np.rad2deg(np.arctan2(ys, xs)); p2 = np.rad2deg(np.arcsin(np.clip(zs, -1, 1)))
    vx = pmra * (-sra) + pmdec * (-sd * cra); vy = pmra * cra + pmdec * (-sd * sra); vz = pmdec * cd
    vxs, vys, vzs = (R[i, 0] * vx + R[i, 1] * vy + R[i, 2] * vz for i in range(3))
    a, b = np.deg2rad(p1), np.deg2rad(p2)
    m1 = -np.sin(a) * vxs + np.cos(a) * vys
    m2 = -np.sin(b) * np.cos(a) * vxs - np.sin(b) * np.sin(a) * vys + np.cos(b) * vzs
    return p1, p2, m1, m2


class GC:
    """affine ICRS <-> astropy Galactocentric, for a named default set."""

    def __init__(self, name):
        import astropy.units as u
        from astropy.coordinates import SkyCoord, galactocentric_frame_defaults
        galactocentric_frame_defaults.set(name)
        c = SkyCoord(x=[0., 1, 0, 0] * u.kpc, y=[0., 0, 1, 0] * u.kpc, z=[0., 0, 0, 1] * u.kpc,
                     v_x=[0., 1, 0, 0] * u.km / u.s, v_y=[0., 0, 1, 0] * u.km / u.s, v_z=[0., 0, 0, 1] * u.km / u.s,
                     representation_type="cartesian", differential_type="cartesian", frame="icrs").galactocentric
        g = np.array([c.x.to_value(u.kpc), c.y.to_value(u.kpc), c.z.to_value(u.kpc)])
        gv = np.array([c.v_x.to_value(u.km / u.s), c.v_y.to_value(u.km / u.s), c.v_z.to_value(u.km / u.s)])
        self.name = name; self.pos = g[:, 0].copy(); self.vel = gv[:, 0].copy()
        self.M = np.column_stack([g[:, 1] - g[:, 0], g[:, 2] - g[:, 0], g[:, 3] - g[:, 0]])

    def to_gc(self, ra, dec, d, pmra, pmdec, rv):
        a, b = math.radians(ra), math.radians(dec)
        ca, sa, cb, sb = math.cos(a), math.sin(a), math.cos(b), math.sin(b)
        Ph = np.array([d * cb * ca, d * cb * sa, d * sb])
        vra, vde = pmra * d * K_PM, pmdec * d * K_PM
        Vh = np.array([rv * cb * ca - vra * sa - vde * sb * ca, rv * cb * sa + vra * ca - vde * sb * sa, rv * sb + vde * cb])
        return self.M @ Ph + self.pos, self.M @ Vh + self.vel

    def to_icrs(self, Pg, Vg):
        Ph = (Pg - self.pos[None, :]) @ self.M; Vh = (Vg - self.vel[None, :]) @ self.M
        x, y, z = Ph.T; vx, vy, vz = Vh.T
        d = np.sqrt(x * x + y * y + z * z); ds = np.maximum(1e-9, d)
        ra = np.rad2deg(np.arctan2(y, x)) % 360.0; dec = np.rad2deg(np.arcsin(np.clip(z / ds, -1, 1)))
        a, b = np.deg2rad(ra), np.deg2rad(dec); ca, sa, cb, sb = np.cos(a), np.sin(a), np.cos(b), np.sin(b)
        rv = vx * cb * ca + vy * cb * sa + vz * sb
        vra = -vx * sa + vy * ca; vde = -vx * sb * ca - vy * sb * sa + vz * cb
        return ra, dec, d, vra / ds / K_PM, vde / ds / K_PM, rv


# ---------------------------------------------------------------- fields: scalar acc(x, y, z) in (km/s)^2/kpc
def halo_field(fh=1.0, qz=1.0):
    sqrt, log = math.sqrt, math.log

    def acc(x, y, z):
        R2 = x * x + y * y
        r = sqrt(R2 + z * z + 1e-12)
        fb = -G * 5.0e9 / (r * (r + 0.6) ** 2)
        zb = sqrt(z * z + 0.28 * 0.28); az = 3.0 + zb; dd = (R2 + az * az) ** 1.5
        gd = -G * 6.8e10 / dd
        m = sqrt(R2 + (z / qz) ** 2 + 1e-12); um = m / 16.0
        fhh = -G * (4.37e11 * fh) * (log(1.0 + um) - um / (1.0 + um)) / (m * m * m)
        return (fb * x + fhh * x + gd * x, fb * y + fhh * y + gd * y, fb * z + fhh * (z / (qz * qz)) + gd * z * (az / zb))
    acc.exits = [0]
    return acc


TR_LO, TR_HI, TZ_HI, TD = 0.2, 45.0, 35.0, 0.05
TR = TR_LO + TD * np.arange(int(round((TR_HI - TR_LO) / TD)) + 1)
TZ = TD * np.arange(int(round(TZ_HI / TD)) + 1)


def table_field(gR_in, gz_in):
    """gR_in, gz_in: inward-positive magnitudes on (TR, TZ). Bilinear, scalar."""
    A = gR_in.tolist(); Bz = gz_in.tolist(); nR, nz = len(TR), len(TZ); sqrt = math.sqrt
    exits = [0]

    def acc(x, y, z):
        R = sqrt(x * x + y * y); a = abs(z)
        fi = (R - TR_LO) / TD; fj = a / TD
        if fi < 0 or fi > nR - 1.000001 or fj > nz - 1.000001:
            exits[0] += 1
            fi = min(max(fi, 0.0), nR - 1.000001); fj = min(fj, nz - 1.000001)
        i = int(fi); j = int(fj); tx = fi - i; ty = fj - j
        A0, A1 = A[i], A[i + 1]; B0, B1 = Bz[i], Bz[i + 1]
        gR = (A0[j] * (1 - tx) + A1[j] * tx) * (1 - ty) + (A0[j + 1] * (1 - tx) + A1[j + 1] * tx) * ty
        gz = (B0[j] * (1 - tx) + B1[j] * tx) * (1 - ty) + (B0[j + 1] * (1 - tx) + B1[j + 1] * tx) * ty
        Rs = R if R > 1e-9 else 1e-9
        return (-gR * x / Rs, -gR * y / Rs, -gz if z > 0 else (gz if z < 0 else 0.0))
    acc.exits = exits
    return acc


def tabulate(fun):
    """fun(R1d, z1d) -> inward-positive (gR, gz); evaluated on the flattened grid in chunks."""
    RR, ZZ = np.meshgrid(TR, TZ, indexing="ij"); Rf, zf = RR.ravel(), ZZ.ravel()
    gR = np.empty_like(Rf); gz = np.empty_like(Rf)
    for s in range(0, len(Rf), 40000):
        a, b = fun(Rf[s:s + 40000], zf[s:s + 40000]); gR[s:s + 40000] = a; gz[s:s + 40000] = b
    return gR.reshape(RR.shape), gz.reshape(RR.shape)


def table_check(fun, acc, n=400, seed=1):
    rng = np.random.default_rng(seed); R = rng.uniform(3.0, 30.0, n); z = rng.uniform(0.05, 25.0, n)
    a, b = fun(R, z); worst = 0.0
    for k in range(n):
        ax, ay, az = acc(R[k], 0.0, z[k]); g = math.hypot(a[k], b[k])
        worst = max(worst, math.hypot(-ax - a[k], -az - b[k]) / g)
    return worst


# ---------------------------------------------------------------- orbit, fit, bend
def orbit(gc, acc, par, dt, tspan=60.0, ra0=RA0):
    P0, V0 = gc.to_gc(ra0, par[0], par[1], par[2], par[3], par[4])
    n = int(round(tspan / dt)); out = np.empty((2 * n + 1, 6)); out[n, :3] = P0; out[n, 3:] = V0
    for sign in (-1.0, 1.0):
        x, y, z = P0; vx, vy, vz = V0; hk = sign * dt * KPC_MYR_PER_KMS
        ax, ay, az = acc(x, y, z)
        for k in range(1, n + 1):
            vx += 0.5 * hk * ax; vy += 0.5 * hk * ay; vz += 0.5 * hk * az
            x += hk * vx; y += hk * vy; z += hk * vz
            ax, ay, az = acc(x, y, z)
            vx += 0.5 * hk * ax; vy += 0.5 * hk * ay; vz += 0.5 * hk * az
            out[n + int(sign) * k] = (x, y, z, vx, vy, vz)
    return out


def track(gc, R, acc, par, dt, lo=-15.0):
    o = orbit(gc, acc, par, dt)
    ra, dec, d, pmra, pmdec, rv = gc.to_icrs(o[:, :3], o[:, 3:])
    p1, p2, m1, m2 = to_stream(ra, dec, pmra, pmdec, R)
    ok = (p1 >= lo) & (p1 <= 26.0) & (np.abs(p2) <= 18.0)
    if int(ok.sum()) < 10:
        return None
    oo = np.argsort(p1[ok])
    return dict(x=p1[ok][oo], p2=p2[ok][oo], m1=m1[ok][oo], m2=m2[ok][oo], rv=rv[ok][oo], d=d[ok][oo])


def resid(tr, S):
    return (S["p2"] - np.interp(S["p1"], tr["x"], tr["p2"]), S["m1"] - np.interp(S["p1"], tr["x"], tr["m1"]),
            S["m2"] - np.interp(S["p1"], tr["x"], tr["m2"]), S["rv"] - np.interp(S["p1"], tr["x"], tr["rv"]))


def fit(gc, R, acc, S, x0=None, lo=B_LO, hi=B_HI):
    n = len(S["p1"])

    def res(par):
        tr = track(gc, R, acc, par, 0.25)
        if tr is None:
            return np.full(4 * n, 100.0)
        r = resid(tr, S)
        return np.concatenate([r[k] / SCALES[k] for k in range(4)])
    x0 = P_INIT if x0 is None else np.clip(x0, lo + 1e-9, hi - 1e-9)
    sol = least_squares(res, x0, bounds=(lo, hi), loss="soft_l1", max_nfev=80)
    return sol.x.copy()


def grade(gc, R, acc, S, par, swap=False):
    tr = track(gc, R, acc, par, 0.15)
    if tr is None:
        return dict(bend=float("nan"), C=float("inf"), tr=None)
    r = resid(tr, S); p1 = S["p1"]
    gb = (p1 >= -7.0) & (p1 < 7.5); gw = (p1 >= 7.5) & (p1 < 10.0); gt = (p1 >= 10.0) & (p1 <= 24.0)
    if swap:
        gw, gt = gt, gw
    z = np.concatenate([r[k] / SCALES[k] for k in range(4)])
    C = float(np.sum(2.0 * (np.sqrt(1.0 + z * z) - 1.0)))
    med = lambda a, g: float(np.median(a[g])) if g.any() else float("nan")
    out = dict(bend=med(r[0], gt) - med(r[0], gw), C=C, tr=tr, r=r,
               groups={nm: [med(r[k], g) for k in range(4)] for nm, g in (("Body", gb), ("Wall", gw), ("Tail", gt))},
               n=(int(gb.sum()), int(gw.sum()), int(gt.sum())))
    return out


def on_bound(par, lo=B_LO, hi=B_HI):
    w = hi - lo
    return bool(np.any((par - lo) < 1e-3 * w) or np.any((hi - par) < 1e-3 * w))


def subsample(S, idx):
    return {k: v[idx] for k, v in S.items()}


# ---------------------------------------------------------------- main
def main():
    P("=" * 100)
    P(f"SYL1 {'GRADED RUN' if not MUT else 'MUTATION ' + MUT}: Sylgr stream bend, form B's Milky Way field as an eighth model")
    P("information only; kappa = 1/2 FITTED; footings never pooled; the source's code is not executed")
    P("=" * 100)
    CTRL = {}

    # ---- K0 data
    sz = os.path.getsize(TARBALL); md5 = hashlib.md5(open(TARBALL, "rb").read()).hexdigest()
    led = read_csv(os.path.join(BND, "results", "sylgr_105_id_ledger.csv"))
    ids = [int(r["dr4_source_id"]) for r in led]                       # exact integers
    CTRL["K0"] = (sz == 10668588 and md5 == "09cec0f47488c45179ca7e9a90ea0bb2" and len(led) == 105 and len(set(ids)) == 105)
    P(f"K0 data: size {sz}, md5 {md5}, ledger rows {len(led)}, distinct DR4 ids {len(set(ids))} -> {'PASS' if CTRL['K0'] else 'FAIL'}")
    S = dict(p1=fcol(led, "phi1"), p2=fcol(led, "phi2"), m1=fcol(led, "mu_phi1"), m2=fcol(led, "mu_phi2"), rv=fcol(led, "vrad"))
    plx, eplx = fcol(led, "plx_dr4"), fcol(led, "eplx_dr4")

    # ---- frame and K2
    tra, tdec = load_track(); R = build_frame(tra, tdec, flip=(MUT == "M4"))
    q1, q2, _, _ = to_stream(fcol(led, "ra_dr4"), fcol(led, "dec_dr4"), fcol(led, "pmra_dr4"), fcol(led, "pmdec_dr4"), R)
    dmax = float(max(np.max(np.abs(q1 - S["p1"])), np.max(np.abs(q2 - S["p2"]))))
    nb, nw, nt = int(((q1 >= -7) & (q1 < 7.5)).sum()), int(((q1 >= 7.5) & (q1 < 10)).sum()), int(((q1 >= 10) & (q1 <= 24)).sum())
    CTRL["K2"] = ((nb, nw, nt) == (71, 21, 13) and dmax < 1e-6)
    P(f"K2 groups from this lane's own frame: Body {nb} Wall {nw} Tail {nt} (expected 71/21/13); max |phi - ledger phi| {dmax:.2e} deg -> {'PASS' if CTRL['K2'] else 'FAIL'}")

    # ---- halo lines and K1 (also fixes the solar-parameter set, D1.2)
    src = {r["potential"]: r for r in read_csv(os.path.join(BND, "results", "sylgr_potential_stress_tests.csv"))}
    HALO = [("H0", "Custom_BulgeDiskNFW_fiducial", 1.0, 1.0), ("Hq07", "Oblate_halo_qz0.70", 1.0, 0.70), ("Hq14", "Prolate_halo_qz1.40", 1.0, 1.40),
            ("Hm06", "Light_halo_0.60x", 0.60, 1.0), ("Hm16", "Heavy_halo_1.60x", 1.60, 1.0)]
    LINES = {}; gc = None
    for name in ("latest", "pre-v4.0"):
        g_try = GC(name)
        accH = halo_field(0.0 if MUT == "M2" else 1.0, 1.0)
        par = fit(g_try, R, accH, S); gr = grade(g_try, R, accH, S, par, swap=(MUT == "M1"))
        tb, td = float(src[HALO[0][1]]["delta_dp2_tail_minus_wall_deg"]), float(src[HALO[0][1]]["d0_kpc"])
        P(f"  solar set '{name}': Sun at {np.round(g_try.pos, 4)} kpc, v {np.round(g_try.vel, 2)} km/s; H0 bend {gr['bend']:+.4f} (source {tb:+.4f}), d0 {par[1]:.4f} (source {td:.4f})")
        if gc is None and abs(gr["bend"] - tb) < 0.05 and abs(par[1] - td) < 0.02:
            gc = g_try
        if gc is None and name == "pre-v4.0":
            gc = GC("latest")                       # no set reproduces: K1 will fail below
        if gc is not None:
            break
    P(f"  solar parameter set used for every line: '{gc.name}'")
    k1 = True
    for key, sname, fh, qz in HALO:
        acc = halo_field(0.0 if (MUT == "M2" and key == "H0") else fh, qz)
        par = fit(gc, R, acc, S); gr = grade(gc, R, acc, S, par, swap=(MUT == "M1"))
        tb, td = float(src[sname]["delta_dp2_tail_minus_wall_deg"]), float(src[sname]["d0_kpc"])
        ok = abs(gr["bend"] - tb) < 0.05 and abs(par[1] - td) < 0.02; k1 &= ok
        LINES[key] = dict(acc=acc, par=par, g=gr, kind="halo")
        P(f"K1 {key:5s} bend {gr['bend']:+.4f} vs source {tb:+.4f} (diff {gr['bend'] - tb:+.4f}); d0 {par[1]:.4f} vs {td:.4f} (diff {par[1] - td:+.4f}); C {gr['C']:.3f} {'ok' if ok else 'MISS'}")
    CTRL["K1"] = bool(k1)
    P(f"K1 reproduction of five source lines within 0.05 deg and 0.02 kpc -> {'PASS' if k1 else 'FAIL'}")
    if MUT == "M1":
        P(f"M1 (Wall and Tail swapped): bend(H0) = {LINES['H0']['g']['bend']:+.4f}; bites if > +2.0 -> {'BITES' if LINES['H0']['g']['bend'] > 2.0 else 'DOES NOT BITE'}")

    # ---- form B fields
    env_m = os.environ.pop("MUTATE", None)          # the record's tools must not see this lane's mutation switch
    k3 = True; k6 = True; mult = 10.0 if MUT == "M3" else 1.0
    # FB-A: the PSR1 solver, re-run for a larger output box
    pth = os.path.join(ROOT, "closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations", "psr1_field.py")
    spec = importlib.util.spec_from_file_location("psr1_field_for_syl1", pth); M = importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()):
        spec.loader.exec_module(M)
        grd = M.Grid(2.0); rho, _ = M.census_density("mcm"); Mc = grd.cell_mass(rho)
    from scipy.interpolate import RegularGridInterpolator as RGI

    def psr_table(sol):
        Rr, zr, gRr, gzr = M.out_arrays(grd, sol, Rlo=0.05, Rhi=46.0, zhi=36.0)
        pos = zr > 0
        fR = RGI((Rr, zr[pos]), -gRr[:, pos] / M.ACC, bounds_error=False, fill_value=None)
        fz = RGI((Rr, zr[pos]), -gzr[:, pos] / M.ACC, bounds_error=False, fill_value=None)
        fun = lambda Rq, zq: (fR(np.column_stack([Rq, zq])), fz(np.column_stack([Rq, zq])))
        return fun
    REC_A = {"canonical": 215.3, "alt": 220.5}
    FB = {}
    for foot in ("canonical", "alt"):
        with contextlib.redirect_stdout(io.StringIO()):
            sol = M.solve(grd, Mc, a0=M.A0[foot] * mult)
            Rd, zd, gRd, gzd = M.out_arrays(grd, sol); Fd = dict(R=Rd, z=zd, gR=gRd, gz=gzd); v0 = M.vc(Fd, M.R0)
        st = np.load(os.path.join(os.path.dirname(pth), "psr1_fields", f"L_{foot}__mcm.npz"))
        den = max(np.max(np.abs(st["g_R"])), np.max(np.abs(st["g_z"])))
        same = st["g_R"].shape == gRd.shape
        rel = float(max(np.max(np.abs(st["g_R"] - gRd)), np.max(np.abs(st["g_z"] - gzd))) / den) if same else float("inf")
        ok3 = abs(v0 - REC_A[foot]) < 0.5; ok6 = rel < 1e-3
        if not MUT == "M3":
            k6 &= ok6
        k3 &= ok3
        P(f"K3 FB-A  {foot:9s} Vc(R0={M.R0}) = {v0:.2f} km/s (record {REC_A[foot]}) diff {v0 - REC_A[foot]:+.2f} {'ok' if ok3 else 'MISS'}; K6 rebuilt vs stored table max rel {rel:.2e} {'ok' if ok6 else 'MISS'}")
        fun = psr_table(sol); gRt, gzt = tabulate(fun); acc = table_field(gRt, gzt)
        FB[("FB-A", foot)] = dict(acc=acc, tabchk=table_check(fun, acc))
    with contextlib.redirect_stdout(io.StringIO()):
        solN = M.solve(grd, Mc)
    funN = psr_table(solN); gRt, gzt = tabulate(funN); accN = table_field(gRt, gzt)
    # FB-v, FB-phi, FB-PD: the sealed DR4 readings (CFG553), prefix of the script up to the end of class Pred
    cpth = os.path.join(ROOT, "campaign_fresh_gravity", "CFG553_sealed_gaia_dr4_predictions", "cfg553_predict.py")
    txt = open(cpth).read(); cut = txt.index("\ndef sigz2("); N5 = {"__file__": cpth, "__name__": "cfg553_prefix_for_syl1"}
    cwd = os.getcwd(); os.chdir(os.path.dirname(cpth)); PRED = {}
    REC = {"RMv": {"canonical": 226.4, "alt": 231.7}, "RMphi": {"canonical": 212.2, "alt": 217.3}, "PD": {"canonical": 212.3, "alt": 217.7}}
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(txt[:cut], cpth, "exec"), N5)
            if MUT == "M3":
                for ft in ("canonical", "alt"):
                    N5["A0"][ft] = N5["A0"][ft] * 10.0
            PRED = {(kind, ft): N5["Pred"](kind, "B1_s1", ft) for kind in ("RMv", "RMphi", "PD") for ft in ("canonical", "alt")}
    except FileNotFoundError as e:                  # departure D2: an input file of CFG532 is not on this machine
        STATE["partial"] = True; STATE["missing"] = os.path.basename(str(e.filename))
    finally:
        os.chdir(cwd)
    if STATE["partial"]:
        P(f"*** PARTIAL RUN (D2): the sealed DR4 readings FB-v, FB-phi, FB-PD could not be built: missing input file '{STATE['missing']}' of CFG532.")
        P("*** Only FB-A (the six-rule law solved as a field equation) is run. No lane word is claimed in this run.")
    R0c = float(N5["R0"]) if PRED else float("nan")
    for (kind, ft), pr in PRED.items():
        v0 = float(np.atleast_1d(pr.vc(np.array([R0c])))[0]); ok3 = abs(v0 - REC[kind][ft]) < 0.5
        if kind == "RMv":
            k3 &= ok3                                 # the criteria name FB-v and FB-A; the other two are printed
        P(f"K3 FB-{ {'RMv': 'v', 'RMphi': 'phi', 'PD': 'PD'}[kind]:3s} {ft:9s} Vc(R0={R0c}) = {v0:.2f} km/s (record {REC[kind][ft]}) diff {v0 - REC[kind][ft]:+.2f} {'ok' if ok3 else 'MISS'}{'' if kind == 'RMv' else ' (printed, not in K3)'}")
        fun = (lambda Rq, zq, pr=pr: tuple(np.asarray(a, float) for a in pr.gRz(Rq, zq)))
        gRt, gzt = tabulate(fun); acc = table_field(gRt, gzt)
        FB[({"RMv": "FB-v", "RMphi": "FB-phi", "PD": "FB-PD"}[kind], ft)] = dict(acc=acc, tabchk=table_check(fun, acc))
    if env_m is not None:
        os.environ["MUTATE"] = env_m
    CTRL["K3"] = bool(k3); CTRL["K6"] = bool(k6)
    P(f"K3 field (FB-v and FB-A reproduce the record's circular speed within 0.5 km/s) -> {'PASS' if k3 else 'FAIL'}")
    P(f"K6 rebuilt FB-A table equals the stored PSR1 table within 1e-3 -> {'PASS' if k6 else 'FAIL'}" + ("  (not judged under M3)" if MUT == "M3" else ""))
    P("  table interpolation, largest relative difference from its source at 400 random points: " + ", ".join(f"{k[0]}/{k[1][:3]} {v['tabchk']:.1e}" for k, v in FB.items()))
    if MUT == "M3":
        P("M3 (a0 x 10): K3 must fail by more than 5 km/s -> see the diffs above")

    # ---- fits of the form B lines
    for (nm, ft), d in FB.items():
        key = f"{nm}|{ft}"; par = fit(gc, R, d["acc"], S); gr = grade(gc, R, d["acc"], S, par, swap=(MUT == "M1"))
        LINES[key] = dict(acc=d["acc"], par=par, g=gr, kind="formB", foot=ft, reading=nm)
    par = fit(gc, R, accN, S); LINES["N0"] = dict(acc=accN, par=par, g=grade(gc, R, accN, S, par, swap=(MUT == "M1")), kind="info")
    w = B_HI - B_LO; c = 0.5 * (B_HI + B_LO); lo_w, hi_w = c - 0.75 * w, c + 0.75 * w
    for key in [k for k in list(LINES) if LINES[k]["kind"] != "halo"]:
        L = LINES[key]
        if key.startswith("FB-A|") or on_bound(L["par"]):
            pw = fit(gc, R, L["acc"], S, x0=L["par"], lo=lo_w, hi=hi_w)
            LINES[key + "|w"] = dict(acc=L["acc"], par=pw, g=grade(gc, R, L["acc"], S, pw, swap=(MUT == "M1")), kind="info-wide", foot=L.get("foot"), reading=L.get("reading"))
    P("\n--- lines (best-fit orbit through ra = 178.313: dec, d, pmra, pmdec, RV | bend | cost C | on a bound?)")
    for key, L in LINES.items():
        g = L["g"]; p = L["par"]
        P(f"  {key:22s} dec {p[0]:+.3f} d {p[1]:.3f} pm ({p[2]:+.3f}, {p[3]:+.3f}) RV {p[4]:+.2f} | bend {g['bend']:+.3f} deg | C {g['C']:8.2f} | bound {'YES' if on_bound(p) and not key.endswith('|w') else 'no'} | table exits {L['acc'].exits[0]}")
    P("\n--- residual medians per group (phi2 deg, mu1 mas/yr, mu2 mas/yr, RV km/s)")
    for key, L in LINES.items():
        if L["g"]["tr"] is None:
            continue
        P(f"  {key:22s} " + " | ".join(f"{nm} " + " ".join(f"{v:+.2f}" for v in L["g"]["groups"][nm]) for nm in ("Body", "Wall", "Tail")))

    # ---- K4 integrator
    k4 = True; worst = 0.0; back = 0.0
    for key, L in LINES.items():
        if L["g"]["tr"] is None:
            continue
        tr2 = track(gc, R, L["acc"], L["par"], 0.075); r2 = S["p2"] - np.interp(S["p1"], tr2["x"], tr2["p2"]); p1 = S["p1"]
        gw = (p1 >= 7.5) & (p1 < 10); gt = (p1 >= 10) & (p1 <= 24)
        if MUT == "M1":
            gw, gt = gt, gw
        b2 = float(np.median(r2[gt]) - np.median(r2[gw])); worst = max(worst, abs(b2 - L["g"]["bend"]))
        o = orbit(gc, L["acc"], L["par"], 0.15)                       # forward 60 Myr, then back from the end point
        x, y, z, vx, vy, vz = o[-1]; n = (len(o) - 1) // 2; hk = -0.15 * KPC_MYR_PER_KMS; ax, ay, az = L["acc"](x, y, z)
        for _ in range(n):
            vx += 0.5 * hk * ax; vy += 0.5 * hk * ay; vz += 0.5 * hk * az
            x += hk * vx; y += hk * vy; z += hk * vz
            ax, ay, az = L["acc"](x, y, z)
            vx += 0.5 * hk * ax; vy += 0.5 * hk * ay; vz += 0.5 * hk * az
        back = max(back, math.sqrt((x - o[n, 0]) ** 2 + (y - o[n, 1]) ** 2 + (z - o[n, 2]) ** 2))
    k4 = worst < 0.01 and back < 1e-6; CTRL["K4"] = bool(k4)
    P(f"\nK4 integrator: largest change of a bend on halving the step {worst:.2e} deg (< 0.01); forward-then-back return {back:.2e} kpc (< 1e-6) -> {'PASS' if k4 else 'FAIL'}")

    RES = dict(tag=TAG, mutate=MUT, solar_set=gc.name, controls={}, lines={}, words={})
    if MUT:
        CTRL["K5"] = None
        for k, v in CTRL.items():
            P(f"  control {k}: {'PASS' if v else ('not run under mutation' if v is None else 'FAIL')}")
        RES["controls"] = CTRL
        RES["lines"] = {k: dict(par=[float(x) for x in L["par"]], bend=L["g"]["bend"], C=L["g"]["C"]) for k, L in LINES.items()}
        finish(RES, all(v for v in CTRL.values() if v is not None)); return

    # ---- K5 null and injection on H0's fitted orbit (D1.1)
    rng = np.random.default_rng(SEED + 5); L0 = LINES["H0"]; tr0 = L0["g"]["tr"]; r0 = L0["g"]["r"]; p1 = S["p1"]
    strata = [p1 < 7.5, (p1 >= 7.5) & (p1 < 10), (p1 >= 10) & (p1 <= 24)]
    sig = np.zeros((4, len(p1)))
    for g in strata:
        for k in range(4):
            sig[k, g] = 1.4826 * np.median(np.abs(r0[k][g] - np.median(r0[k][g])))
    base = dict(p1=p1.copy(), p2=np.interp(p1, tr0["x"], tr0["p2"]), m1=np.interp(p1, tr0["x"], tr0["m1"]),
                m2=np.interp(p1, tr0["x"], tr0["m2"]), rv=np.interp(p1, tr0["x"], tr0["rv"]))
    inj = {k: v.copy() for k, v in base.items()}; inj["p2"][strata[2]] += -2.78
    exp_null = grade(gc, R, L0["acc"], base, fit(gc, R, L0["acc"], base, x0=L0["par"]))["bend"]
    exp_inj = grade(gc, R, L0["acc"], inj, fit(gc, R, L0["acc"], inj, x0=L0["par"]))["bend"]
    rec = {"null": [], "inj": []}
    for _ in range(N_MOCK):
        noise = [rng.normal(0, 1, len(p1)) * sig[k] for k in range(4)]
        for nm, b in (("null", base), ("inj", inj)):
            m = dict(p1=p1, p2=b["p2"] + noise[0], m1=b["m1"] + noise[1], m2=b["m2"] + noise[2], rv=b["rv"] + noise[3])
            rec[nm].append(grade(gc, R, L0["acc"], m, fit(gc, R, L0["acc"], m, x0=L0["par"]))["bend"])
    mn, sn = float(np.mean(rec["null"])), float(np.std(rec["null"], ddof=1)); mi, si = float(np.mean(rec["inj"])), float(np.std(rec["inj"], ddof=1))
    k5 = abs(mn - exp_null) < 3 * sn / math.sqrt(N_MOCK) and abs(mi - exp_inj) < 3 * si / math.sqrt(N_MOCK); CTRL["K5"] = bool(k5)
    P(f"K5 mocks ({N_MOCK} each): null mean {mn:+.4f} (noise-free {exp_null:+.4f}, se {sn / math.sqrt(N_MOCK):.4f}, spread {sn:.3f}); injected -2.78: mean {mi:+.4f} (noise-free {exp_inj:+.4f}, se {si / math.sqrt(N_MOCK):.4f}); absorbed fraction {1 - exp_inj / -2.78:.3f} -> {'PASS' if k5 else 'FAIL'}")
    P(f"   elapsed {time.time() - T0:.0f} s")

    # ---- bootstrap (paired)
    rng = np.random.default_rng(SEED); idxs = []
    for _ in range(B_BOOT):
        idxs.append(np.concatenate([rng.choice(np.flatnonzero(g), int(g.sum()), replace=True) for g in strata]))
    BKEYS = [k for k, L in LINES.items() if L["kind"] in ("halo", "formB") or k == "N0"]
    BB = {k: np.empty(B_BOOT) for k in BKEYS}; BC = {k: np.empty(B_BOOT) for k in BKEYS}
    for b, idx in enumerate(idxs):
        Sb = subsample(S, idx)
        for k in BKEYS:
            L = LINES[k]; g = grade(gc, R, L["acc"], Sb, fit(gc, R, L["acc"], Sb, x0=L["par"])); BB[k][b] = g["bend"]; BC[k][b] = g["C"]
        if (b + 1) % 50 == 0:
            P(f"   bootstrap {b + 1}/{B_BOOT}, elapsed {time.time() - T0:.0f} s")

    # ---- words
    P("\n--- Q1 BEND and Q2 TRACK (paired bootstrap, B = 300; d and D are against H0)")
    b0 = LINES["H0"]["g"]["bend"]; C0 = LINES["H0"]["g"]["C"]
    for k in BKEYS:
        L = LINES[k]; g = L["g"]; sb = float(np.nanstd(BB[k], ddof=1)); d = g["bend"] - b0; sd = float(np.nanstd(BB[k] - BB["H0"], ddof=1))
        D = g["C"] - C0; sD = float(np.nanstd(BC[k] - BC["H0"], ddof=1))
        if abs(g["bend"]) < 2 * sb:
            q1 = "BEND REMOVED"
        elif k == "H0" or abs(d) <= 2 * sd:
            q1 = "BEND REMAINS"
        else:
            q1 = "BEND CHANGED (SMALLER)" if abs(g["bend"]) < abs(b0) else "BEND CHANGED (LARGER)"
        def q2w(ref):
            DD = g["C"] - LINES[ref]["g"]["C"]; ss = float(np.nanstd(BC[k] - BC[ref], ddof=1))
            return "FORM B FITS THE TRACK AS WELL" if abs(DD) <= 2 * ss else ("HALO FIELD CLOSER" if DD > 0 else "FORM B CLOSER")
        q2 = q2w("H0") if k != "H0" else "-"
        frag = (k != "H0" and L["kind"] == "formB" and any(q2w(r) != q2 for r in ("Hq07", "Hq14", "Hm06", "Hm16")))
        L["word"] = dict(q1=q1, q2=q2, fragile=bool(frag), bend=g["bend"], sigma_b=sb, d=d, sigma_d=sd, C=g["C"], D=D, sigma_D=sD)
        P(f"  {k:16s} bend {g['bend']:+.3f} +- {sb:.3f} | d {d:+.3f} +- {sd:.3f} | C {g['C']:8.2f} D {D:+8.2f} +- {sD:.2f} | {q1} / {q2}{' FRAGILE' if frag else ''}")
        if L["kind"] == "formB":                   # print-only: the pairwise numbers behind the FRAGILE flag
            L["word"]["pairs"] = {}
            for r in ("H0", "Hq07", "Hq14", "Hm06", "Hm16"):
                DD = g["C"] - LINES[r]["g"]["C"]; ss = float(np.nanstd(BC[k] - BC[r], ddof=1)); L["word"]["pairs"][r] = dict(D=DD, sigma_D=ss, word=q2w(r))
            P("  " + " " * 16 + " cost against each halo line: " + "; ".join(f"{r} {v['D']:+.2f} +- {v['sigma_D']:.2f} ({v['word']})" for r, v in L["word"]["pairs"].items()))
    for ft in ("canonical", "alt"):
        ws = {nm: LINES[f"{nm}|{ft}"]["word"] for nm in ("FB-A", "FB-v", "FB-phi", "FB-PD") if f"{nm}|{ft}" in LINES}
        s1 = {w["q1"] for w in ws.values()}; s2 = {w["q2"] for w in ws.values()}
        if len(ws) < 4:
            word = "NO LANE WORD (partial run, D2: %d of 4 readings)" % len(ws)
        else:
            word = f"SYL1-{s1.pop()}/{s2.pop()}" if (len(s1) == 1 and len(s2) == 1) else "SYL1-SPLIT-BY-READING"
        if word.startswith("SYL1-") and word != "SYL1-SPLIT-BY-READING" and any(w["fragile"] for w in ws.values()):
            word += " (FRAGILE)"
        RES["words"][ft] = dict(word=word, readings={nm: f"{w['q1']} / {w['q2']}{' FRAGILE' if w['fragile'] else ''}" for nm, w in ws.items()})
        P(f"  LANE WORD [{ft}]: {word}   " + "; ".join(f"{nm}: {v}" for nm, v in RES["words"][ft]["readings"].items()))

    # ---- Q3 parallax (information)
    P("\n--- Q3 parallax (information): DR4 parallax minus 1/d of the fitted orbit, 105 stars, no zero-point correction")
    for k in BKEYS:
        tr = LINES[k]["g"]["tr"]
        if tr is None:
            continue
        dd = plx - 1.0 / np.interp(S["p1"], tr["x"], tr["d"]); w = 1 / eplx ** 2
        LINES[k]["plx"] = dict(mean=float(np.sum(w * dd) / np.sum(w)), err=float(1 / math.sqrt(np.sum(w))), chi2=float(np.sum((dd / eplx) ** 2)))
        P(f"  {k:16s} weighted mean {LINES[k]['plx']['mean']:+.4f} +- {LINES[k]['plx']['err']:.4f} mas; chi2 {LINES[k]['plx']['chi2']:.1f} / 105")

    # ---- Q4 (information)
    wN = LINES["N0"]["word"]
    P(f"\n--- Q4 (information): N0 (same baryons, Newton, no halo): bend {wN['bend']:+.3f} +- {wN['sigma_b']:.3f}; D vs H0 {wN['D']:+.2f} +- {wN['sigma_D']:.2f}; "
      + "; ".join(f"C(N0) - C(FB-A {ft[:3]}) = {LINES['N0']['g']['C'] - LINES[f'FB-A|{ft}']['g']['C']:+.2f}" for ft in ("canonical", "alt")))
    RES["q4"] = {}
    for ft in ("canonical", "alt"):                # print-only: the paired scatter of that difference
        dd = LINES["N0"]["g"]["C"] - LINES[f"FB-A|{ft}"]["g"]["C"]; ss = float(np.nanstd(BC["N0"] - BC[f"FB-A|{ft}"], ddof=1)); RES["q4"][ft] = dict(D=dd, sigma_D=ss)
        P(f"    C(N0) - C(FB-A {ft}) = {dd:+.2f} +- {ss:.2f} (paired bootstrap)")

    # ---- Q5 membership (information)
    P("\n--- Q5 membership (information): re-selection from the 26,281-star strip with the source's cuts")
    st = read_csv(os.path.join(BND, "inputs", "sylgr_desi_dr1_strip_unique.csv")); sid = np.array([int(r["source_id"]) for r in st], dtype=object)
    s1, s2, sm1, sm2 = to_stream(fcol(st, "ra"), fcol(st, "dec"), fcol(st, "pmra"), fcol(st, "pmdec"), R); feh = fcol(st, "feh"); srv = fcol(st, "vrad")
    rng_ok = (s1 >= -8) & (s1 <= 24) & (feh <= -1.95) & (feh >= -3.5)
    def select(acc, par, ra0=RA0, lo=-15.0):
        o = orbit(gc, acc, par, 0.15, ra0=ra0); ra, dec, d, pa, pd, rv = gc.to_icrs(o[:, :3], o[:, 3:]); a1, a2, b1, b2 = to_stream(ra, dec, pa, pd, R)
        ok = (a1 >= lo) & (a1 <= 26) & (np.abs(a2) <= 18); oo = np.argsort(a1[ok]); x = a1[ok][oo]
        m = rng_ok & (np.abs(s2 - np.interp(s1, x, a2[ok][oo])) <= 4.5) & (np.hypot(sm1 - np.interp(s1, x, b1[ok][oo]), sm2 - np.interp(s1, x, b2[ok][oo])) <= 2.2) & (np.abs(srv - np.interp(s1, x, rv[ok][oo])) <= 22.0)
        return m
    led3 = {int(r["dr3_source_id"]) for r in led}
    m_seed = select(LINES["H0"]["acc"], np.array(SEED_ORBIT[1:]), ra0=SEED_ORBIT[0], lo=-14.0); set_seed = set(sid[m_seed].tolist())
    P(f"  seed orbit in H0 (the source's selection): {int(m_seed.sum())} stars; in common with the ledger's 105: {len(set_seed & led3)}")
    RES["q5"] = dict(seed=int(m_seed.sum()), seed_in_ledger=len(set_seed & led3))
    for key in ("H0", "FB-A|canonical", "FB-A|alt"):
        L = LINES[key]; m = select(L["acc"], L["par"]); ss = set(sid[m].tolist())
        Sx = dict(p1=s1[m], p2=s2[m], m1=sm1[m], m2=sm2[m], rv=srv[m]); px = fit(gc, R, L["acc"], Sx, x0=L["par"]); gx = grade(gc, R, L["acc"], Sx, px)
        RES["q5"][key] = dict(n=int(m.sum()), survive=len(ss & set_seed), enter=len(ss - set_seed), leave=len(set_seed - ss), bend=gx["bend"], groups=gx.get("n"))
        P(f"  around {key:15s} own best-fit orbit: {int(m.sum())} stars; of the seed set {len(ss & set_seed)} stay, {len(set_seed - ss)} leave, {len(ss - set_seed)} enter; bend of that sample {gx['bend']:+.3f} deg (Body/Wall/Tail {gx.get('n')})")

    P("\n--- controls")
    for k in ("K0", "K1", "K2", "K3", "K4", "K5", "K6"):
        P(f"  {k}: {'PASS' if CTRL[k] else 'FAIL'}")
    allok = all(CTRL[k] for k in ("K0", "K1", "K2", "K3", "K4", "K5", "K6"))
    P(f"  ALL CONTROLS {'PASS: the words above stand as frozen (with D1)' if allok else 'DO NOT ALL PASS: the lane reads NOT EVALUABLE'}")
    RES["controls"] = CTRL; RES["k5"] = dict(null_mean=mn, null_sd=sn, null_expected=exp_null, inj_mean=mi, inj_sd=si, inj_expected=exp_inj)
    RES["lines"] = {k: dict(par=[float(x) for x in L["par"]], bend=L["g"]["bend"], C=L["g"]["C"], groups=L["g"].get("groups"), word=L.get("word"), plx=L.get("plx"),
                            table_exits=L["acc"].exits[0], on_bound=on_bound(L["par"]) and not k.endswith("|w")) for k, L in LINES.items()}
    finish(RES, allok)


def finish(RES, ok):
    tag = TAG + ("_partial" if STATE["partial"] else "")
    RES["partial"] = STATE["partial"]; RES["missing_input"] = STATE["missing"]
    if STATE["partial"]:
        P("PARTIAL RUN (D2): one reading of four; controls are judged on what could be built; no lane word is claimed.")
    P(f"\nelapsed {time.time() - T0:.0f} s")
    P(f"EXIT {0 if ok else 1}")
    with open(os.path.join(HERE, tag + ".json"), "w") as f:
        json.dump(RES, f, indent=1, default=lambda o: bool(o) if isinstance(o, np.bool_) else float(o))
    with open(os.path.join(HERE, tag + ".out"), "w") as f:
        f.write("\n".join(LOG) + "\n")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
