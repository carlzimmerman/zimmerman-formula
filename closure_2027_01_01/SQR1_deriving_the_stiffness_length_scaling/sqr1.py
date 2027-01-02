#!/usr/bin/env python3
"""SQR1 (FROZEN_CRITERIA.md, 1ba728bd02): routes to a stiffness length l tied to the body's MOND radius r_M = sqrt(G M_b/a0).

Routes: a1 far-field speed, a2 basin charge, b1 potential against the far end, b2 local L, b3 least curvature of the
equipotentials (b3m: mean curvature, printed only). Each route's l is compared with eps_M r_M (STF1B's eps_M) over the
test set (Milky Way on STF1B's A3 layouts with l = 1 kpc; five SPARC-like and seven small spherical bodies); one constant.

    SQR1_FEET=canonical|alt SQR1_SAB=""|S1|S2|S3 python3 -I -B sqr1.py   -> sqr1_<foot>[_SAB].out / .json

Units kpc, km/s, Msun. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np
from scipy.interpolate import RegularGridInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
FOOT = os.environ.get("SQR1_FEET", "canonical")
SAB = os.environ.get("SQR1_SAB", "")
for k in ("STF1B_SAB", "THK1B_SAB", "MPD2_SAB", "ODF1_SABOTAGE", "RSV1A_SAB", "RSV1B_SAB"):
    os.environ.pop(k, None)
os.environ["STF1B_FEET"] = FOOT
LOG = []; T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


STF = os.path.join(ROOT, "closure_2027_01_01", "STF1B_stiffness_length_self_consistent")
B = load("stf1b_ro", os.path.join(STF, "stf1b.py"))
R2 = load("rsv1b_ro", os.path.join(ROOT, "closure_2027_01_01", "RSV1_rest_solution_variants_near_sun", "rsv1_addendum2.py"))
S, GR, T = B.S, B.GR, B.T
G = B.G; R0 = B.R0; a0 = B.A0F[FOOT]; EPS = B.EPSM[FOOT]; LCAP = 10.0
LRAW = LCAP / EPS                     # D3: the 10 kpc cap acts on eps_M x the raw length, as in STF1B
C_KMS = 299792.458
H_A = 2 * math.pi * S.A0_SI[FOOT] / (C_KMS * 1e3) * S.KPC_M / 1e3        # km/s per kpc
MFAC = 2.0 if SAB == "S1" else 1.0                                        # S1: yardstick with 2 M_b


def rM(M):
    return math.sqrt(G * MFAC * M / a0)


# =============================================================== Milky Way on the grid
def mw_fields(P, l):
    """cell-centre quantities of the stiffened solution: g, Phi, rho_c, rho_b-less, Hessian pieces"""
    cr, cl = GR.cell_grads(P); L = GR.lc[None, :]
    gR = -(cr * np.cos(L) - cl * np.sin(L)); gz = -(cr * np.sin(L) + cl * np.cos(L)); g = np.hypot(gR, gz)
    Mph = B.mph_2d(P, a0); Ms = B.smooth_2d(Mph, l * l); rhoc = Ms / GR.V
    return gR, gz, g, rhoc


def sphere_mean_g(g):
    w = GR.dcos / GR.dcos.sum(); return (g * w[None, :]).sum(1)


def far_speed(rr, gm):
    """first radius going out where the mean |g| falls to a0/10: (r_Q, v_Q^2)"""
    i = np.flatnonzero(gm < a0 / 10)
    i = [k for k in i if rr[k] > 1.0][0]
    x = (math.log(a0 / 10) - math.log(gm[i - 1])) / (math.log(gm[i]) - math.log(gm[i - 1]))
    rq = math.exp(math.log(rr[i - 1]) + x * (math.log(rr[i]) - math.log(rr[i - 1])))
    return rq, rq * a0 / 10


def mw_routes(P, l, Mbt, Mb=None):
    gR, gz, g, rhoc = mw_fields(P, l)
    F0 = S.Field(GR, P); LMAX = GR.lc[-1] * (1 - 1e-9)

    def F(Rq, zq):                                    # D2: points past the last latitude centre are moved onto it
        rq = np.hypot(Rq, zq); la = np.clip(np.arctan2(zq, Rq), -LMAX, LMAX)
        return F0(rq * np.cos(la), rq * np.sin(la))
    lam = np.concatenate([-GR.lc[::-1], GR.lc])
    IP = RegularGridInterpolator((np.log(GR.rc), lam), np.concatenate([P[:, ::-1], P], 1), bounds_error=False, fill_value=None)
    rq, vq2 = far_speed(GR.rc, sphere_mean_g(g))
    Rfar = math.sqrt(vq2) / H_A
    if Rfar < GR.re[-1]:
        w = GR.dcos / GR.dcos.sum(); pm = (P * w[None, :]).sum(1)
        Pfar = float(np.interp(math.log(Rfar), np.log(GR.rc), pm))
    else:
        Pfar = vq2 * math.log(Rfar / GR.re[-1])
    rr, ll = np.meshgrid(GR.rc, GR.lc, indexing="ij"); R = rr * np.cos(ll); z = rr * np.sin(ll)
    Rd1 = MW_RD1[0]
    regs = {"disc": (R >= 0.25 * Rd1) & (R <= 2 * Rd1) & (z <= 1.0),
            "Sun": (np.abs(R - R0) <= 1.0) & (z <= 1.0),
            "outer": (rr >= 15.0) & (rr <= 50.0)}
    out = {}
    rho_b = None
    if SAB == "S3":
        rho_b = Mb / GR.V
    for name, m in regs.items():
        Rs, zs = R[m], z[m]
        gg, rc_ = g[m], rhoc[m]
        hR, hz = 0.25, 0.05
        gRp, _ = F(Rs + hR, zs); gRm, _ = F(np.maximum(Rs - hR, 1e-3), zs)
        gRu, gzu = F(Rs, zs + hz); gRd, gzd = F(Rs, zs - hz)
        g0R, g0z = F(Rs, zs)
        dgRdR = (gRp - gRm) / (Rs + hR - np.maximum(Rs - hR, 1e-3))
        dgzdz = (gzu - gzd) / (2 * hz); dgRdz = (gRu - gRd) / (2 * hz)
        HRR, Hzz, HRz, Hpp = -dgRdR, -dgzdz, -dgRdz, -g0R / Rs
        gm = np.hypot(g0R, g0z); nR, nz = -g0R / gm, -g0z / gm            # n along grad Phi
        tR, tz = -nz, nR
        ktt = (tR * tR * HRR + 2 * tR * tz * HRz + tz * tz * Hzz) / gm; kpp = Hpp / gm
        kmin = np.minimum(np.abs(ktt), np.abs(kpp))
        rho_use = rc_ if rho_b is None else rc_ + rho_b[m]
        with np.errstate(divide="ignore", invalid="ignore"):
            lb2 = np.where(rho_use > 0, gg ** 2 / (4 * math.pi * G * a0 * rho_use), LRAW); lb2 = np.minimum(lb2, LRAW)
        phi = IP(np.stack([0.5 * np.log(Rs ** 2 + zs ** 2), np.arctan2(zs, Rs)], -1))
        out[name] = dict(a1=np.full(m.sum(), vq2 / a0), a2=np.full(m.sum(), math.sqrt(G * Mbt / a0)),
                         b1=np.abs(phi - Pfar) / a0, b2=lb2, b3=gm / (a0 * kmin), b3m=2 * gm / (a0 * np.abs(ktt + kpp)))
    info = dict(rq=rq, vq=math.sqrt(vq2), Rfar=Rfar, Pfar=Pfar, rM=rM(Mbt), rM_true=math.sqrt(G * Mbt / a0))
    return out, info


MW_RD1 = [2.15]


# =============================================================== spherical bodies (law at rest)
BODIES = [("SPARC 2e11 / 4.0", 2e11, 4.0, "exp"), ("SPARC 5e10 / 3.0", 5e10, 3.0, "exp"), ("SPARC 1e10 / 5.0 (LSB)", 1e10, 5.0, "exp"),
          ("SPARC 1e9 / 2.0", 1e9, 2.0, "exp"), ("SPARC 3e8 / 1.5", 3e8, 1.5, "exp")] + [(n, M, R, "plummer") for n, M, R in T.DWARFS]


def menc(M, R, kind, r):
    if kind == "exp":
        x = r / R; return M * (1 - (1 + x) * np.exp(-x))
    return M * r ** 3 / (r * r + R * R) ** 1.5


def sph_body(M, R, kind):
    r = np.geomspace(1e-3 * R, 1e4 * R, 2000); gN = G * menc(M, R, kind, r) / r ** 2; g = T.law_g(gN, a0)
    rhoc = np.gradient(r * r * (g - gN), r) / (4 * math.pi * G * r * r)
    i = np.flatnonzero((g < a0 / 10) & (r > 0.5 * R))[0]
    x = (math.log(a0 / 10) - math.log(g[i - 1])) / (math.log(g[i]) - math.log(g[i - 1]))
    rq = math.exp(math.log(r[i - 1]) + x * (math.log(r[i]) - math.log(r[i - 1]))); vq2 = rq * a0 / 10
    Rfar = math.sqrt(vq2) / H_A
    # Phi(r) - Phi(Rfar) = -Int_r^Rfar g ; beyond the grid the law's logarithm with the last speed
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(r))])      # Int_r0^r g
    vl2 = g[-1] * r[-1]
    if Rfar <= r[-1]:
        tot = float(np.interp(Rfar, r, cum))
    else:
        tot = cum[-1] + vl2 * math.log(Rfar / r[-1])
    dphi = tot - cum                                                                     # = Phi(Rfar) - Phi(r) > 0
    rmax_around = max(5 * math.sqrt(G * M / a0), 4 * R)
    regs = {"inside": np.geomspace(0.25 * R, 2 * R, 60), "around": np.geomspace(2 * R * 1.0001, rmax_around, 60)}
    out = {}
    for name, q in regs.items():
        gq = np.exp(np.interp(np.log(q), np.log(r), np.log(g))); rc = np.interp(np.log(q), np.log(r), rhoc)
        with np.errstate(divide="ignore", invalid="ignore"):
            lb2 = np.where(rc > 0, gq ** 2 / (4 * math.pi * G * a0 * rc), LRAW); lb2 = np.minimum(lb2, LRAW)
        out[name] = dict(a1=np.full(len(q), vq2 / a0), a2=np.full(len(q), math.sqrt(G * M / a0)),
                         b1=np.interp(np.log(q), np.log(r), dphi) / a0, b2=lb2, b3=gq * q / a0, b3m=gq * q / a0)
    return out, dict(rq=rq, vq=math.sqrt(vq2), Rfar=Rfar, rM=rM(M), rM_true=math.sqrt(G * M / a0), g=g, r=r, dphi=dphi, rhoc=rhoc)


# =============================================================== satellites
def satellites(C, mw_info):
    L = B.fls1_lib(); Gs = L["G"]; a0s = L["FOOT"][FOOT]
    Z = L["vary"](L["table"]()); rows = []
    Mh = 6.6e10
    # host's potential against its far end, from the host's pull (rule on record with floor) on a log grid
    rh = np.geomspace(0.5, 5000.0, 4000); gh = B.REST(Gs * Mh / rh ** 2, a0s)
    vq2h = float(rh[np.flatnonzero(gh < a0s / 10)[0]] * a0s / 10); Rfh = math.sqrt(vq2h) / H_A
    cumh = np.concatenate([[0.0], np.cumsum(0.5 * (gh[1:] + gh[:-1]) * np.diff(rh))])
    toth = float(np.interp(Rfh, rh, cumh)) if Rfh <= rh[-1] else cumh[-1] + gh[-1] * rh[-1] * math.log(Rfh / rh[-1])
    for z in Z:
        nu, mst = L["lay"](z); Rh, Ms, d = z["Rh"], z["Ms"], z["dgc"]
        r = np.geomspace(1e-4 * Rh, 3e3 * Rh, 3000); gNs = Gs * mst(r) / r ** 2
        gext = float(B.REST(np.array([Gs * Mh / d ** 2]), a0s)[0]); gNext = Gs * Mh / d ** 2
        nue = gext / gNext
        gup = B.REST(gNs, a0s); glo = nue * gNs
        if SAB == "S2":
            gext = 0.0
        basin = "basin" if glo.max() > gext else ("no basin" if gup.max() < gext else "border")
        own = EPS * math.sqrt(Gs * Ms / a0s); host = B.LMW
        # a1: first radius beyond 0.5 Rh from the satellite's centre where the total mean |g| falls to a0/10 (D1)
        gt = np.sqrt(gext ** 2 + gup ** 2); k = np.flatnonzero((gt < a0s / 10) & (r > 0.5 * Rh))
        a1 = C["a1"] * (r[k[0]] * gt[k[0]] / a0s if len(k) else vq2h / a0s)
        # a2: own charge with a basin, host's without
        a2_static = C["a2"] * (math.sqrt(Gs * Ms / a0s) if basin != "no basin" else math.sqrt(Gs * Mh / a0s))
        a2_fall = C["a2"] * math.sqrt(Gs * Ms / a0s)
        # b1: host's depth at d against its far end, plus the satellite's own depth (external-field pull, finite; D1)
        phs = float(np.trapz(glo, r)) + nue * Gs * Ms / r[-1]
        b1 = C["b1"] * (toth - float(np.interp(d, rh, cumh)) + phs) / a0s
        # b2: local L with the host's terms
        gsh = float(np.interp(Rh, r, gup))
        rcs = float(np.interp(Rh, r, np.gradient(r * r * (gup - gNs), r) / (4 * math.pi * Gs * r * r)))
        hg2, hrho = B.host_terms(d, a0s, Gs)
        tot2 = gsh ** 2 + (0.0 if SAB == "S2" else hg2); rho = rcs + (0.0 if SAB == "S2" else hrho)
        b2 = C["b2"] * (min(tot2 / (4 * math.pi * Gs * a0s * rho), LRAW) if rho > 0 else LRAW)
        # b3: least curvature of the total equipotential at r = Rh (angle-mean field; D1)
        gtot = math.sqrt(gext ** 2 + gsh ** 2); kap = (gsh / Rh + gext / d) / gtot
        b3 = C["b3"] * gtot / (a0s * kap)
        e = dict(name=z["name"], Ms=Ms, Rh=Rh, d=d, own=own, host=host, gext_a0=gext / a0s, gmax_up=float(gup.max() / a0s), gmax_lo=float(glo.max() / a0s),
                 basin=basin, a1=a1, a2_static=a2_static, a2_fall=a2_fall, b1=b1, b2=b2, b3=b3)

        def rd(v):
            return "own" if abs(v / own - 1) <= 0.2 else ("host" if abs(v / host - 1) <= 0.2 else "neither")
        e["read"] = {k2: rd(e[k2]) for k2 in ("a1", "a2_static", "a2_fall", "b1", "b2", "b3")}
        rows.append(e)
    return rows


# =============================================================== known answers
def known():
    ok = {}
    # K2, K3: analytic deep-law point mass
    M = 1e10; r = np.geomspace(1.0, 1e4, 4000); vf2 = math.sqrt(G * M * a0); g = vf2 / r; rm = math.sqrt(G * M / a0)
    i = np.flatnonzero(g < a0 / 10)[0]; rq = r[i]; lq = rq * g[i] / a0
    ok["K2"] = abs(lq / rm - 1) <= 1e-3
    rr = 100 * rm; gq = vf2 / rr; kap = 1 / rr; rho = vf2 / (4 * math.pi * G * rr ** 2)
    ok["K3"] = abs(gq / (a0 * kap) / rm - 1) <= 1e-3 and abs(gq ** 2 / (4 * math.pi * G * a0 * rho) / rm - 1) <= 1e-3
    # K4 log potential
    Rf = 3000.0; rs = np.array([1.0, 3.0, 10.0])
    phi = lambda x: vf2 * np.log(x)
    ratio = (phi(Rf) - phi(rs)) / (phi(Rf) - phi(2 * rs)); ok["K4"] = bool(np.all(np.abs(ratio - np.log(Rf / rs) / np.log(Rf / (2 * rs))) <= 1e-6))
    return ok, (lq / rm, gq / (a0 * kap) / rm)


def k5():
    s = S.solve(GR, GR.cell_mass(S.plummer(1e10, 0.3)), a0); P = s["P"]; F = S.Field(GR, P)
    worst = 0.0
    for rr in (5.0, 10.0, 20.0, 50.0):
        for lat in np.radians([5, 20, 40, 59]):
            R, z = rr * math.cos(lat), rr * math.sin(lat)
            gR, gz = [float(np.asarray(v).ravel()[0]) for v in F(np.array([R]), np.array([z]))]
            h = 0.02 * rr
            gRu, gzu = [float(np.asarray(v).ravel()[0]) for v in F(np.array([R]), np.array([z + h]))]
            gRd, gzd = [float(np.asarray(v).ravel()[0]) for v in F(np.array([R]), np.array([z - h]))]
            gRp, _ = [float(np.asarray(v).ravel()[0]) for v in F(np.array([R + h]), np.array([z]))]
            gRm, _ = [float(np.asarray(v).ravel()[0]) for v in F(np.array([R - h]), np.array([z]))]
            HRR, Hzz, HRz, Hpp = -(gRp - gRm) / (2 * h), -(gzu - gzd) / (2 * h), -(gRu - gRd) / (2 * h), -gR / R
            gm = math.hypot(gR, gz); nR, nz = -gR / gm, -gz / gm; tR, tz = -nz, nR
            ktt = (tR * tR * HRR + 2 * tR * tz * HRz + tz * tz * Hzz) / gm; kpp = Hpp / gm
            km = min(abs(ktt), abs(kpp)); worst = max(worst, abs(km * rr - 1))
    return worst <= 0.02, worst


# =============================================================== main
ROUTES = ("a1", "a2", "b1", "b2", "b3", "b3m")


def main():
    say(f"SQR1 ({FOOT}{', SABOTAGE ' + SAB if SAB else ''}); frozen page 1ba728bd02; eps_M {EPS:.4f}; H_a {H_A * 1e3:.2f} km/s/Mpc; a0 {S.A0_SI[FOOT]:.4e} m/s^2")
    R = dict(foot=FOOT, sab=SAB, eps=EPS)
    okk, kv = known(); k5ok, k5w = k5()
    say(f"K2 far-field speed on a deep-law point mass: l/r_M = {kv[0]:.5f}: {'PASS' if okk['K2'] else 'FAIL'}")
    say(f"K3 curvature and L forms at 100 r_M: {kv[1]:.5f}: {'PASS' if okk['K3'] else 'FAIL'}")
    say(f"K4 log potential ratio: {'PASS' if okk['K4'] else 'FAIL'}")
    say(f"K5 grid curvature on a round Plummer field: worst |kappa_min r - 1| = {k5w:.4f}: {'PASS' if k5ok else 'FAIL'}")
    R["known"] = dict(okk, K5=k5ok, K5w=k5w)
    a3 = json.load(open(os.path.join(STF, f"stf1b_a3_{FOOT}.json")))
    lays = [(e["Rd1"], e["s"], e["b"]) for e in a3["rows"] if e["all"]]
    say(f"A3 layouts that pass every window ({FOOT}): {lays}")
    pts = {r: [] for r in ROUTES}; lab = []; per = []
    k1 = None
    for (Rd1, s, b) in lays:
        t = time.time(); MW_RD1[0] = Rd1
        rho = R2.layout(Rd1, 2.0, True, s, b); Mb = GR.cell_mass(rho); Mbt = 4 * math.pi * Mb.sum()
        P0 = S.solve(GR, Mb, a0)["P"]; l = B.LMW * math.sqrt(Mbt / B.MMW); o = B.sc_2d(Mb, P0, a0, l=l)
        p4 = B.phi400(o["P"])
        if (Rd1, s, b) == (2.15, 1.15, 1.0):
            ref = {"canonical": 298.8, "alt": 304.5}[FOOT]; k1 = abs(p4 / ref - 1) <= 2e-3
            say(f"K1 STF1B A3 reproduced: Phi400 {p4:.2f} vs {ref}: {'PASS' if k1 else 'FAIL'}")
        out, info = mw_routes(o["P"], l, Mbt, Mb)
        say(f"  MW Rd1 {Rd1} s {s} b {b}: M_b {Mbt:.3e}, r_M {info['rM_true']:.2f} kpc, l {l:.3f}, conv {o['conv']}; r_Q {info['rq']:.1f} kpc, v_Q {info['vq']:.1f} km/s, R_far {info['Rfar']:.0f} kpc  [{time.time() - t:.0f} s]")
        for reg, d in out.items():
            for rt in ROUTES:
                q = d[rt] / (EPS * info["rM"]) * EPS        # q = l_route / r_M  (route constant absorbs eps)
                pts[rt].append(q)
            lab.append((f"MW {Rd1}/{s}/{b}", reg, len(d["a1"])))
    for name, M, Rr, kind in BODIES:
        out, info = sph_body(M, Rr, kind)
        for reg, d in out.items():
            for rt in ROUTES:
                pts[rt].append(d[rt] / info["rM"])
            lab.append((name, reg, len(d["a1"])))
    C = {}; R["routes"] = {}
    say("\nRoutes: q = l_route / r_M(body) over the test set; one constant C = median; PASS iff every point within 20 % of C")
    say(f"  {'route':5s} {'C':>8s} {'worst |q/C-1|':>14s} {'p5/C':>6s} {'p95/C':>6s}  word")
    for rt in ROUTES:
        allq = np.concatenate(pts[rt]); c = float(np.median(allq)); C[rt] = c
        dev = np.abs(allq / c - 1); w = "PASSES" if dev.max() <= 0.20 else "FAILS"
        R["routes"][rt] = dict(C=c, worst=float(dev.max()), p5=float(np.percentile(allq, 5) / c), p95=float(np.percentile(allq, 95) / c),
                               word=w if rt != "b3m" else w + " (printed only)",
                               per=[dict(body=b_, region=g_, med=float(np.median(q_) / c), lo=float(q_.min() / c), hi=float(q_.max() / c)) for (b_, g_, n_), q_ in zip(lab, pts[rt])])
        say(f"  {rt:5s} {c:8.4f} {dev.max():14.3f} {R['routes'][rt]['p5']:6.3f} {R['routes'][rt]['p95']:6.3f}  {R['routes'][rt]['word']}")
    say("\nPer body and region: median, min, max of q/C")
    for rt in ROUTES:
        say(f"  route {rt}:")
        for e in R["routes"][rt]["per"]:
            flag = "" if (e["lo"] >= 0.8 and e["hi"] <= 1.2) else "   <- out"
            say(f"     {e['body']:26s} {e['region']:7s} {e['med']:7.3f} {e['lo']:7.3f} {e['hi']:7.3f}{flag}")
    if SAB == "S1":
        say("S1: per-body medians of q with 2 M_b in the yardstick (compare with the clean run): printed above")
    say("\nSatellites (FLS1's 31), readings: own = within 20 % of eps_M r_M(own), host = within 20 % of 1.0 kpc")
    sats = satellites({k: EPS / C[k] for k in C}, None)       # l = (eps_M / C) x the route's length: matches eps_M r_M on the median
    cnt = {k: {"own": 0, "host": 0, "neither": 0} for k in ("a1", "a2_static", "a2_fall", "b1", "b2", "b3")}
    nb = {"basin": 0, "no basin": 0, "border": 0}
    for e in sats:
        nb[e["basin"]] += 1
        for k in cnt:
            cnt[k][e["read"][k]] += 1
    say(f"  basins in the host's static frame: {nb}")
    for k in cnt:
        say(f"  {k:10s} {cnt[k]}")
    for e in sorted(sats, key=lambda e: e["d"]):
        say(f"     {e['name']:22s} d {e['d']:6.1f} Ms {e['Ms']:.1e} Rh {e['Rh'] * 1e3:6.0f} pc  g_ext/a0 {e['gext_a0']:.3f} max g_up {e['gmax_up']:.3f} g_lo {e['gmax_lo']:.3f} {e['basin']:8s}"
            f" own {e['own'] * 1e3:6.1f} pc | a1 {e['a1']:.3f} a2s {e['a2_static']:.3f} b1 {e['b1']:.2f} b2 {e['b2']:.3f} b3 {e['b3']:.3f} kpc")
    R["sats"] = sats; R["sat_counts"] = cnt; R["basins"] = nb; R["K1"] = k1
    if SAB == "S3":
        say("S3: route b2 with rho_b + rho_c in the Milky Way: compare disc medians with the clean run")
    json.dump(R, open(os.path.join(HERE, f"sqr1_{FOOT}{'_' + SAB if SAB else ''}.json"), "w"), indent=1,
              default=lambda x: float(x) if isinstance(x, (np.floating, np.integer)) else (bool(x) if isinstance(x, np.bool_) else str(x)))
    say(f"run time {time.time() - T0:.0f} s")
    open(os.path.join(HERE, f"sqr1_{FOOT}{'_' + SAB if SAB else ''}.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
