#!/usr/bin/env python3
"""HLZ1 driver (spec: FROZEN_CRITERIA.md). Run from anywhere, one process:
    OMP_NUM_THREADS=1 nice -n 15 python3 -I hlz1_run.py <stage>
stages: controls | mutate | grid | sparc | hud | frida | agc | mw | ladder | mutate4 | report
Each solve is checkpointed in work/<key>.json (resumes after SIGTERM). kappa = 1/2, 5.41, L* FITTED; footings never
pooled; adopts nothing; changes no gate word."""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
import json, math, time, signal, shutil, subprocess, csv
import numpy as np
from scipy.optimize import nnls

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import hlz1_core as C  # noqa: E402

WORK = os.path.join(HERE, "work"); os.makedirs(WORK, exist_ok=True)
STAGE = sys.argv[1] if len(sys.argv) > 1 else ""
FOOT = ("canonical", "alt")
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))
try:
    _n = os.nice(0)
    if _n < 15: os.nice(15 - _n)
except OSError:
    pass
LOG = []


def P(s=""):
    print(s, flush=True); LOG.append(str(s))


def rel(p):
    return os.path.join(REPO, p)


def free_mem_gb():
    try:
        out = subprocess.run(["vm_stat"], capture_output=True, text=True).stdout
        pg = 16384; d = {}
        for ln in out.splitlines()[1:]:
            k, _, v = ln.partition(":")
            try: d[k.strip()] = int(v.strip().rstrip("."))
            except ValueError: pass
        return (d.get("Pages free", 0) + d.get("Pages inactive", 0) + d.get("Pages speculative", 0)) * pg / 1e9
    except Exception:
        return 99.0


def yield_if_needed():
    if STOP["flag"]:
        P("SIGTERM: checkpointed, exiting"); sys.exit(0)
    while free_mem_gb() < 3.0 or shutil.disk_usage(REPO).free / 1e9 < 20.0:
        P(f"yield: free mem {free_mem_gb():.1f} GB, disk {shutil.disk_usage(REPO).free / 1e9:.0f} GB; sleeping 60 s")
        time.sleep(60)
        if STOP["flag"]:
            sys.exit(0)


def ck(key, fn):
    path = os.path.join(WORK, key + ".json")
    if os.path.exists(path):
        return json.load(open(path))
    yield_if_needed()
    t = time.time(); r = fn(); r["dt"] = time.time() - t
    json.dump(r, open(path + ".tmp", "w")); os.replace(path + ".tmp", path)
    return r


def solve_all(g, rho, a0, region, mut=None):
    """Newton, QUMOND, AQUAL on one grid for one density. Returns (phiN, phiQ, phiA, its, change, Mt)."""
    Mc = g.cell_mass(rho); Mt = 2 * float(Mc.sum())
    bcN = C.phi_newton_point(Mt); bcL = C.phi_law_point(Mt, a0)
    phiN, phiQ = C.solve_qumond(g, Mc, bcN, bcL, a0, mut=mut)
    phiA, it, ch = C.solve_aqual(g, Mc, bcN if (mut or {}).get("newton_bc") else bcL, a0, phiQ, region=region, mut=mut,
                                 stop=lambda: STOP["flag"] and sys.exit(0))
    return phiN, phiQ, phiA, it, ch, Mt


def shifts(g, phiN, phiQ, phiA, R, a0):
    gN = C.midplane_gR(g, phiN, R); gQ = C.midplane_gR(g, phiQ, R); gA = C.midplane_gR(g, phiA, R)
    law = C.nu(gN / a0) * gN
    with np.errstate(invalid="ignore", divide="ignore"):
        SA = np.log10(gA / law); SQ = np.log10(gQ / law)
    return dict(R=list(map(float, R)), gN=gN.tolist(), gQ=gQ.tolist(), gA=gA.tolist(), y=(gN / a0).tolist(),
                SA=SA.tolist(), SQ=SQ.tolist())


def disc_grid_for(Lmin, hmin, Rgrade, f=1.0, bfac=1.0):
    return C.Grid(dR=Lmin / 25 * f, R_u=1.5 * Rgrade, dz0=hmin / 6 * f, fmax=300 * Rgrade * bfac, growth=1.05)


# ===================================================================== controls K0
def k0a(mut=None):
    a0 = C.A0["canonical"]; M, b = 1e10, 1.0
    g = C.Grid(dR=b / 40, R_u=8 * b, dz0=b / 40, fmax=12000 * b, z_u=8 * b, growth=1.04)
    phiN, phiQ, phiA, it, ch, Mt = solve_all(g, C.plummer(M, b), a0, region=200, mut=mut)
    r = np.array([0.3, 0.5, 1, 2, 5, 10, 20, 30.0])
    gN = C.G * M * r / (r * r + b * b) ** 1.5; law = C.nu(gN / a0) * gN
    eQ = C.midplane_gR(g, phiQ, r) / law - 1; eA = C.midplane_gR(g, phiA, r) / law - 1
    eN = C.midplane_gR(g, phiN, r) / gN - 1
    return dict(r=r.tolist(), y=(gN / a0).tolist(), eN=eN.tolist(), eQ=eQ.tolist(), eA=eA.tolist(), its=it, change=ch,
                maxQ=float(np.max(np.abs(eQ))), maxA=float(np.max(np.abs(eA))), cells=g.N)


def k0b(mut=None):
    a0 = C.A0["canonical"]; h = 0.3; Sig = 3e7                     # Msun/kpc^2 (30 Msun/pc^2): y spans ~0.3 -> deep
    bc0 = "dir0" if (mut or {}).get("dir0") else "sym"
    g = C.Grid(dR=1.0, R_u=3.0, dz0=h / 80, fmax=3.0, fmax_z=400 * h, z_u=4 * h, growth=1.03, geom="cart", bcR="neu",
               bcz="dir", bc0=bc0)
    rho = lambda R, z: Sig / (2 * h) * np.exp(-np.abs(z) / h)
    Mc = g.cell_mass(rho); zero = lambda R, z: np.zeros_like(np.asarray(R, float))
    phiN, phiQ = C.solve_qumond(g, Mc, zero, zero, a0)
    phiA, it, ch = C.solve_aqual(g, Mc, zero, a0, phiQ)
    z = np.array([0.2, 0.5, 1, 2, 5, 10, 20.0]) * h
    gN = 2 * math.pi * C.G * Sig * (1 - np.exp(-z / h)); law = C.nu(gN / a0) * gN
    eQ = C.vertical_gz_1d(g, phiQ, z) / law - 1; eA = C.vertical_gz_1d(g, phiA, z) / law - 1
    return dict(z=z.tolist(), y=(gN / a0).tolist(), eQ=eQ.tolist(), eA=eA.tolist(), its=it, change=ch,
                maxQ=float(np.max(np.abs(eQ))), maxA=float(np.max(np.abs(eA))))


def k0c():
    a0 = C.A0["canonical"]; Rd = 1.0; lam_tot = 1e9                 # Msun per kpc of length
    g = C.Grid(dR=Rd / 40, R_u=6 * Rd, dz0=1.0, fmax=400 * Rd, fmax_z=3.0, growth=1.03, bcR="dir", bcz="neu")
    rho = lambda R, z: lam_tot / (2 * math.pi * Rd * Rd) * np.exp(-R / Rd) * np.ones_like(z)
    Mc = g.cell_mass(rho); zero = lambda R, z: np.zeros_like(np.asarray(R, float))
    phiN, phiQ = C.solve_qumond(g, Mc, zero, zero, a0)
    phiA, it, ch = C.solve_aqual(g, Mc, zero, a0, phiQ)
    R = np.array([0.2, 0.5, 1, 2, 5, 10, 20.0]) * Rd
    lam = lam_tot * (1 - np.exp(-R / Rd) * (1 + R / Rd))
    gN = 2 * C.G * lam / R; law = C.nu(gN / a0) * gN
    gQ = C.midplane_gR(g, phiQ, R); gA = C.midplane_gR(g, phiA, R)
    eQ = gQ / law - 1; eA = gA / law - 1
    return dict(R=R.tolist(), y=(gN / a0).tolist(), eQ=eQ.tolist(), eA=eA.tolist(), its=it, change=ch,
                maxQ=float(np.max(np.abs(eQ))), maxA=float(np.max(np.abs(eA))))


def k0d():
    a0 = C.A0["canonical"]; out = {}
    # (i) AQUAL path with mu = 1 equals the Newton solve (Newton boundary values)
    M, b = 1e10, 1.0
    g = C.Grid(dR=b / 20, R_u=8 * b, dz0=b / 20, fmax=3000 * b, z_u=8 * b, growth=1.06)
    Mc = g.cell_mass(C.plummer(M, b)); Mt = 2 * float(Mc.sum())
    phiN, _ = C.solve_newton(g, Mc, C.phi_newton_point(Mt))
    phi1, it, ch = C.solve_aqual(g, Mc, C.phi_newton_point(Mt), a0, phiN * 0.9, mut={"mu_one": True}, region=200)
    r = np.array([0.3, 1, 3, 10.0])
    d = C.midplane_gR(g, phi1, r) / C.midplane_gR(g, phiN, r) - 1
    out["i_max"] = float(np.max(np.abs(d)))
    # (ii) Miyamoto-Nagai Newton vs analytic
    for ba in (0.1, 0.3):
        a = 1.0; bb = ba * a; Mm = 1e10
        g = C.Grid(dR=a / 40, R_u=12 * a, dz0=bb / 10, fmax=3000 * a, growth=1.04)
        Mc = g.cell_mass(C.mn_density(Mm, a, bb))
        phiN, _ = C.solve_newton(g, Mc, C.mn_phi(Mm, a, bb))
        R = np.array([0.3, 0.5, 1, 2, 5, 10.0]) * a
        e = C.midplane_gR(g, phiN, R) / C.mn_gR(Mm, a, bb, R) - 1
        out[f"mn_{ba}"] = dict(R=R.tolist(), e=e.tolist(), max=float(np.max(np.abs(e))), mass_frac=2 * float(Mc.sum()) / Mm)
    return out


def k0e():
    a0 = C.A0["canonical"]; a = 1.0; bb = 0.02; Mm = 3e9
    g = C.Grid(dR=a / 40, R_u=12 * a, dz0=bb / 8, fmax=3000 * a, growth=1.04)
    phiN, phiQ, phiA, it, ch, Mt = solve_all(g, C.mn_density(Mm, a, bb), a0, region=200)
    R = np.array([0.5, 1, 2, 4.0]) * a; z = np.full(len(R), 5 * bb)
    gRN, gzN = C.field_at(g, phiN, R, z); gRA, gzA = C.field_at(g, phiA, R, z)
    n = np.hypot(gRN, gzN); bm = C.nu(n / a0)
    eR = gRA / (bm * gRN) - 1; ez = gzA / (bm * gzN) - 1
    gRA0 = C.midplane_gR(g, phiA, R); gRN0 = C.midplane_gR(g, phiN, R)
    return dict(R=R.tolist(), z=z.tolist(), eR=eR.tolist(), ez=ez.tolist(), max=float(max(np.max(np.abs(eR)), np.max(np.abs(ez)))),
                inplane_SA=np.log10(gRA0 / (C.nu(gRN0 / a0) * gRN0)).tolist(), its=it)


# ===================================================================== models
def two_disc(Ms, Rs, Mg, Rg, qz):
    fs = C.expdisc(Ms, Rs, qz * Rs) if Ms > 0 else (lambda R, z: 0 * R)
    fg = C.expdisc(Mg, Rg, qz * Rg)
    return lambda R, z: fs(R, z) + fg(R, z)


def R_HI_wang(M_HI):
    return 0.5 * 10 ** (0.506 * math.log10(M_HI) - 3.293)


def galaxy_solve(key, Ms, Rs, Mg, Rg, qz, Rgrade, a0, Rs_read, f=1.0, bfac=1.0, mut=None):
    def fn():
        Lmin = min(Rs, Rg) if Ms > 0 else Rg
        g = disc_grid_for(Lmin, qz * Lmin, max(Rgrade, 3 * Rg), f=f, bfac=bfac)
        phiN, phiQ, phiA, it, ch, Mt = solve_all(g, two_disc(Ms, Rs, Mg, Rg, qz), a0, region=20 * max(Rgrade, 3 * Rg), mut=mut)
        r = shifts(g, phiN, phiQ, phiA, np.atleast_1d(Rs_read), a0)
        r.update(its=it, change=ch, Mt=Mt, cells=g.N)
        return r
    return ck(key, fn)


def hud_rows():
    rows = []
    for r in csv.DictReader(open(rel("closure_2026_12_09/RAW10_g10c_raw_hi/raw10_table.csv"))):
        if r["kind"] != "hud":
            continue
        try:
            dc, da = float(r["Delta_can"]), float(r["Delta_alt"])
        except ValueError:
            continue
        if not (np.isfinite(dc) and np.isfinite(da)):
            continue
        D, S, Mb, R = float(r["D"]), float(r["S"]), float(r["Mb"]), float(r["R_kpc"])
        Mg = 1.33 * 2.356e5 * D * D * S; Ms = max(Mb - Mg, 0.0)
        rows.append(dict(name=r["name"], Mb=Mb, Mg=Mg, Ms=Ms, R=R, ah=R / 3, Dc=dc, Da=da))
    return rows


VARIANTS = {"primary": (0.1, 1.0), "hz0.05": (0.05, 1.0), "hz0.3": (0.3, 1.0), "Rg0.667": (0.1, 2 / 3), "Rg1.5": (0.1, 1.5)}


def run_class(tag, rows, variants=VARIANTS, a0mul=1.0):
    res = {}
    for foot in FOOT:
        a0 = C.A0[foot] * a0mul
        for vn, (qz, rgm) in variants.items():
            out = []
            for i, o in enumerate(rows):
                Rg = rgm * R_HI_wang(o["Mg"] / 1.33) / 3; Rs = o["ah"] / 1.678
                key = f"{tag}_{foot}_{vn}_{i:03d}" + ("" if a0mul == 1.0 else f"_a0x{a0mul:g}")
                r = galaxy_solve(key, o["Ms"], Rs, o["Mg"], Rg, qz, o["R"], a0, o["R"])
                gp = C.G * o["Mb"] / o["R"] ** 2; lawp = C.nu(gp / a0) * gp
                out.append(dict(name=o["name"], SA=r["SA"][0], SQ=r["SQ"][0], W=math.log10(r["gA"][0] / lawp), y=r["y"][0],
                                its=r["its"], change=r["change"], Rg=Rg, Rs=Rs))
            SA = np.array([x["SA"] for x in out]); SQ = np.array([x["SQ"] for x in out]); W = np.array([x["W"] for x in out])
            res[(foot, vn)] = dict(n=len(out), SA_med=float(np.median(SA)), SA_p5=float(np.percentile(SA, 5)), SA_p95=float(np.percentile(SA, 95)),
                                   SQ_med=float(np.median(SQ)), SAQ_med=float(np.median(SA - SQ)), W_med=float(np.median(W)),
                                   SA_min=float(SA.min()), maxchange=float(max(x["change"] for x in out)), rows=out)
            P(f"[{tag}] {foot} {vn}: n {len(out)}; S_A median {np.median(SA):+.4f} (5-95 % {np.percentile(SA, 5):+.4f} .. {np.percentile(SA, 95):+.4f}; "
              f"min {SA.min():+.4f}); S_Q median {np.median(SQ):+.4f}; S_A - S_Q median {np.median(SA - SQ):+.4f}; W (info) median {np.median(W):+.4f}; "
              f"max Picard change {max(x['change'] for x in out):.1e}")
    return res


# ===================================================================== SPARC K3
def sparc_k3():
    names = sorted(f.replace("_rotmod.dat", "") for f in os.listdir(rel("real_research/data/sparc_data")) if f.endswith("_rotmod.dat"))
    qx8 = "closure_2026_11_06/QX8_sparc_exact_field/parts"
    tab = {}
    for line in open(rel("real_research/data/SPARC_Lelli2016c.mrt")):
        tok = line.split()
        if len(tok) == 19:
            try: tab[tok[0]] = [float(t) for t in tok[1:18]]
            except ValueError: pass
    U = 0.60; ZG = 0.15; res = {}
    for gi in range(0, 175, 15):
        for foot in FOOT:
            part = np.load(rel(f"{qx8}/{foot}/{gi:03d}.npz"), allow_pickle=True)
            nm = str(part["name"]); Tq = part["T"][2]
            d = np.genfromtxt(rel(f"real_research/data/sparc_data/{nm}_rotmod.dat"), comments="#")
            R, Vgas, Vbul, SBd = d[:, 0], d[:, 3], d[:, 5], d[:, 6]
            Rd = max(tab[nm][9], 0.05); zd = 0.196 * Rd ** 0.633

            def fn(R=R, Vgas=Vgas, Vbul=Vbul, SBd=SBd, Rd=Rd, zd=zd, foot=foot):
                a0 = C.A0[foot]; Rl = R[-1]
                g = C.Grid(dR=min(Rd / 15, R[0] / 2), R_u=1.3 * Rl, dz0=min(zd, ZG) / 6, fmax=300 * Rl, growth=1.05)
                SB = SBd * 1e6; pos = SB > 0
                if pos.sum() >= 2:
                    lR, lS = R[pos], np.log(SB[pos])
                    def Sig(Rx):
                        inner = np.interp(Rx, lR, lS, left=lS[0], right=lS[-1]); out = lS[-1] - (Rx - lR[-1]) / Rd
                        v = np.where(Rx <= lR[-1], inner, out)
                        return np.where(Rx <= lR[-1] + 6 * Rd, np.exp(v), 0.0)
                    Md = g.cell_mass(lambda Rx, z: Sig(Rx) * np.exp(-np.abs(z) / zd) / (2 * zd))
                else:
                    Md = np.zeros((g.nR, g.nz))
                if np.any(Vbul > 0):
                    Mr = np.maximum.accumulate(np.maximum(Vbul ** 2 * R / C.G, 0.0))
                    rr = np.concatenate([[0.0], R]); MM = np.concatenate([[0.0], Mr])
                    rs = np.zeros(len(R) + 1); rs[1:] = np.diff(MM) / (4 / 3 * np.pi * np.diff(rr ** 3))
                    def rho_b(Rx, z):
                        r = np.sqrt(Rx * Rx + z * z); k = np.searchsorted(rr, r, side="right")
                        return np.where(r <= rr[-1], rs[np.minimum(k, len(rr) - 1)], 0.0)
                    Mbul = g.cell_mass(rho_b)
                else:
                    Mbul = np.zeros((g.nR, g.nz))
                one = (np.ones((g.nR - 1, g.nz)), np.ones(g.nz), np.ones((g.nR, g.nz - 1)), np.ones(g.nR), np.ones(g.nR))
                A, TRo, Tzo, _ = g.assemble(*one)
                from scipy.sparse.linalg import splu
                lu = splu(A)
                def newton(Mc):
                    Mt = 2 * float(Mc.sum()); phib = g.bvals(C.phi_newton_point(max(Mt, 1e-30)))
                    return lu.solve((4 * math.pi * C.G * Mc - g.rhs_dir(TRo, Tzo, phib)).ravel()).reshape(g.nR, g.nz)
                edges = np.concatenate([[0.0], np.sqrt(R[:-1] * R[1:]), [1.1 * Rl]])
                basis, Mann = [], []
                for k in range(len(edges) - 1):
                    a, b = edges[k], edges[k + 1]
                    Mk = g.cell_mass(lambda Rx, z, a=a, b=b: ((Rx >= a) & (Rx < b)) / (np.pi * (b * b - a * a)) / (2 * ZG * np.cosh(np.clip(z / ZG, -50, 50)) ** 2))
                    Mann.append(Mk); basis.append(C.midplane_gR(g, newton(Mk), R) * R)
                B = np.array(basis).T; y = np.sign(Vgas) * Vgas ** 2
                if np.any(y > 0):
                    cn = np.maximum(np.linalg.norm(B, axis=0), 1e-300)
                    try:
                        ws, _ = nnls(B / cn, y, maxiter=200 * B.shape[1])
                    except RuntimeError:
                        from scipy.optimize import lsq_linear
                        ws = lsq_linear(B / cn, y, bounds=(0, np.inf)).x
                    wts = ws / cn
                else:
                    wts = np.zeros(B.shape[1])
                Mg = np.tensordot(wts, np.array(Mann), axes=1)
                vg2 = C.midplane_gR(g, newton(Mg), R) * R
                Mc = Mg + U * Md + 1.4 * U * Mbul; Mt = 2 * float(Mc.sum())
                phiN, phiQ = C.solve_qumond(g, Mc, C.phi_newton_point(Mt), C.phi_law_point(Mt, a0), a0)
                phiA, it, ch = C.solve_aqual(g, Mc, C.phi_law_point(Mt, a0), a0, phiQ, region=20 * Rl, stop=lambda: STOP["flag"] and sys.exit(0))
                r = shifts(g, phiN, phiQ, phiA, R, a0)
                r.update(its=it, change=ch, gas_fit_rms=float(np.sqrt(np.mean((vg2 - y) ** 2)) / max(np.sqrt(np.mean(y ** 2)), 1e-9)), cells=g.N)
                return r
            r = ck(f"sparc_{foot}_{gi:03d}", fn)
            SA = np.array(r["SA"]); ok = np.isfinite(SA) & (np.array(r["gA"]) > 0) & (np.array(r["gN"]) > 0) & (Tq != 0)
            dT = SA[ok] - Tq[ok]
            res[(foot, gi)] = dict(name=nm, n=int(ok.sum()), med_abs=float(np.median(np.abs(dT))) if ok.any() else None,
                                   SA=SA.tolist(), Tqx8=Tq.tolist(), its=r["its"], change=r["change"], gasfit=r["gas_fit_rms"])
            P(f"[K3] {foot} {gi:03d} {nm}: n {ok.sum()}; median |T_HLZ1 - T_QX8| {np.median(np.abs(dT)):.4f} dex; "
              f"T_HLZ1 median {np.median(SA[ok]):+.4f}, T_QX8 median {np.median(Tq[ok]):+.4f}; gas fit rel rms {r['gas_fit_rms']:.3f}; its {r['its']} change {r['change']:.1e}")
    return res


def qx8_distribution():
    out = {}
    for foot in FOOT:
        T = []
        d = rel(f"closure_2026_11_06/QX8_sparc_exact_field/parts/{foot}")
        for f in sorted(os.listdir(d)):
            p = np.load(os.path.join(d, f), allow_pickle=True); t = p["T"][2]; T += list(t[t != 0])
        T = np.array(T)
        out[foot] = dict(n=len(T), med=float(np.median(T)), p5=float(np.percentile(T, 5)), p95=float(np.percentile(T, 95)),
                         frac_abs_gt_0p02=float(np.mean(np.abs(T) > 0.02)))
        P(f"[QX8 T, U node 0.60] {foot}: n {len(T)} points; median {np.median(T):+.4f}; 5-95 % {np.percentile(T, 5):+.4f} .. {np.percentile(T, 95):+.4f}; "
          f"|T| > 0.02 in {np.mean(np.abs(T) > 0.02):.1%}")
    return out


# ===================================================================== Milky Way
def mw():
    sys.path.insert(0, rel("closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations"))
    import psr1_field as PF
    hf, sel = PF.select_census()
    rows = [(lab, tag) for lab, tag in sel if tag != "mcm"]
    R0 = PF.R0; zK = 1.1; res = {}
    for foot in FOOT:
        a0 = C.A0[foot]
        for lab, tag in rows + [("mcmillan_info", "mcm")]:
            rho, meta = PF.census_density(tag)

            def fn(rho=rho, a0=a0):
                g = C.Grid(dR=0.1, R_u=20.0, dz0=0.01, fmax=3000.0, growth=1.04, z_u=0.0)
                phiN, phiQ, phiA, it, ch, Mt = solve_all(g, rho, a0, region=60)
                out = {}
                for nm, ph in (("N", phiN), ("Q", phiQ), ("A", phiA)):
                    gR, gz = C.field_at(g, ph, np.array([R0, R0]), np.array([zK, 2.0]))
                    out[nm] = dict(Kz11=float(abs(gz[0])), Kz20=float(abs(gz[1])), gR0=float(C.midplane_gR(g, ph, R0)[0]))
                gRN, gzN = C.field_at(g, phiN, np.array([R0]), np.array([zK]))
                nrm = math.hypot(gRN[0], gzN[0])
                out["L"] = dict(Kz11=float(abs(C.nu(nrm / a0) * gzN[0])))
                out.update(its=it, change=ch, Mt=Mt, cells=g.N)
                return out
            r = ck(f"mw_{foot}_{tag}", fn)
            conv = 1 / (2 * math.pi * C.G) / 1e6                       # (km/s)^2/kpc -> Msun/pc^2
            res[(foot, lab)] = dict(tag=tag, KA=r["A"]["Kz11"] * conv, KQ=r["Q"]["Kz11"] * conv, KL=r["L"]["Kz11"] * conv, KN=r["N"]["Kz11"] * conv,
                                    gA=r["A"]["gR0"], gQ=r["Q"]["gR0"], its=r["its"], change=r["change"])
            x = res[(foot, lab)]
            P(f"[MW] {foot} {lab} ({tag}): K_z(R0,1.1)/2piG Newton {x['KN']:.2f}, AQUAL {x['KA']:.2f}, QUMOND {x['KQ']:.2f}, algebraic {x['KL']:.2f} Msun/pc^2; "
              f"log10 KA/KQ {math.log10(x['KA'] / x['KQ']):+.4f}; g_R(R0) AQUAL/QUMOND {math.log10(x['gA'] / x['gQ']):+.4f} dex; its {x['its']}")
    return res


# ===================================================================== stages
def main():
    t0 = time.time()
    P(f"HLZ1 {STAGE}; kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing; changes no gate word")
    out = {}
    if STAGE == "controls":
        a = ck("k0a", k0a); b = ck("k0b", k0b); c = ck("k0c", k0c); d = ck("k0d", k0d); e = ck("k0e", k0e)
        P(f"K0a Plummer: max |err| QUMOND {a['maxQ']:.2e}, AQUAL {a['maxA']:.2e} (line 1e-3); Newton {np.max(np.abs(a['eN'])):.2e}; y {a['y'][0]:.2f}..{a['y'][-1]:.4f}; its {a['its']}"
          f" -> {'PASS' if max(a['maxQ'], a['maxA']) < 1e-3 else 'FAIL'}")
        P(f"K0b slab: max |err| QUMOND {b['maxQ']:.2e}, AQUAL {b['maxA']:.2e}; y {b['y'][0]:.3f}..{b['y'][-1]:.3f} -> {'PASS' if max(b['maxQ'], b['maxA']) < 1e-3 else 'FAIL'}")
        P(f"K0c cylinder: max |err| QUMOND {c['maxQ']:.2e}, AQUAL {c['maxA']:.2e}; y {c['y'][0]:.3f}..{c['y'][-1]:.4f} -> {'PASS' if max(c['maxQ'], c['maxA']) < 1e-3 else 'FAIL'}")
        P(f"K0d (i) mu = 1 vs Newton: {d['i_max']:.2e} (line 1e-6) -> {'PASS' if d['i_max'] < 1e-6 else 'FAIL'}")
        for ba in (0.1, 0.3):
            m = d[f"mn_{ba}"]
            P(f"K0d (ii) Miyamoto-Nagai b/a {ba}: max |err| {m['max']:.2e} (line 1e-3), mass fraction on grid {m['mass_frac']:.6f} -> {'PASS' if m['max'] < 1e-3 else 'FAIL'}")
        P(f"K0e (information) MN b/a 0.02 vs BM95 form at z = 5b: max |err| {e['max']:.2e} (line 2e-2) -> {'within' if e['max'] < 0.02 else 'outside'}; "
          f"in-plane S_A there {np.round(e['inplane_SA'], 4).tolist()}")
        ok = max(a['maxQ'], a['maxA'], b['maxQ'], b['maxA'], c['maxQ'], c['maxA']) < 1e-3 and d['i_max'] < 1e-6 and d['mn_0.1']['max'] < 1e-3 and d['mn_0.3']['max'] < 1e-3
        P(f"CONTROLS {'ALL PASS' if ok else 'NOT ALL PASS'}")
        out = dict(k0a=a, k0b=b, k0c=c, k0d=d, k0e=e, all_pass=ok)
    elif STAGE == "mutate":
        a = ck("M1_k0a", lambda: k0a(mut={"mu_one": True}))
        P(f"M1 (mu = 1 in AQUAL): K0a AQUAL max |err| {a['maxA']:.3e} vs line 1e-3 -> {'BITES' if a['maxA'] > 1e-2 else 'DOES NOT BITE'} (needs > 10 x line)")
        b = ck("M2_k0a", lambda: k0a(mut={"no_transverse": True}))
        P(f"M2 (transverse gradient dropped): K0a AQUAL max |err| {b['maxA']:.3e}, QUMOND {b['maxQ']:.3e} -> {'BITES' if b['maxA'] > 1e-3 else 'DOES NOT BITE'}")
        c = ck("M3_k0b", lambda: k0b(mut={"dir0": True}))
        P(f"M3 (z = 0 Dirichlet): K0b max |err| {max(c['maxA'], c['maxQ']):.3e} -> {'BITES' if max(c['maxA'], c['maxQ']) > 1e-3 else 'DOES NOT BITE'}")
        out = dict(M1=a, M2=b, M3=c)
    elif STAGE == "grid":
        res = {}
        for hz in (0.05, 0.1, 0.2, 0.3):
            for Y in (30, 3, 0.3, 0.03, 0.003):
                a0 = C.A0["canonical"]; Rd = 1.0; M = Y * a0 * Rd * Rd / C.G
                Rr = np.array([0.5, 1, 2, 3, 4, 6.0]) * Rd

                def fn(hz=hz, M=M, Rr=Rr):
                    g = disc_grid_for(Rd, hz * Rd, 6 * Rd)
                    phiN, phiQ, phiA, it, ch, Mt = solve_all(g, C.expdisc(M, Rd, hz * Rd), a0, region=120)
                    r = shifts(g, phiN, phiQ, phiA, Rr, a0); r.update(its=it, change=ch, cells=g.N); return r
                r = ck(f"grid_hz{hz}_Y{Y}", fn); res[f"{hz}|{Y}"] = r
                P(f"[grid] h_z/R_d {hz} Y {Y}: y(R) {np.round(r['y'], 4).tolist()}; S_A {np.round(r['SA'], 4).tolist()}; S_Q {np.round(r['SQ'], 4).tolist()}; its {r['its']} ch {r['change']:.1e}")
        out = res
    elif STAGE == "sparc":
        k3 = sparc_k3(); dist = qx8_distribution()
        words = {}
        for foot in FOOT:
            meds = [v["med_abs"] for (f, gi), v in k3.items() if f == foot and v["med_abs"] is not None]
            allpts = np.concatenate([np.abs(np.array(v["SA"])[np.isfinite(v["SA"])][:0]) for (f, gi), v in k3.items() if f == foot]) if False else None
            dd = []
            for (f, gi), v in k3.items():
                if f != foot: continue
                SA = np.array(v["SA"]); Tq = np.array(v["Tqx8"]); ok = np.isfinite(SA) & (Tq != 0)
                dd += list(np.abs(SA[ok] - Tq[ok]))
            m = float(np.median(dd))
            words[foot] = dict(median_abs_dT=m, p90=float(np.percentile(dd, 90)), n=len(dd), K3="PASS" if m <= 0.01 else "FAIL (QX8 NOT REPRODUCED)")
            P(f"K3 {foot}: median |T_HLZ1 - T_QX8| over {len(dd)} points {m:.4f} dex (90th pct {np.percentile(dd, 90):.4f}); line 0.01 -> {words[foot]['K3']}")
        out = dict(k3={f"{k[0]}|{k[1]}": v for k, v in k3.items()}, qx8_T=dist, words=words)
    elif STAGE == "hud":
        res = run_class("hud", hud_rows())
        out = {f"{k[0]}|{k[1]}": v for k, v in res.items()}
    elif STAGE == "mutate4":
        rows = hud_rows()
        res = run_class("hud", rows, variants={"primary": VARIANTS["primary"]}, a0mul=10.0)
        base = {f: json.load(open(os.path.join(HERE, "hlz1_hud.json")))[f"{f}|primary"]["SA_med"] for f in FOOT}
        for f in FOOT:
            dlt = res[(f, "primary")]["SA_med"] - base[f]
            P(f"M4 (a0 x 10, HUD primary) {f}: S_A median {res[(f, 'primary')]['SA_med']:+.4f} vs {base[f]:+.4f}: moves {dlt:+.4f} -> {'BITES' if abs(dlt) > 0.02 else 'DOES NOT BITE'}")
        out = {f"{k[0]}|{k[1]}": v for k, v in res.items()}
    elif STAGE == "frida":
        rows = []
        for r in csv.DictReader(open(rel("closure_2026_12_09/HLD1_holdout_survivor_test/holdout_rows.csv"))):
            if r["set"] == "FRIDA" and r["foot"] == "canonical":
                Mb = 10 ** (float(r["lmb"]) + 8); Ms = 10 ** (float(r["lms"]) + 8); ah = 10 ** float(r["lrh"])
                rows.append(dict(name=r["name"], Mb=Mb, Ms=Ms, Mg=Mb - Ms, R=float(r["r_kpc"]), ah=ah))
        res = run_class("frida", rows)
        out = {f"{k[0]}|{k[1]}": v for k, v in res.items()}
    elif STAGE == "agc":
        Vb, Rg9 = 21.4, 9.9; Mb = Vb * Vb * Rg9 / C.G; Ms = 1.4e8; Mg = Mb - Ms
        o = dict(name="AGC 114905", Mb=Mb, Ms=Ms, Mg=Mg, R=Rg9, ah=1.79 * 1.678)
        res = {}
        for foot in FOOT:
            for vn, (qz, rgm) in VARIANTS.items():
                Rg = rgm * R_HI_wang(Mg / 1.33) / 3
                Rr = np.array([4, 6, 8, 9.9, 12.0])
                r = galaxy_solve(f"agc_{foot}_{vn}", Ms, 1.79, Mg, Rg, qz, 12.0, C.A0[foot], Rr)
                res[f"{foot}|{vn}"] = dict(R=Rr.tolist(), SA=r["SA"], SQ=r["SQ"], y=r["y"], its=r["its"], change=r["change"], Mb=Mb, Rg=Rg)
                P(f"[AGC 114905] {foot} {vn}: M_b {Mb:.3e}, R_g {Rg:.2f} kpc; R {Rr.tolist()}: S_A {np.round(r['SA'], 4).tolist()}; S_Q {np.round(r['SQ'], 4).tolist()}; y {np.round(r['y'], 4).tolist()}")
        out = res
    elif STAGE == "mw":
        res = mw(); out = {f"{k[0]}|{k[1]}": v for k, v in res.items()}
    elif STAGE == "ladder":
        res = {}
        a0 = C.A0["canonical"]
        for hz, Y in ((0.05, 0.003), (0.3, 0.003), (0.05, 3)):
            M = Y * a0 / C.G; Rr = np.array([0.5, 1, 2, 3, 4, 6.0])
            for lab, f, bf in (("fine", 2 / 3, 1.0), ("box2", 1.0, 2.0)):
                def fn(hz=hz, M=M, f=f, bf=bf):
                    g = disc_grid_for(1.0, hz, 6.0, f=f, bfac=bf)
                    phiN, phiQ, phiA, it, ch, Mt = solve_all(g, C.expdisc(M, 1.0, hz), a0, region=120)
                    r = shifts(g, phiN, phiQ, phiA, Rr, a0); r.update(its=it, change=ch, cells=g.N); return r
                r = ck(f"ladder_grid_hz{hz}_Y{Y}_{lab}", fn); base = json.load(open(os.path.join(WORK, f"grid_hz{hz}_Y{Y}.json")))
                dS = float(np.max(np.abs(np.array(r["SA"]) - np.array(base["SA"]))))
                res[f"grid|{hz}|{Y}|{lab}"] = dS
                P(f"[K1] disc h_z {hz} Y {Y} {lab}: max |dS_A| {dS:.4f} (line {'0.005' if lab == 'fine' else '0.003'})")
        rows = hud_rows(); sel = [0, len(rows) // 2, len(rows) - 1]
        for i in sel:
            o = rows[i]; Rg = R_HI_wang(o["Mg"] / 1.33) / 3; Rs = o["ah"] / 1.678
            base = json.load(open(os.path.join(WORK, f"hud_canonical_primary_{i:03d}.json")))
            for lab, f, bf in (("fine", 2 / 3, 1.0), ("box2", 1.0, 2.0)):
                r = galaxy_solve(f"ladder_hud_{i:03d}_{lab}", o["Ms"], Rs, o["Mg"], Rg, 0.1, o["R"], a0, o["R"], f=f, bfac=bf)
                dS = abs(r["SA"][0] - base["SA"][0]); res[f"hud|{i}|{lab}"] = dS
                P(f"[K1] HUD {o['name']} {lab}: |dS_A| {dS:.4f}")
        out = res
    else:
        sys.exit(__doc__)
    json.dump(out, open(os.path.join(HERE, f"hlz1_{STAGE}.json"), "w"), indent=1, default=float)
    P(f"done in {time.time() - t0:.0f} s")
    open(os.path.join(HERE, f"hlz1_{STAGE}.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
