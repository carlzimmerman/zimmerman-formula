#!/usr/bin/env python3
"""PRG1: sealed predictions for G16 data still to come (criteria FROZEN_CRITERIA.md, committed alone in 092767da36).

    nice python3 -B prg1.py [checks|all]        'all' writes every output; 'checks' runs known answers only
    PRG1_SABOTAGE=S1..S5 nice python3 -B prg1.py checks     a sabotage run (its output file gets the tag)

Models, each footing and baryon row alone:
  ODF1  ODF1's solver (imported unchanged, eps 0.003, grid f = 1) on its five rows; the fixed flattened shape.
  RMv, RMphi, EF, H_M085..H_M138, N   the record's tables through a copy of DPS1's g3 / dalos (four census rows).
  beside: RMv on McMillan by ODF1's own RMv class (RMv_odf1), EF and the halo on McMillan (PSR1's mcm tables).
a_los = [g(X) - g(Sun)] . n, n = (-cos b cos l, cos b sin l, sin b), Sun (8.122, 0, 0) kpc; positive = away from the Sun.
Reads no measured acceleration, period derivative or K_z. Information only; adopts nothing; no gate word moves;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, csv, json, math, hashlib, importlib.util, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.stats import chi2 as CHI2, ncx2 as NCX2

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
ODFDIR = os.path.join(ROOT, "closure_2026_12_31", "ODF1_off_disc_field")
PSR = os.path.join(ROOT, "closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations")
DPS = os.path.join(ROOT, "closure_2026_12_08", "DPS1_donlon2025_new_pulsars_g16")
SAB = os.environ.get("PRG1_SABOTAGE", "")
MODE = sys.argv[1] if len(sys.argv) > 1 else "all"
LOG = []
T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


sys.path.insert(0, ODFDIR)
S = load("odf1_solver", os.path.join(ODFDIR, "odf1_solver.py"))
TB = load("odf1_table", os.path.join(ODFDIR, "odf1_table.py"))
EV = load("psr1_eval", os.path.join(PSR, "psr1_eval.py"))

G = 4.30091e-6; KPC_M = 3.0856775814913673e19; ACC = 1e6 / KPC_M; R0 = 8.122; C_SI = 299792458.0
MMSYR = 1e-3 / 3.15576e7
A0_SI = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOT = ("canonical", "alt")
ODF_ROWS = [("mcmillan2017", "mcm"), ("low", "R_Lian_F_Lia"), ("middle1", "R_Lian_F_Val"), ("middle2", "R_APO_L_Lia"), ("high", "R_APO_L_Val")]
CENSUS = [t for _, t in ODF_ROWS[1:]]
MASSES = ["H_M085", "H_M101", "H_M117", "H_M138"]
PLINE, PCONS = 0.0027, 0.05

# ============================================================== the record's models (copy of DPS1's g3 / dalos)
F = EV.load_fields(ROOT)
COLD = json.load(open(os.path.join(DPS, "dps1_cold_mass.json")))
RS = np.array(COLD["r_kpc"])


def g3_rec(model, tag, foot, x):
    """DPS1's g3, copied: signed 3-vector (m/s^2) at Galactocentric x (kpc)."""
    if SAB == "S2":
        foot = "alt" if foot == "canonical" else "canonical"
    if model == "EF":
        T = F[f"L_{foot}__{tag}"]
    elif model in ("RMv", "RMphi"):
        T = F[f"N__{tag}"]
    else:
        T = F[f"{model}__{tag}"]
    v = EV._g(T, *x)
    if model in ("RMv", "RMphi"):
        r = float(np.linalg.norm(x))
        if not (RS[0] <= r <= RS[-1]):
            raise ValueError("outside the cold-mass radial table")
        mc = np.array(COLD["rows"][tag][f"Mc_{'v' if model == 'RMv' else 'phi'}_{foot}"])
        gs = G * float(np.interp(r, RS, mc)) / r ** 2 * ACC
        v = v - gs * np.asarray(x) / r
    return v


def geom(l_deg, b_deg, d):
    l, b = math.radians(l_deg), math.radians(b_deg)
    n = np.array([-math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)])
    Sun = np.array([R0, 0.0, 0.0]); return n, Sun, Sun + d * n


def proj(n):
    return -n if SAB == "S1" else n


def rec_covered(X):
    R = math.hypot(X[0], X[1]); r = float(np.linalg.norm(X))
    return 1.0 <= R <= 16.0 and abs(X[2]) <= 5.0 and RS[0] <= r <= RS[-1]


def dalos_rec(model, tag, foot, l, b, d):
    n, Sun, X = geom(l, b, d)
    if not rec_covered(X):
        return float("nan")
    return float((g3_rec(model, tag, foot, X) - g3_rec(model, tag, foot, Sun)) @ proj(n))


# ============================================================== ODF1's fixed shape (solved here with its own solver)
GR = S.SphGrid(1)
RHO = {tag: rho for (lab, tag, rho) in S.baryon_rows()}
ODF = {}   # (foot, tag) -> dict(FT, FN, RMv)


def solve_all():
    cache = {}
    for (lab, tag) in ODF_ROWS:
        M = GR.cell_mass(RHO[tag]); sN = S.solve(GR, M); FN = S.Field(GR, sN["P"])
        for foot in FOOT:
            a0 = S.A0[foot] * (2.0 if SAB == "S3" else 1.0)
            sT = S.solve(GR, M, a0)
            ODF[foot, tag] = dict(FT=S.Field(GR, sT["P"]), FN=FN, RMv=TB.RMv(GR, M, FN, S.A0[foot]), it=sT["it"], change=sT["change"])
            cache[f"P_{foot}_{tag}"] = sT["P"]
            say(f"  ODF1 solve {foot:9s} {lab:13s} it {sT['it']:3d} change {sT['change']:.1e}")
        cache[f"PN_{tag}"] = sN["P"]
    return cache


def odf_covered(X):
    return math.hypot(X[0], X[1]) <= 30.0 and abs(X[2]) <= 10.0


def g3_odf(Fld, X):
    R = math.hypot(X[0], X[1]); gR, gz = Fld(R, X[2]); gR, gz = float(np.asarray(gR).item()), float(np.asarray(gz).item())
    return np.array([gR * X[0] / R, gR * X[1] / R, gz]) * ACC


def dalos_odf(foot, tag, l, b, d, which="FT"):
    n, Sun, X = geom(l, b, d)
    if not odf_covered(X):
        return float("nan")
    Fl = ODF[foot, tag][which]
    return float((g3_odf(Fl, X) - g3_odf(Fl, Sun)) @ proj(n))


# model list per footing: (model label, row tag, evaluator)
def models(foot):
    out = [("ODF1", t, (lambda l, b, d, t=t: dalos_odf(foot, t, l, b, d))) for _, t in ODF_ROWS]
    for m in ("RMv", "RMphi", "EF"):
        out += [(m, t, (lambda l, b, d, m=m, t=t: dalos_rec(m, t, foot, l, b, d))) for t in CENSUS]
    for m in MASSES:
        out += [(m, t, (lambda l, b, d, m=m, t=t: dalos_rec(m, t, foot, l, b, d))) for t in CENSUS]
    out += [("N", t, (lambda l, b, d, t=t: dalos_rec("N", t, foot, l, b, d))) for t in CENSUS]
    out += [("RMv_odf1_info", "mcm", (lambda l, b, d: dalos_odf(foot, "mcm", l, b, d, "RMv")))]
    out += [("EF_info", "mcm", (lambda l, b, d: dalos_rec("EF", "mcm", foot, l, b, d)))]
    out += [(m + "_info", "mcm", (lambda l, b, d, m=m: dalos_rec(m, "mcm", foot, l, b, d))) for m in MASSES]
    return out


# ============================================================== pulsar list
def norm(n):
    n = n.upper().replace("PSR", "").replace(" ", "").strip()
    if n.startswith("J0737-3039"):
        return "J0737-3039"
    return n


ALIAS = {"B1259-63": "J1302-6350", "B1534+12": "J1537+1155", "B1913+16": "J1915+1606"}


def sep(l1, b1, l2, b2):
    l1, b1, l2, b2 = map(math.radians, (l1, b1, l2, b2))
    c = math.sin(b1) * math.sin(b2) + math.cos(b1) * math.cos(b2) * math.cos(l1 - l2)
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


def distance_rule(px, pxe, dist_a, dist_dm, dist):
    """criteria section 3; returns (method, d16, d50, d84, f_d) or None."""
    if px is not None and pxe is not None and px > 0 and pxe > 0 and px / pxe >= 3:
        if SAB == "S4":
            return ("parallax", px, px, px, pxe / px)
        return ("parallax", 1.0 / (px + pxe), 1.0 / px, 1.0 / (px - pxe), pxe / px)
    for meth, d, f in (("DIST_A", dist_a, 0.2), ("DIST_DM", dist_dm, 0.3), ("DIST", dist, 0.3)):
        if d is not None and d > 0:
            return (meth, d * (1 - f), d, d * (1 + f), f)
    return None


def fnum(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


PTA_MEMORY = {   # memory, unverified; selects nothing
    "NANOGrav15": "J0023+0923 J0030+0451 J0340+4130 J0406+3039 J0437-4715 J0509+0856 J0557+1551 J0605+3757 J0610-2100 J0613-0200 J0614-3329 J0636+5128 J0645+5158 J0709+0458 J0740+6620 J0931-1902 J1012+5307 J1012-4235 J1022+1001 J1024-0719 J1125+7819 J1312+0051 J1453+1902 J1455-3330 J1600-3053 J1614-2230 J1630+3734 J1640+2224 J1643-1224 J1705-1903 J1713+0747 J1719-1438 J1730-2304 J1738+0333 J1741+1351 J1744-1134 J1745+1017 J1747-4036 J1751-2857 J1802-2124 J1811-2405 J1832-0836 J1843-1113 J1853+1303 J1857+0943 J1903+0327 J1909-3744 J1910+1256 J1911+1347 J1918-0642 J1923+2515 J1939+2134 J1944+0907 J1946+3417 J1955+2908 J2010-1323 J2017+0603 J2033+1734 J2043+1711 J2124-3358 J2145-0750 J2214+3000 J2229+2643 J2234+0611 J2234+0944 J2302+4442 J2317+1439 J2322+2057",
    "EPTA_DR2": "J0030+0451 J0613-0200 J0751+1807 J0900-3144 J1012+5307 J1022+1001 J1024-0719 J1455-3330 J1600-3053 J1640+2224 J1713+0747 J1730-2304 J1738+0333 J1744-1134 J1751-2857 J1801-1417 J1804-2717 J1843-1113 J1857+0943 J1909-3744 J1910+1256 J1911+1347 J1918-0642 J2124-3358 J2322+2057",
    "PPTA_DR3": "J0030+0451 J0125-2327 J0437-4715 J0613-0200 J0614-3329 J0711-6830 J0900-3144 J1017-7156 J1022+1001 J1024-0719 J1045-4509 J1125-6014 J1446-4701 J1545-4550 J1600-3053 J1603-7202 J1643-1224 J1713+0747 J1730-2304 J1741+1351 J1744-1134 J1832-0836 J1857+0943 J1902-5105 J1909-3744 J1933-6211 J1939+2134 J2124-3358 J2129-5721 J2145-0750 J2241-5236",
    "InPTA": "J0437-4715 J0613-0200 J0751+1807 J1012+5307 J1022+1001 J1600-3053 J1643-1224 J1713+0747 J1744-1134 J1857+0943 J1909-3744 J1939+2134 J2124-3358 J2145-0750",
}
PTA_MEMORY = {k: set(v.split()) for k, v in PTA_MEMORY.items()}


def pulsar_list():
    old = set(); oldpos = {}
    for r in csv.DictReader(open(os.path.join(PSR, "psr1_open_lookup.csv"))):
        old.add(norm(r["pulsar"]))
    for b_, j in ALIAS.items():
        if norm(b_) in old or norm(j) in old:
            old |= {norm(b_), norm(j)}
    for r in csv.DictReader(open(os.path.join(PSR, "psr1_positions.csv"))):
        oldpos[r["name"]] = (float(r["l_deg"]), float(r["b_deg"]))
    dps = set()
    for r in csv.DictReader(open(os.path.join(DPS, "dps1_open_lookup.csv"))):
        nm = r["NAME"].strip()
        if nm.startswith(("J", "B")):
            dps.add(norm(nm))
    extra = {"J0125-2327", "J1741+1351"}
    rows = [r for r in csv.DictReader(l for l in open(os.path.join(HERE, "prg1_atnf_input.csv")) if not l.startswith("#"))]
    keep, drop = [], []
    for r in rows:
        nm = r["name"]; l, b = fnum(r["gl_deg"]), fnum(r["gb_deg"]); why = []
        if "GC:" in r["assoc"]:
            why.append("globular cluster")
        if norm(nm) in old:
            why.append("PSR1 69 rows (name)")
        if norm(nm) in dps:
            why.append("DPS1 open lookup (name)")
        if nm in extra:
            why.append("GNW1 / seen (J0125-2327 or J1741+1351)")
        if l is not None and b is not None and not why:
            close = [o for o, (lo, bo) in oldpos.items() if sep(l, b, lo, bo) < 0.2]
            if close:
                why.append("within 0.2 deg of " + ",".join(close))
        dr = distance_rule(fnum(r["px_mas"]), fnum(r["px_err_mas"]), fnum(r["dist_a_kpc"]), fnum(r["dist_dm_kpc"]), fnum(r["dist_kpc"]))
        if dr is None and not why:
            why.append("no distance")
        if why:
            drop.append((nm, "; ".join(why))); continue
        pta = ",".join(k for k, v in PTA_MEMORY.items() if nm in v)
        keep.append(dict(name=nm, l=l, b=b, method=dr[0], d16=dr[1], d50=dr[2], d84=dr[3], f_d=dr[4], pb=fnum(r["pb_days"]),
                         bincomp=r["bincomp"], pta=pta))
    return keep, drop


# ============================================================== error forecast anchor (criteria section 7)
def forecast_anchor():
    pts, vts = [], []
    for r in csv.DictReader(open(os.path.join(DPS, "dps1_open_lookup.csv"))):
        if not r["NAME"].strip().startswith(("J", "B")):
            continue
        d = fnum(r["DIST"]); pm = fnum(r["PMTOT"])
        if d and pm:
            vts.append(4.74047 * pm * d)
        if r["HAS_ALOS_PB"].strip() == "1" and fnum(r["ALOS_PB_ERR"]) and fnum(r["PB"]):
            pts.append((fnum(r["PB"]), fnum(r["ALOS_PB_ERR"]) * MMSYR))
    for r in csv.DictReader(open(os.path.join(PSR, "psr1_open_lookup.csv"))):
        pb = fnum(r["Pb_days"]); d = fnum(r["distance_kpc"]); pm = fnum(r["pm_mas_per_yr"])
        if d and pm:
            vts.append(4.74047 * pm * d)
        if not pb:
            continue
        s = fnum(r["sigma_a_los"]); u = r["sigma_units"].strip()
        if s and u == "1e-10 m/s^2":
            pts.append((pb, s * 1e-10))
        elif s and u == "mm/s/yr":
            pts.append((pb, s * MMSYR))
        elif fnum(r["sigma_Pbdot_obs"]) and r["sigma_Pbdot_units"].strip().startswith("1e-12"):
            pts.append((pb, C_SI * fnum(r["sigma_Pbdot_obs"]) * 1e-12 / (pb * 86400.0)))
    x = np.log10([p for p, _ in pts]); y = np.log10([s for _, s in pts])
    A = np.vstack([np.ones_like(x), x]).T; coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return dict(n=len(pts), c0=float(coef[0]), c1=float(coef[1]), vt_kms=float(np.median(vts)), n_vt=len(vts))


def sigma_forecast(p, anc, years, band):
    T0 = 10.0
    so = 10 ** (anc["c0"] + anc["c1"] * math.log10(p["pb"])) if p["pb"] else float("nan")
    fd = p["f_d"]
    if years > 0:
        so *= (T0 / (T0 + years)) ** 2.5
        if p["method"] == "parallax":
            fd *= (T0 / (T0 + years)) ** 1.5
    vt = anc["vt_kms"] * 1e3; d = p["d50"] * KPC_M
    sd = vt * vt / d * fd
    return math.sqrt(so * so + sd * sd + band * band)


# ============================================================== K_z and Sigma(<z)
RK = np.array(sorted(list(np.round(np.arange(4.0, 16.0001, 0.5), 3)) + [R0]))   # R0 added for the ratio at the Sun (criteria section 5)
ZK = [0.2, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 2.0, 2.5, 3.0]
KZU = 1.0 / (2 * math.pi * G) / 1e6 / ACC      # m/s^2 -> Msun/pc^2 via 2 pi G


def gRz_fn(foot, model, tag):
    """vectorised (g_R, g_z) in m/s^2 on the meridian plane (y = 0), arrays R, z in kpc."""
    if model in ("ODF1", "RMv_odf1_info"):
        Fl = ODF[foot, tag]["FT" if model == "ODF1" else "RMv"]
        def f(R, z):
            gR, gz = Fl(R, z); return np.asarray(gR) * ACC, np.asarray(gz) * ACC
        return f
    ft = ("alt" if foot == "canonical" else "canonical") if SAB == "S2" else foot
    key = f"L_{ft}__{tag}" if model == "EF" else (f"N__{tag}" if model in ("RMv", "RMphi") else f"{model}__{tag}")
    T = F[key]
    def f(R, z):
        R, z = np.broadcast_arrays(np.asarray(R, float), np.asarray(z, float))
        pts = np.stack([R.ravel(), z.ravel()], -1)
        gR = T["iR"](pts).reshape(R.shape); gz = T["iz"](pts).reshape(R.shape)
        if model in ("RMv", "RMphi"):
            r = np.hypot(R, z)
            if np.any(r < RS[0]) or np.any(r > RS[-1]):
                raise ValueError("outside the cold-mass radial table")
            mc = np.array(COLD["rows"][tag][f"Mc_{'v' if model == 'RMv' else 'phi'}_{ft}"])
            gs = G * np.interp(r, RS, mc) / r ** 2 * ACC
            gR = gR - gs * R / r; gz = gz - gs * z / r
        return gR, gz
    return f


def kz_sigma(fn, R, z, h=0.05, radial_factor=1.0, rmax=16.0):
    gz = float(np.asarray(fn(np.array([R]), np.array([z]))[1]).ravel()[0]); K = -gz * KZU
    zs = np.linspace(-z, z, 201)
    if R + h <= rmax:
        dR = ((R + h) * fn(np.full_like(zs, R + h), zs)[0] - (R - h) * fn(np.full_like(zs, R - h), zs)[0]) / (2 * h)
    else:
        f0 = R * fn(np.full_like(zs, R), zs)[0]; f1 = (R - h) * fn(np.full_like(zs, R - h), zs)[0]; f2 = (R - 2 * h) * fn(np.full_like(zs, R - 2 * h), zs)[0]
        dR = (3 * f0 - 4 * f1 + f2) / (2 * h)
    vals = np.asarray(dR) / R; dz = zs[1] - zs[0]
    simpson = dz / 3 * (vals[0] + vals[-1] + 4 * vals[1:-1:2].sum() + 2 * vals[2:-1:2].sum())
    Sig = K - radial_factor * simpson * KZU / 2.0          # (1/(4 pi G)) = KZU/2 in these units
    return K, Sig


def kz_models(foot):
    out = [("ODF1", t) for _, t in ODF_ROWS]
    for m in ("RMv", "RMphi", "EF"):
        out += [(m, t) for t in CENSUS]
    out += [(m, t) for m in MASSES for t in CENSUS]
    out += [("N", t) for t in CENSUS] + [("RMv_odf1_info", "mcm"), ("EF_info", "mcm")]
    return out


# ============================================================== checks
def checks():
    ok = {}
    # KA1: DPS1's stored values for J0125-2327 at DPS1's distance
    lk = [r for r in csv.DictReader(open(os.path.join(DPS, "dps1_open_lookup.csv"))) if r["NAME"].strip() == "J0125-2327"][0]
    l, b, d = float(lk["GL"]), float(lk["GB"]), float(lk["DIST"])
    worst, n = 0.0, 0
    for r in csv.DictReader(open(os.path.join(DPS, "dps1_predictions.csv"))):
        if r["name"] != "J0125-2327":
            continue
        m, t, foot = r["reading"], r["census"], r["footing"]
        mine = dalos_rec(m, t, foot, l, b, d); worst = max(worst, abs(mine - float(r["dalos_m_s2"]))); n += 1
    # stored values are printed to 7 significant digits; 1e-15 is far above that rounding (~5e-18)
    ok["KA1"] = worst <= 1e-15 and n > 0
    say(f"{'PASS' if ok['KA1'] else 'FAIL'} KA1 J0125-2327 at DPS1's distance {d} kpc: {n} stored values, worst |mine - DPS1| = {worst:.2e} m/s^2 (line 1e-15)")
    # KA2: ODF1's frozen tables
    RG, ZG = np.meshgrid(TB.RT, TB.ZT, indexing="ij"); nbad = 0; ncmp = 0
    for foot in FOOT:
        tab = {}
        for r in csv.DictReader(l for l in open(os.path.join(ODFDIR, f"ODF1_TABLE_{foot}.csv")) if not l.startswith("#")):
            tab[r["baryon_row"], r["R_kpc"], r["z_kpc"]] = r
        labs = dict((t, lab) for lab, t in ODF_ROWS)
        for _, tag in ODF_ROWS:
            o = ODF[foot, tag]; gRT, gzT = o["FT"](RG, ZG); gRN, gzN = o["FN"](RG, ZG); gRR, gzR = o["RMv"](RG, ZG)
            for i in range(len(TB.RT)):
                for j in range(len(TB.ZT)):
                    r = tab[labs[tag], f"{TB.RT[i]:.2f}", f"{TB.ZT[j]:.2f}"]
                    for col, v in (("gR_total", gRT), ("gz_total", gzT), ("gR_newton_baryons", gRN), ("gz_newton_baryons", gzN),
                                   ("gR_round_reading_RMv", gRR), ("gz_round_reading_RMv", gzR)):
                        a = v[i, j] * ACC; t = float(r[col]); ncmp += 1
                        e = abs(a - t); rel = e / abs(t) if t != 0 else 0.0
                        if not (rel <= 5e-7 or e <= 1e-17):
                            nbad += 1
        for r in csv.DictReader(l for l in open(os.path.join(ODFDIR, f"ODF1_LOS_{foot}.csv")) if not l.startswith("#")):
            tag = dict(ODF_ROWS)[r["baryon_row"]]
            a = dalos_odf(foot, tag, float(r["l_deg"]), float(r["b_deg"]), float(r["d_kpc"])); t = float(r["alos_total"]); ncmp += 1
            e = abs(a - t)
            if not (e <= 5e-7 * abs(t) or e <= 1e-17):
                nbad += 1
    ok["KA2"] = nbad == 0
    say(f"{'PASS' if ok['KA2'] else 'FAIL'} KA2 ODF1's frozen tables (5 rows, both footings, total / Newton / RMv, and the LOS files): {ncmp} numbers, {nbad} off by more than 5e-7 relative and 1e-17")
    # KA3: a pulsar at the Sun
    w = 0.0
    for foot in FOOT:
        for (m, t, fn) in models(foot):
            v = fn(37.0, 21.0, 1e-6)
            if v == v:
                w = max(w, abs(v))
    ok["KA3"] = w < 1e-15
    say(f"{'PASS' if ok['KA3'] else 'FAIL'} KA3 d = 1e-6 kpc, every model: max |a_los| = {w:.2e} (line 1e-15)")
    # KA4: the distance rule
    t1 = distance_rule(2.0, 0.1, None, None, None); t2 = distance_rule(0.5, 0.3, None, 1.2, None); t3 = distance_rule(None, None, 3.0, None, None)
    ok["KA4"] = (abs(t1[2] - 0.5) < 1e-12 and abs(t1[4] - 0.05) < 1e-12 and abs(t2[2] - 1.2) < 1e-12 and abs(t2[4] - 0.3) < 1e-12
                 and abs(t3[2] - 3.0) < 1e-12 and abs(t3[4] - 0.2) < 1e-12)
    say(f"{'PASS' if ok['KA4'] else 'FAIL'} KA4 distance rule: d50 {t1[2]:.3f} {t2[2]:.3f} {t3[2]:.3f} kpc, f_d {t1[4]:.3f} {t2[4]:.3f} {t3[4]:.3f} (want 0.5 1.2 3.0 / 0.05 0.3 0.2)")
    # KA5: slab identity, and the McMillan value beside
    slab = lambda R, z: (np.zeros_like(np.asarray(z, float)), -2.0e-10 * np.tanh(np.asarray(z, float) / 0.3))
    K, Sg = kz_sigma(slab, 8.0, 1.1); ok["KA5"] = abs(Sg / K - 1) < 1e-10
    fn = gRz_fn("canonical", "ODF1", "mcm"); K, Sg = kz_sigma(fn, R0, 1.1, radial_factor=(2.0 if SAB == "S5" else 1.0))
    K2, Sg2 = kz_sigma(fn, R0, 1.1, h=0.1)
    say(f"{'PASS' if ok['KA5'] else 'FAIL'} KA5 slab: Sigma/K = {kz_sigma(slab, 8.0, 1.1)[1] / kz_sigma(slab, 8.0, 1.1)[0]:.12f}; "
        f"ODF1 McMillan canonical at (R0, 1.1): K_z/2piG {K:.2f}, Sigma(<1.1) {Sg:.2f} (h 0.1: {Sg2:.2f}) Msun/pc^2")
    ok["S5_probe"] = abs(Sg / Sg2 - 1)
    return ok


# ============================================================== main
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    say(f"PRG1 {MODE} {('SABOTAGE ' + SAB) if SAB else ''} | ODF1 grid: {GR.desc()}")
    cache = solve_all()
    ok = checks()
    if SAB:
        open(os.path.join(HERE, f"prg1_checks_SABOTAGE_{SAB}.out"), "w").write("\n".join(LOG) + "\n"); return
    if MODE == "checks":
        open(os.path.join(HERE, "prg1_checks.out"), "w").write("\n".join(LOG) + "\n"); return
    np.savez_compressed(os.path.join(HERE, "prg1_odf1_potentials.npz"), **cache)
    # ---------------- pulsars
    P_, drop = pulsar_list()
    say(f"\npulsars: {len(P_)} predicted, {len(drop)} dropped")
    with open(os.path.join(HERE, "PRG1_PULSARS_EXCLUDED.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["name", "reason"]); w.writerows(drop)
    with open(os.path.join(HERE, "PRG1_PULSARS_INPUT.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["name", "l_deg", "b_deg", "distance_method", "d16_kpc", "d50_kpc", "d84_kpc", "f_d", "pb_days", "bincomp", "pta_memory_unverified"])
        for p in P_:
            w.writerow([p["name"], p["l"], p["b"], p["method"], f"{p['d16']:.5f}", f"{p['d50']:.5f}", f"{p['d84']:.5f}", f"{p['f_d']:.4f}", p["pb"], p["bincomp"], p["pta"]])
    anc = forecast_anchor()
    say(f"forecast anchor: {anc['n']} orbital errors of the seen sets, log10 sigma = {anc['c0']:.3f} + {anc['c1']:.3f} log10(Pb/day); median v_t {anc['vt_kms']:.0f} km/s ({anc['n_vt']} pulsars)")
    summary = {}
    for foot in FOOT:
        rows, summ = [], []
        mods = models(foot)
        for p in P_:
            vals = {}
            n, Sun, X = geom(p["l"], p["b"], p["d50"]); R, z = math.hypot(X[0], X[1]), X[2]
            for (m, t, fn) in mods:
                a = [fn(p["l"], p["b"], d) for d in (p["d16"], p["d50"], p["d84"])]
                vals[m, t] = a
                cov = all(v == v for v in a)
                rows.append([p["name"], f"{p['l']:.3f}", f"{p['b']:.3f}", p["method"], f"{p['d50']:.4f}", f"{R:.4f}", f"{z:.4f}", foot, m, t]
                            + ([f"{a[1]:.6e}", f"{a[0]:.6e}", f"{a[2]:.6e}", f"{min(a):.6e}", f"{max(a):.6e}"] if cov else ["", "", "", "", ""])
                            + ["covered" if cov else "NOT COVERED"])
            # gaps (census rows, same row), band
            band = max((max(vals["ODF1", t]) - min(vals["ODF1", t])) / 2 for _, t in ODF_ROWS if all(v == v for v in vals["ODF1", t])) \
                if any(all(v == v for v in vals["ODF1", t]) for _, t in ODF_ROWS) else float("nan")
            try:
                gR = min(abs(vals["ODF1", t][1] - vals["RMv", t][1]) for t in CENSUS)
                gH = min(abs(vals["ODF1", t][1] - vals[m, t][1]) for t in CENSUS for m in MASSES)
            except Exception:
                gR = gH = float("nan")
            sf = {y: sigma_forecast(p, anc, y, band if band == band else 0.0) for y in (0, 5, 10)}
            summ.append(dict(name=p["name"], gap_RMv=gR, gap_H=gH, band=band, sf=sf, vals=vals, p=p, R=R, z=z))
        # write predictions
        fn_ = os.path.join(HERE, f"PRG1_PULSAR_PREDICTIONS_{foot}.csv")
        with open(fn_, "w", newline="") as fh:
            fh.write(f"# PRG1 sealed pulsar predictions, {foot} footing (a0 = {A0_SI[foot]:.4e} m/s^2). a_los = [g(X) - g(Sun)] . n in m/s^2, "
                     "positive = away from the Sun; value at d50, band [min, max] over d16, d50, d84. ODF1 = the fixed flattened shape. "
                     "Information only; kappa = 1/2, 5.41, L* FITTED; never pooled.\n")
            w = csv.writer(fh); w.writerow(["name", "l_deg", "b_deg", "distance_method", "d50_kpc", "R_kpc", "z_kpc", "footing", "model", "baryon_row",
                                            "alos_d50", "alos_d16", "alos_d84", "band_lo", "band_hi", "status"]); w.writerows(rows)
        fs = os.path.join(HERE, f"PRG1_PULSAR_POWER_{foot}.csv")
        with open(fs, "w", newline="") as fh:
            fh.write(f"# PRG1 power per pulsar, {foot}: gaps (ODF1 - rival, same census row, min over rows and halo masses) at d50; "
                     "ODF1 distance half-band; forecast total error now / 5 / 10 years (criteria section 7, not a measurement); PL1 flags from the forecast.\n")
            w = csv.writer(fh); w.writerow(["name", "distance_method", "f_d", "pb_days", "gap_RMv", "gap_halo", "sigma_band", "sigma_needed_RMv_1sig",
                                            "sigma_needed_halo_1sig", "sigma_fc_now", "sigma_fc_5yr", "sigma_fc_10yr",
                                            "PL1_RMv_now", "PL1_RMv_10yr", "PL1_halo_now", "PL1_halo_10yr", "pta_memory_unverified"])
            for s in summ:
                need = lambda g: math.sqrt(max(g * g - s["band"] ** 2, 0.0)) if g == g and s["band"] == s["band"] else float("nan")
                w.writerow([s["name"], s["p"]["method"], f"{s['p']['f_d']:.4f}", s["p"]["pb"], f"{s['gap_RMv']:.3e}", f"{s['gap_H']:.3e}", f"{s['band']:.3e}",
                            f"{need(s['gap_RMv']):.3e}", f"{need(s['gap_H']):.3e}", f"{s['sf'][0]:.3e}", f"{s['sf'][5]:.3e}", f"{s['sf'][10]:.3e}",
                            int(s["sf"][0] < s["gap_RMv"]), int(s["sf"][10] < s["gap_RMv"]), int(s["sf"][0] < s["gap_H"]), int(s["sf"][10] < s["gap_H"]), s["p"]["pta"]])
        summary[foot] = summ
    # ---------------- counts and PL2 on the forecast sets
    say("\nPL1 / PL2 on the forecast errors (criteria sections 6, 7; not a measurement):")
    pl2res = {}
    for foot in FOOT:
        summ = summary[foot]
        cov = [s for s in summ if s["gap_RMv"] == s["gap_RMv"]]
        say(f"  {foot}: {len(summ)} predicted, {len(cov)} covered by the rivals (record's grid)")
        for X, key in (("RMv", "gap_RMv"), ("halo", "gap_H")):
            for y in (0, 5, 10):
                cnt = [s for s in cov if s["sf"][y] < s[key]]
                res = pl2(cnt, X, y, foot)
                pl2res[foot, X, y] = res
                say(f"    against {X:4s} {('now' if y == 0 else f'in {y} yr'):8s}: {len(cnt):3d} pass PL1"
                    + (f"; PL2 min power {res['pmin']:.3f} (pair {res['pair']}), {'MET' if res['met'] else 'NOT MET'}" if res else "; PL2 NOT MET (fewer than 3)")
                    + (f" | {', '.join(s['name'] for s in cnt[:12])}{' ...' if len(cnt) > 12 else ''}" if cnt else ""))
        s1125 = [s for s in summ if s["name"] == "J1125+7819"]
        if s1125:
            s = s1125[0]
            say(f"    J1125+7819: method {s['p']['method']} d50 {s['p']['d50']:.3f} kpc, gap RMv {s['gap_RMv']:.2e}, gap halo {s['gap_H']:.2e}, band {s['band']:.2e}, "
                f"forecast now {s['sf'][0]:.2e}, 10 yr {s['sf'][10]:.2e} m/s^2; ODF1 at d50 (5 rows): " +
                ", ".join(f"{s['vals']['ODF1', t][1]:.3e}" for _, t in ODF_ROWS))
    # information: second programs at the pulsars (no word)
    for foot in FOOT:
        d1, d2 = [], []
        for s_ in summary[foot]:
            p = s_["p"]
            for t in CENSUS:
                a = s_["vals"]["RMv", t][1]; e = s_["vals"]["EF", t][1]; o = s_["vals"]["ODF1", t][1]
                if a == a and abs(a) > 1e-11:
                    d1.append(abs(dalos_odf(foot, t, p["l"], p["b"], p["d50"], "RMv") / a - 1))
                if e == e and abs(e) > 1e-11:
                    d2.append(abs(o / e - 1))
        say(f"  information {foot}: ODF1's RMv class vs DPS1's RM-v at the pulsars (|a| > 1e-11): median {np.median(d1):.2%}, 90th pct {np.percentile(d1, 90):.2%}; "
            f"ODF1 (eps 0.003, own solver) vs the record's EF (PSR1 tables): median {np.median(d2):.2%}, 90th pct {np.percentile(d2, 90):.2%} ({len(d1)}, {len(d2)} values)")
    # planted truth for PL2
    planted(summary)
    # ---------------- K_z tables
    say("\nK_z tables:")
    kzsum = {}
    for foot in FOOT:
        rows = []
        for (m, t) in kz_models(foot):
            fn = gRz_fn(foot, "EF" if m == "EF_info" else m, t)
            for R in RK:
                for z in ZK:
                    try:
                        K, Sg = kz_sigma(fn, float(R), z, rmax=(16.0 if m not in ("ODF1", "RMv_odf1_info") else 30.0))
                    except ValueError:
                        K = Sg = float("nan")
                    rows.append([foot, m, t, f"{R:.3f}", f"{z:.2f}", f"{K:.4f}", f"{Sg:.4f}"])
                    kzsum[foot, m, t, float(R), z] = (K, Sg)
        with open(os.path.join(HERE, f"PRG1_KZ_PREDICTIONS_{foot}.csv"), "w", newline="") as fh:
            fh.write(f"# PRG1 sealed vertical-force predictions, {foot} footing. K_z/(2 pi G) and Sigma(<z) (total dynamical surface density "
                     "within +-z) in Msun/pc^2. ODF1 = the fixed flattened shape. Information only; kappa = 1/2, 5.41, L* FITTED; never pooled.\n")
            w = csv.writer(fh); w.writerow(["footing", "model", "baryon_row", "R_kpc", "z_kpc", "Kz_over_2piG", "Sigma_lt_z"]); w.writerows(rows)
    kz_report(kzsum)
    json.dump(dict(anchor=anc, pl2={f"{a}|{b}|{c}": v for (a, b, c), v in pl2res.items()}, checks=ok),
              open(os.path.join(HERE, "prg1_summary.json"), "w"), indent=1, default=str)
    say(f"\ndone in {time.time() - T0:.0f} s")
    open(os.path.join(HERE, "prg1_all.out"), "w").write("\n".join(LOG) + "\n")


def pl2(cnt, X, y, foot, scale=1.0):
    if len(cnt) < 3:
        return None
    k = len(cnt); thr = CHI2.isf(PLINE, k); pmin, pair = 2.0, None
    Xs = [("RMv", t) for t in CENSUS] if X == "RMv" else [(m, t) for m in MASSES for t in CENSUS]
    for _, r in ODF_ROWS:
        if any(s["vals"]["ODF1", r][1] != s["vals"]["ODF1", r][1] for s in cnt):
            continue
        for (m, t) in Xs:
            lam = sum(((s["vals"]["ODF1", r][1] - s["vals"][m, t][1]) / (s["sf"][y] * scale)) ** 2 for s in cnt)
            pw = float(NCX2.sf(thr, k, lam))
            if pw < pmin:
                pmin, pair = pw, f"ODF1 {r} vs {m} {t}, lambda {lam:.1f}"
    return dict(k=k, pmin=pmin, pair=pair, met=pmin >= 0.5)


def planted(summary):
    rng = np.random.default_rng(20270101)
    for foot in FOOT:
        cov = [s for s in summary[foot] if s["gap_RMv"] == s["gap_RMv"]]
        cnt = [s for s in cov if s["sf"][10] < s["gap_RMv"]] or cov
        truth = np.array([s["vals"]["ODF1", "R_Lian_F_Val"][1] for s in cnt]); sig = np.array([s["sf"][10] for s in cnt])
        mock = truth + rng.normal(0, 1, len(cnt)) * sig
        p_odf = CHI2.sf(float(np.sum(((mock - truth) / sig) ** 2)), len(cnt))
        mock2 = truth + rng.normal(0, 1, len(cnt)) * sig / 100
        p_rmv = [CHI2.sf(float(np.sum(((mock2 - np.array([s["vals"]["RMv", t][1] for s in cnt])) / (sig / 100)) ** 2)), len(cnt)) for t in CENSUS]
        okp = p_odf >= PLINE and all(p < PLINE for p in p_rmv)
        say(f"  planted truth {foot}: {len(cnt)} pulsars, mock from ODF1 middle1 with 10-year errors: p(ODF1 middle1) = {p_odf:.3f}; "
            f"errors / 100: p(RMv) on the four rows max {max(p_rmv):.1e} -> {'READY' if okp else 'NOT READY'}")


def kz_report(kz):
    for foot in FOOT:
        say(f"  {foot}:")
        for R, z in ((R0, 1.1), (R0, 2.0), (R0, 0.5), (12.0, 1.1), (6.0, 1.1)):
            parts = []
            for m in ("ODF1", "RMv", "RMphi", "EF", "N"):
                ts = [t for _, t in ODF_ROWS] if m == "ODF1" else CENSUS
                v = [kz[foot, m, t, R, z][0] for t in ts]
                parts.append(f"{m} {min(v):.1f}-{max(v):.1f}")
            hv = [kz[foot, m, t, R, z][0] for m in MASSES for t in CENSUS]
            parts.append(f"halo {min(hv):.1f}-{max(hv):.1f}")
            say(f"    K_z/2piG at R {R}, |z| {z}: " + "; ".join(parts))
        for m in ("ODF1", "RMv", "EF") + tuple(MASSES[:1]) + tuple(MASSES[-1:]):
            ts = [t for _, t in ODF_ROWS] if m == "ODF1" else CENSUS
            rat = [kz[foot, m, t, R0, 2.0][0] / kz[foot, m, t, R0, 1.1][0] for t in ts]
            say(f"    ratio K_z(R0, 2.0)/K_z(R0, 1.1), {m}: {min(rat):.3f}-{max(rat):.3f}")
        # separation: gap fraction, cross-row min
        for X, Xl in (("RMv", [("RMv", t) for t in CENSUS]), ("halo", [(m, t) for m in MASSES for t in CENSUS])):
            best = []
            for R in (6.0, 8.0, 10.0, 12.0):
                for z in ZK:
                    o = [kz[foot, "ODF1", t, R, z][0] for _, t in ODF_ROWS]; x = [kz[foot, m, t, R, z][0] for m, t in Xl]
                    same = min(abs(kz[foot, "ODF1", t, R, z][0] - kz[foot, m, tt, R, z][0]) for m, tt in Xl for t in [tt])
                    cross = min(abs(a - c) for a in o for c in x) if not (min(o) <= max(x) and min(x) <= max(o)) else 0.0
                    best.append((same / np.mean(o), R, z, same, cross))
            best.sort(reverse=True)
            b = best[0]
            say(f"    ODF1 vs {X}: largest same-row gap at R {b[1]}, |z| {b[2]}: {b[3]:.1f} Msun/pc^2 ({100 * b[0]:.0f} % of ODF1); "
                f"cross-row separation (ODF1 five rows vs all {X} rows) there {b[4]:.1f}")


if __name__ == "__main__":
    main()
