#!/usr/bin/env python3
"""FLT1: a one-parameter family of cold shapes near the Sun (spheroids of axis ratio q on the round reading's profile,
normalised to the round reading's in-plane cold speed at R0), scanned against the near-plane data on MPD2's 25 counts
(FROZEN_CRITERIA.md, c8884d8400).

    python3 -I -B flt1.py all                        full run -> flt1.out, flt1_results.json
    FLT1_SAB=S1|S2|S3 python3 -I -B flt1.py checks   sabotage runs (known answers only) -> flt1_checks_SABOTAGE_*.out
    FLT1_FINE=1 ...                                  K5: u points and m table doubled (used inside the run)

Units inside: kpc, km/s, Msun; KZ in Msun/pc^2 (K_z / 2 pi G), potentials in km^2/s^2.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SAB = os.environ.get("FLT1_SAB", "")
MODE = sys.argv[1] if len(sys.argv) > 1 else "all"
os.environ["MPD2_SAB"] = ""; os.environ["MPD1_SAB"] = ""; os.environ["MPD5_SAB"] = ""
LOG = []
T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


_argv = sys.argv; sys.argv = [_argv[0], "import"]
P5 = load("mpd5_mod", os.path.join(ROOT, "closure_2027_01_01", "MPD5_round_reading_at_400_pc", "mpd5.py"))
sys.argv = _argv
P2 = P5.P2; S = P2.S; TB = P5.TB
G = S.G; R0 = S.R0; PC2 = 1e6
TWO_PI_G = 2 * math.pi * G
FOOT = ("canonical", "alt")
RHO = P2.RHO; LABEL = P2.LABEL

J4 = json.load(open(os.path.join(ROOT, "closure_2027_01_01", "MPD4_published_vertical_force_below_1kpc", "mpd4_results.json")))
J3 = json.load(open(os.path.join(ROOT, "closure_2027_01_01", "MPD3_own_dr4_jeans_potential_at_400_pc", "mpd3_models.json")))
J5 = json.load(open(os.path.join(ROOT, "closure_2027_01_01", "MPD5_round_reading_at_400_pc", "mpd5_results.json")))

# ---------------------------------------------------------------- data (page section 3)
WA = (301.8, 6.0); WB = (312.9, 11.2); SEG = (242.5, 47.4)
# MPD4's MEAS, copied verbatim (mpd4.py lines 49-62), the T1..T6 rows only
TEAMS = [("KG", "T1", "KZ", 1.1, 71.0, 6.0, 6.0), ("HF8", "T2", "SR", 0.8, 65.0, 6.0, 6.0), ("HF11", "T2", "SR", 1.1, 74.0, 6.0, 6.0),
         ("ZH", "T3", "KZ", 1.0, 67.0, 6.0, 6.0), ("BR", "T3", "SR", 1.1, 68.0, 4.0, 4.0), ("BI35", "T4", "KZ", 0.35, 44.2, 2.3, 2.9),
         ("BI10", "T4", "KZ", 1.0, 68.5, 1.0, 1.0), ("XI", "T5", "KZ", 1.0, 78.7, 3.9, 4.7), ("GU", "T5", "KZ", 1.0, 74.7, 1.4, 1.4),
         ("HO", "T6", "SR", 1.1, 72.0, 6.0, 9.0)]
ZK = (0.35, 0.8, 1.0, 1.1)

# ---------------------------------------------------------------- family numerics
FINE = os.environ.get("FLT1_FINE", "") == "1"
NU = 4000 if FINE else 2000
NM = 2400 if FINE else 1200
S_U = np.linspace(-25.0, 25.0, NU); U = np.exp(S_U); DS = S_U[1] - S_U[0]
WU = np.full(NU, DS); WU[0] = WU[-1] = DS / 2                  # trapezoid in ln u
MTAB = np.exp(np.linspace(math.log(2e-3), math.log(600.0), NM))
ZP = np.linspace(0.0, 0.4, 201)                                 # P(0.4) and Seg
IZ01 = 50                                                        # ZP[50] = 0.1
PTS_R = np.concatenate([np.full(ZP.size, R0), np.full(len(ZK), R0), [R0]])
PTS_Z = np.concatenate([ZP, np.array(ZK), [0.0]])
QGRID = np.unique(np.concatenate([np.exp(np.linspace(math.log(0.02), math.log(5.0), 121)), [1.0]]))
EXPZ = 0.5 if SAB == "S2" else 1.5


def newton(rho):
    return P5.newton(1, rho)


def round_profile(rho, foot, pre):
    """RM-v on the count (MPD5's rmv_on_count): M_c(<m) table and rho_round(m) (signed)."""
    gr, M, FN, sN = pre
    a0 = S.A0[foot] * (2.0 if SAB == "S3" else 1.0)
    rm = TB.RMv(gr, M, FN, a0)
    def Mc(r):
        r = np.atleast_1d(np.asarray(r, float)); gNR = -FN(r, np.zeros_like(r))[0]
        return r * (r * TB.law(gNR, a0)) / G - rm.Mb(r)
    Mt = Mc(MTAB)
    dM = np.gradient(Mt, MTAB)
    rt = dM / (4 * math.pi * MTAB ** 2)
    return Mc, rt


def fam_raw(rt, q, R, z):
    """unnormalised (A = 1) family pull at points (R, z): returns g_R, g_z in (km/s)^2/kpc."""
    R = np.asarray(R, float)[:, None]; z = np.asarray(z, float)[:, None]; u = U[None, :]
    m = np.sqrt(R * R / (1 + u) + z * z / (q * q + u))
    rho = np.interp(np.log(np.maximum(m, MTAB[0])), np.log(MTAB), rt, right=0.0)
    base = rho * u * WU[None, :]                                # du = u ds
    iR = (base / ((1 + u) ** 2 * np.sqrt(q * q + u))).sum(1)
    iz = (base / ((1 + u) * (q * q + u) ** EXPZ)).sum(1)
    c = 2 * math.pi * G * q
    return -c * R[:, 0] * iR, -c * z[:, 0] * iz


def fam_norm(rt, q, Mc_R0):
    gR0, _ = fam_raw(rt, q, np.array([R0]), np.array([0.0]))
    target = G * Mc_R0 / R0 ** 2
    return 1.0 if SAB == "S1" else float(target / -gR0[0])


def quantities_from_gz(gz):
    """gz at PTS (total, (km/s)^2/kpc) -> dict P, Seg, KZ at ZK."""
    gzp = -gz[:ZP.size]
    cum = np.concatenate([[0.0], np.cumsum((gzp[1:] + gzp[:-1]) / 2 * np.diff(ZP))])
    out = dict(P=float(cum[-1]), Seg=float(cum[-1] - cum[IZ01]))
    for i, Z in enumerate(ZK):
        out[f"KZ{Z}"] = float(abs(gz[ZP.size + i]) / TWO_PI_G / PC2)
    return out


def family_scan(rt, Mc, gzN, qs):
    """for each q: quantities of baryons + family member; also A and in-plane check."""
    McR0 = float(Mc(np.array([R0]))[0])
    res = []
    for q in qs:
        gR, gz = fam_raw(rt, q, PTS_R, PTS_Z)
        A = 1.0 if SAB == "S1" else float(G * McR0 / R0 ** 2 / -gR[-1])
        qq = quantities_from_gz(gzN + A * gz)
        qq.update(q=float(q), A=A, vc2_ratio=float(R0 * A * -gR[-1] / (G * McR0 / R0)))
        res.append(qq)
    return res


# ---------------------------------------------------------------- statistics
def nfac(model, val, su, sd):
    return (model - val) / (su if model >= val else sd)


def chi2_single(key, qd, meas):
    return ((qd[key] - meas[0]) / meas[1]) ** 2


def chi2_teams(qd, S_=1.0):
    return sum((nfac(qd[f"KZ{Z}"], v, su, sd) / S_) ** 2 for (_, _, _, Z, v, su, sd) in TEAMS)


def ranges(qs, chi):
    lq = np.log(qs); i = int(np.argmin(chi)); cmin = chi[i]
    if 0 < i < len(qs) - 1:
        y0, y1, y2 = chi[i - 1], chi[i], chi[i + 1]; x0, x1, x2 = lq[i - 1], lq[i], lq[i + 1]
        den = (x0 - x1) * (x0 - x2) * (x1 - x2)
        a = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / den
        b = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / den
        cc = (x1 * x2 * (x1 - x2) * y0 + x2 * x0 * (x2 - x0) * y1 + x0 * x1 * (x0 - x1) * y2) / den
        if a > 0:
            xb = -b / (2 * a); qbest = math.exp(xb); cmin = min(cmin, cc - b * b / (4 * a))
        else:
            qbest = qs[i]
    else:
        qbest = qs[i]
    out = dict(qbest=float(qbest), chi2min=float(cmin), edge=(i == 0 or i == len(qs) - 1))
    for lev, nm in ((1.0, "r1"), (4.0, "r2")):
        inside = chi - cmin <= lev
        idx = np.where(inside)[0]
        # contiguous block around the minimum
        lo = hi = i
        while lo - 1 >= 0 and inside[lo - 1]:
            lo -= 1
        while hi + 1 < len(qs) and inside[hi + 1]:
            hi += 1
        def edge_interp(j_in, j_out):
            c1, c2 = chi[j_in] - cmin - lev, chi[j_out] - cmin - lev
            t = c1 / (c1 - c2) if c1 != c2 else 0.0
            return float(math.exp(lq[j_in] + t * (lq[j_out] - lq[j_in])))
        qlo = None if lo == 0 else edge_interp(lo, lo - 1)
        qhi = None if hi == len(qs) - 1 else edge_interp(hi, hi + 1)
        out[nm] = (qlo, qhi); out[nm + "_blocks"] = int(len(idx) != hi - lo + 1)
    return out


def fr(r):
    lo, hi = r
    if lo is None and hi is None:
        return "all q (0.02 to 5)"
    if lo is None:
        return f"<= {hi:.3g} (open at 0.02)"
    if hi is None:
        return f">= {lo:.3g} (open at 5)"
    return f"{lo:.3g} to {hi:.3g}"


def category(Dodf, Drnd, qbest, qodf):
    o_out, r_out = Dodf > 4, Drnd > 4
    if not o_out and r_out:
        return "F"
    if o_out and not r_out:
        return "R"
    if not o_out and not r_out:
        return "C"
    if qbest > 1:
        return "P"
    if qodf is not None and qbest < qodf:
        return "FF"
    return "I"


def word_of(cats, usable):
    U_ = len(usable)
    if U_ < 13:
        return "NOT EVALUABLE ON THIS SET"
    T = math.ceil(2 * U_ / 3)
    c = {k: sum(1 for x in usable if cats[x] == k) for k in ("R", "F", "C", "I", "P", "FF")}
    for k, w in (("R", "FAVOURS ROUND"), ("F", "FAVOURS FLATTENED"), ("I", "FAVOURS INTERMEDIATE"), ("P", "FAVOURS PROLATE"),
                 ("FF", "FAVOURS FLATTER THAN ODF1")):
        if c[k] >= T:
            return w
    if c["R"] + c["P"] >= T:
        return "FAVOURS ROUND OR ROUNDER"
    if c["F"] + c["FF"] >= T:
        return "FAVOURS FLATTENED OR FLATTER"
    if c["I"] + c["P"] + c["FF"] >= T and c["I"] >= T / 2:
        return "FAVOURS NEITHER, BETWEEN"
    return "CANNOT TELL"


# ---------------------------------------------------------------- pieces shared by checks and main
def counts():
    return P5.counts()


def prep(key, rho, foot, pre):
    Mc, rt = round_profile(rho, foot, pre)
    FN = pre[2]
    gzN = np.asarray(FN(PTS_R, PTS_Z)[1])
    return Mc, rt, gzN


def k3_grid(rt, Mc, q, gzN_unused=None):
    """second program: the family density on ODF1's grid, Newton-solved; cold part only."""
    McR0 = float(Mc(np.array([R0]))[0])
    A = fam_norm(rt, q, McR0)
    def rho(R, z):
        m = np.sqrt(np.asarray(R) ** 2 + np.asarray(z) ** 2 / (q * q))
        return A * np.interp(np.log(np.maximum(m, MTAB[0])), np.log(MTAB), rt, right=0.0)
    gr = P2.grid(1); M = gr.cell_mass(rho); sol = S.solve(gr, M); F = S.Field(gr, sol["P"])
    gz = np.asarray(F(PTS_R, PTS_Z)[1]); gR0 = float(np.asarray(F(np.array([R0]), np.array([0.0]))[0])[0])
    g_fR, g_fz = fam_raw(rt, q, PTS_R, PTS_Z)
    a = quantities_from_gz(gz); b = quantities_from_gz(A * g_fz)
    return a, b, gR0 * R0, float(A * g_fR[-1] * R0)


def known_answers(models, pres, preps_needed):
    ok = {}
    # K1
    k1 = True; ref5 = {f: {tuple(c["key"]): c["Phi400"] for c in J5["RMv"][f]} for f in FOOT}
    worst = {f: 0.0 for f in FOOT}
    for foot in FOOT:
        for key in preps_needed:
            Mc, rt, gzN = PREP[(key, foot)]
            q1 = family_scan(rt, Mc, gzN, [1.0])[0]
            d = q1["P"] / ref5[foot][key] - 1; worst[foot] = max(worst[foot], abs(d))
            if abs(d) > 0.005:
                k1 = False; say(f"K1 FAIL {foot} {'|'.join(key)}: q = 1 P {q1['P']:.2f} vs MPD5 {ref5[foot][key]:.2f} ({d:+.4f})")
            if key == ("mcm", "C-own", "-"):
                r4 = J4["rivals"][f"RM-v|mcm|{foot}"]["q"]
                for Z in (0.35, 1.1):
                    dz = q1[f"KZ{Z}"] / r4[f"KZ{Z}"] - 1
                    g = abs(dz) <= 0.01; k1 &= g
                    say(f"K1 {foot} McMillan own q = 1 KZ({Z}) {q1[f'KZ{Z}']:.2f} vs MPD4 RM-v {r4[f'KZ{Z}']:.2f} ({dz:+.4f}): {'PASS' if g else 'FAIL'}")
                say(f"K1 {foot} McMillan own q = 1 P(0.4) {q1['P']:.2f} vs MPD5 {ref5[foot][key]:.2f} ({d:+.5f})")
        say(f"K1 {foot}: worst |P(q=1)/MPD5 - 1| over {len(preps_needed)} counts = {worst[foot]:.5f} (line 0.005)")
    ok["K1"] = k1; say(f"K1 {'PASS' if k1 else 'FAIL'}")
    # K4
    k4 = True
    for foot in FOOT:
        key = ("mcm", "C-own", "-"); Mc, rt, gzN = PREP[(key, foot)]
        sc = family_scan(rt, Mc, gzN, QGRID)
        w = max(abs(x["vc2_ratio"] - 1) for x in sc); g = w <= 1e-4; k4 &= g
        say(f"K4 {foot} McMillan own: max |v_c,cold^2(R0) / round - 1| over {len(QGRID)} q = {w:.2e} (line 1e-4): {'PASS' if g else 'FAIL'}")
    ok["K4"] = k4
    # K3
    k3 = True
    key = ("mcm", "C-own", "-"); Mc, rt, gzN = PREP[(key, "canonical")]
    for q in (0.3, 2.0):
        a, b, gRg, gRf = k3_grid(rt, Mc, q)
        for nm in ("P", "KZ0.35", "KZ1.1"):
            d = a[nm] / b[nm] - 1; g = abs(d) <= 0.02; k3 &= g
            say(f"K3 q = {q} {nm}: grid solve {a[nm]:.3f} vs formula {b[nm]:.3f} ({d:+.4f}): {'PASS' if g else 'FAIL'}")
        d = gRg / gRf - 1; g = abs(d) <= 0.02; k3 &= g
        say(f"K3 q = {q} R0 g_R(R0,0): grid {gRg:.2f} vs formula {gRf:.2f} ({d:+.4f}): {'PASS' if g else 'FAIL'}")
    ok["K3"] = k3
    return ok


PREP = {}


def checks_only():
    say(f"FLT1 checks only; sabotage {SAB or 'none'}")
    models = counts()
    keys = list(models)
    pres = {}
    for key in keys:
        pres[key] = newton(models[key][0])
        for foot in FOOT:
            PREP[(key, foot)] = prep(key, models[key][0], foot, pres[key])
    ok = known_answers(models, pres, keys)
    say(f"checks (sabotage {SAB or 'none'}): {'ALL PASS' if all(ok.values()) else 'SOME FAIL'} {ok}")
    return ok


def odf_numbers(foot, key):
    k = foot + "|" + "|".join(key)
    o = J4["odf"][k]; s = J3[foot]["|".join(key)]
    return dict(P=o["P0.4"], Seg=s["seg"], **{f"KZ{Z}": o[f"KZ{Z}"] for Z in ZK})


def base_numbers(key):
    o = J4["newton"]["|".join(key)]; s = J3["baryons alone"]["|".join(key)]
    return dict(P=o["P0.4"], Seg=s["seg"], **{f"KZ{Z}": o[f"KZ{Z}"] for Z in ZK})


def main():
    global U, WU, MTAB
    say(f"FLT1 full run; frozen page c8884d8400; sabotage {SAB or 'none'}; NU {NU}, NM {NM}, {len(QGRID)} q values")
    models = counts(); keys = list(models)
    pres = {}
    for key in keys:
        pres[key] = newton(models[key][0])
        for foot in FOOT:
            PREP[(key, foot)] = prep(key, models[key][0], foot, pres[key])
    say(f"[{time.time() - T0:.0f} s] Newton fields and round profiles ready")
    ok = known_answers(models, pres, keys)
    R = dict(K=ok, scan={}, fits={}, words={}, headline={}, qodf={}, K2={}, K5={})
    SETS = ("W-A", "W-B", "TEAMS", "SEG", "JOINT")
    for foot in FOOT:
        say(f"\n==================== {foot}")
        cats = {s: {} for s in SETS}; usable = {s: [] for s in SETS}
        k2n = 0
        for key in keys:
            Mc, rt, gzN = PREP[(key, foot)]
            sc = family_scan(rt, Mc, gzN, QGRID)
            qs = np.array([x["q"] for x in sc])
            od = odf_numbers(foot, key); bn = base_numbers(key)
            # q_ODF1: P(q) against ODF1's P, root on the grid then bisection in ln q
            Pq = np.array([x["P"] for x in sc])
            qodf = None
            if Pq.max() >= od["P"] >= Pq.min():
                j = int(np.where(np.diff(np.sign(Pq - od["P"])) != 0)[0][0])
                lo, hi = math.log(qs[j]), math.log(qs[j + 1])
                for _ in range(40):
                    mid = 0.5 * (lo + hi); v = family_scan(rt, Mc, gzN, [math.exp(mid)])[0]["P"]
                    if (v - od["P"]) * (Pq[j] - od["P"]) > 0:
                        lo = mid
                    else:
                        hi = mid
                qodf = math.exp(0.5 * (lo + hi))
            # K2
            k2 = None
            if qodf is not None:
                m = family_scan(rt, Mc, gzN, [qodf])[0]
                dP = m["P"] / od["P"] - 1
                dSeg = (m["Seg"] - od["Seg"]) / (od["Seg"] - bn["Seg"])
                dK35 = (m["KZ0.35"] - od["KZ0.35"]) / (od["KZ0.35"] - bn["KZ0.35"])
                dK11 = (m["KZ1.1"] - od["KZ1.1"]) / (od["KZ1.1"] - bn["KZ1.1"])
                good = abs(dP) <= 1e-3 and abs(dSeg) <= 0.05 and abs(dK35) <= 0.15
                k2n += good
                k2 = dict(qodf=qodf, dP=dP, dSeg=dSeg, dK35=dK35, dK11=dK11, good=good, fam=m)
            R["qodf"][foot + "|" + "|".join(key)] = qodf; R["K2"][foot + "|" + "|".join(key)] = k2
            # chi2 curves
            chi = {}
            chi["W-A"] = np.array([chi2_single("P", x, WA) for x in sc])
            chi["W-B"] = np.array([chi2_single("P", x, WB) for x in sc])
            chi["SEG"] = np.array([chi2_single("Seg", x, SEG) for x in sc])
            ct = np.array([chi2_teams(x) for x in sc]); Sfac = max(1.0, math.sqrt(ct.min() / 9.0))
            chi["TEAMS"] = ct / Sfac ** 2
            chi["JOINT"] = chi["W-A"] + chi["TEAMS"] + chi["SEG"]
            iq1 = int(np.argmin(abs(qs - 1.0)))
            odchi = {"W-A": chi2_single("P", od, WA), "W-B": chi2_single("P", od, WB), "SEG": chi2_single("Seg", od, SEG),
                     "TEAMS": chi2_teams(od, Sfac)}
            odchi["JOINT"] = odchi["W-A"] + odchi["TEAMS"] + odchi["SEG"]
            line = f"{LABEL[key[0]]:12s} {key[1]:8s} {key[2]:4s} q_ODF1 {('%.3f' % qodf) if qodf else 'none':>6s}"
            R["fits"].setdefault(foot, {})["|".join(key)] = {}
            for s in SETS:
                rg = ranges(qs, chi[s])
                Do = odchi[s] - rg["chi2min"]; Dr = chi[s][iq1] - rg["chi2min"]
                use = (rg["chi2min"] <= 4) if s in ("W-A", "W-B", "SEG") else True
                cat = category(Do, Dr, rg["qbest"], qodf)
                if use:
                    usable[s].append(key)
                cats[s][key] = cat
                R["fits"][foot]["|".join(key)][s] = dict(rg, D_odf=Do, D_round=Dr, usable=use, cat=cat,
                                                         S=(Sfac if s in ("TEAMS", "JOINT") else None))
            R["scan"][foot + "|" + "|".join(key)] = sc
            say(line)
            for s in SETS:
                f = R["fits"][foot]["|".join(key)][s]
                extra = f" S {Sfac:.2f}{' poor' if Sfac > 2 else ''}" if s in ("TEAMS",) else ""
                say(f"      {s:6s} best q {f['qbest']:.3g}{' (edge)' if f['edge'] else ''}  1s {fr(f['r1'])}  2s {fr(f['r2'])}  "
                    f"chi2min {f['chi2min']:.2f}  D_ODF1 {f['D_odf']:+.1f}  D_round {f['D_round']:+.1f}  -> {f['cat']}"
                    f"{'' if f['usable'] else '  NO q FITS'}{extra}")
            if k2:
                say(f"      K2 at q_ODF1: P {k2['dP']:+.1e}, Seg {k2['dSeg']:+.3f} of cold share, KZ0.35 {k2['dK35']:+.3f}, "
                    f"(info) KZ1.1 {k2['dK11']:+.3f}: {'PASS' if k2['good'] else 'FAIL'}")
        R["K"]["K2_" + foot] = k2n
        say(f"\n   K2 {foot}: {k2n} of 25 counts within the lines (need >= 20): {'PASS' if k2n >= 20 else 'FAIL (q_ODF1 is P(0.4)-equivalent only)'}")
        say(f"\n   Words, {foot}:")
        R["words"][foot] = {}
        for s in SETS:
            w = word_of(cats[s], usable[s])
            c = {k: sum(1 for x in usable[s] if cats[s][x] == k) for k in ("R", "F", "C", "I", "P", "FF")}
            oo = sum(1 for x in usable[s] if R["fits"][foot]["|".join(x)][s]["D_odf"] > 4)
            ro = sum(1 for x in usable[s] if R["fits"][foot]["|".join(x)][s]["D_round"] > 4)
            R["words"][foot][s] = dict(word=w, usable=len(usable[s]), split=c, odf_out=oo, round_out=ro)
            say(f"   {s:6s}{' (information)' if s in ('W-B', 'JOINT') else ''}: {w}  usable {len(usable[s])}/25; split {c}; "
                f"ODF1 out (D > 4) on {oo}, round out on {ro}")
        ws = [R["words"][foot][s]["word"] for s in ("W-A", "TEAMS", "SEG")]
        soft = ("CANNOT TELL", "NOT EVALUABLE ON THIS SET")
        if ws[0] == ws[1] == ws[2]:
            h = ws[0]
        else:
            h = "DATA SETS DISAGREE"
            for i in range(3):
                others = [ws[j] for j in range(3) if j != i]
                if others[0] == others[1] and others[0] not in soft and ws[i] in soft:
                    h = others[0]
        if not (ok["K1"] and ok["K3"] and ok["K4"]):
            h = "NOT EVALUABLE"
        R["headline"][foot] = dict(word=h, sets=dict(zip(("W-A", "TEAMS", "SEG"), ws)))
        say(f"   HEADLINE {foot}: {h}   (W-A: {ws[0]}; TEAMS: {ws[1]}; SEG: {ws[2]})")
    # K5 convergence, by a fine sub-run of the same code
    say("\nK5 convergence (u points and m table doubled), McMillan own:")
    key = ("mcm", "C-own", "-")
    coarse = {}
    for foot in FOOT:
        Mc, rt, gzN = PREP[(key, foot)]
        coarse[foot] = family_scan(rt, Mc, gzN, [0.02, 0.3, 1.0, 5.0])
    NU2, NM2 = 2 * NU, 2 * NM
    S_U2 = np.linspace(-25.0, 25.0, NU2); U = np.exp(S_U2); d2 = S_U2[1] - S_U2[0]; WU = np.full(NU2, d2); WU[0] = WU[-1] = d2 / 2
    MTAB = np.exp(np.linspace(math.log(2e-3), math.log(600.0), NM2))
    k5 = True
    for foot in FOOT:
        Mc, rt, gzN = prep(key, models[key][0], foot, pres[key])
        fine = family_scan(rt, Mc, gzN, [0.02, 0.3, 1.0, 5.0])
        for a, b in zip(coarse[foot], fine):
            dP = abs(b["P"] / a["P"] - 1); dK = abs(b["KZ1.1"] / a["KZ1.1"] - 1); g = dP <= 0.003 and dK <= 0.003; k5 &= g
            say(f"   {foot} q = {a['q']}: P {a['P']:.2f} -> {b['P']:.2f} ({dP:.2e}), KZ1.1 {a['KZ1.1']:.3f} -> {b['KZ1.1']:.3f} ({dK:.2e}): {'PASS' if g else 'FAIL'}")
    R["K"]["K5"] = k5
    say(f"\nKnown answers: K1 {ok['K1']}, K3 {ok['K3']}, K4 {ok['K4']}, K5 {k5}, K2 {R['K']['K2_canonical']}/25 canonical, "
        f"{R['K']['K2_alt']}/25 alt; run time {time.time() - T0:.0f} s")
    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, (np.floating, np.integer)):
            return float(o)
        return o
    json.dump(clean(R), open(os.path.join(HERE, "flt1_results.json"), "w"), indent=1)
    open(os.path.join(HERE, "flt1.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    if MODE == "checks":
        ok = checks_only()
        open(os.path.join(HERE, f"flt1_checks_SABOTAGE_{SAB or 'none'}.out"), "w").write("\n".join(LOG) + "\n")
        sys.exit(0 if all(ok.values()) else 1)
    main()
