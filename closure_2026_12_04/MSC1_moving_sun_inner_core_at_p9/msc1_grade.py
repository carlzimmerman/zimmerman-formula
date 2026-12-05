#!/usr/bin/env python3
"""MSC1 grader: known answers KA1 (MS3 / AC24 reproduced), KA2 (static spherical core at P9), KA3 (linear wake vs
MVS2's closed form), power control P1, twins T1 / T2, the P9 ladder and the words. Criteria: FROZEN_CRITERIA.md
(03bb40e66a). Reads work/parts/<tag>/snap_*.npz written by msc1_hydro.py.

  caffeinate -i nice -n 17 python3 -I -B msc1_grade.py ka1|ka2|ka3|grade [--twin T2]
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
"""
import os, sys, json, glob, math, argparse, resource
sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from scipy.special import eval_legendre

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
PARTS = os.path.join(HERE, "work", "parts")
ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("ka1", "ka2", "ka3", "grade")); ap.add_argument("--twin", default="")
A = ap.parse_args()
OUT, RES = [], {"lane": "MSC1_moving_sun_inner_core_at_p9", "criteria": "03bb40e66a", "mode": A.mode, "twin": A.twin, "checks": {}}


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, detail):
    RES["checks"][name] = dict(ok=bool(ok), detail=str(detail)); P(f"{name} {'PASS' if ok else 'FAIL'} {detail}")


# ------------------------------------------------------------------ constants (identical to msc1_hydro.py)
Gn = 6.67430e-11; PC = 3.0856775814913673e16; MSUN = 1.98847e30; GMS = 1.32712440018e20; AU = 1.495978707e11
cl = 2.99792458e8; W = 229.8e3; RSUN = 6.957e8; LSTAR = 24.0; MU9 = 1e9 / (1e6 * PC); Kn = 4 * math.pi * Gn
RHO0 = {"canonical": 0.0447, "alt": 0.0514}
PLAN = {"Mars": (1.524, 1.4e-15), "Saturn": (9.58, 7.0e-15)}
ALPHA2_LINE = 2.4e-7; Q2_PARK = 5.2e-27
LMAX = 24
MASSES = {"canonical": (1e20, 1e21, 1e22, 7.958e21), "alt": (1e20, 1e21, 1e22, 9.150e21)}
SUPPLY = {"canonical": 7.958e21, "alt": 9.150e21}
LADDER = ("coarse", "medium", "fine")
GEO = (math.radians(23.4), math.radians(156.6))          # planets' polar angles from the upstream axis (MVS2 REVIEW:60)


def units(foot):
    gamL = Kn * (LSTAR * PC) ** 2 / 2
    chi = 1 / gamL + MU9 ** 2 / Kn
    RA = 2 * GMS / W ** 2
    Mu = chi * W ** 2 * RA ** 3
    qw = RHO0[foot] * MSUN / PC ** 3 / (chi * W ** 2)
    return dict(chi=chi, RA=RA, Mu=Mu, qw=qw, rin=RSUN / RA, rout=4.0, tunit=RA / W)


# ------------------------------------------------------------------ this lane's field code (finite-volume moments)
def legendre_and_dtheta(th):
    """P_l(cos th) and dP_l/dth for l = 0..LMAX (derivative by the stable recurrence P'_l = P'_{l-2} + (2l-1) P_{l-1})."""
    x = np.cos(th); Pl = np.zeros((LMAX + 1, len(th))); dPx = np.zeros_like(Pl)
    Pl[0] = 1.0; Pl[1] = x; dPx[1] = 1.0
    for l in range(2, LMAX + 1):
        Pl[l] = ((2 * l - 1) * x * Pl[l - 1] - (l - 1) * Pl[l - 2]) / l
        dPx[l] = dPx[l - 2] + (2 * l - 1) * Pl[l - 1]
    return Pl, -np.sin(th) * dPx


def cell_avg_legendre(te):
    """cell average of P_l(x) over x in [cos te_j+1, cos te_j]: (P_{l+1} - P_{l-1}) / (2l+1) differenced."""
    x = np.cos(te); Pe = np.array([eval_legendre(l, x) for l in range(LMAX + 2)])
    out = np.zeros((LMAX + 1, len(te) - 1)); dx = x[:-1] - x[1:]
    out[0] = 1.0
    for l in range(1, LMAX + 1):
        F = (Pe[l + 1] - Pe[l - 1]) / (2 * l + 1)
        out[l] = (F[:-1] - F[1:]) / dx
    return out


def moments_fv(m, re, te):
    """I_l = sum m r^l P_l with cell-averaged r^l and P_l (exact for q constant in each cell); also the Sun's
    acceleration G sum m <r^-2> <P_1> (G = 1 code), returned as the scalar a_sun along +z."""
    Pbar = cell_avg_legendre(te)                                   # (L, NT)
    mom_shell = np.einsum("it,lt->li", m, Pbar)                   # (L, NR)
    rm, rp = re[:-1], re[1:]
    I = np.zeros(LMAX + 1)
    for l in range(LMAX + 1):
        rl = 3 * (rp ** (l + 3) - rm ** (l + 3)) / ((l + 3) * (rp ** 3 - rm ** 3))
        I[l] = np.sum(mom_shell[l] * rl)
    rinv2 = 3 * (rp - rm) / (rp ** 3 - rm ** 3)
    a_sun = float(np.sum(mom_shell[1] * rinv2))
    return I, a_sun, mom_shell


def field_exterior(I, a_sun, rp, th):
    """per-l relative acceleration (body at (rp, th) minus the Sun) when all charge lies inside rp. Returns arl, atl
    (L, nth) and the Sun's term (ar_s, at_s)."""
    Pl, dPl = legendre_and_dtheta(th)
    arl = np.zeros((LMAX + 1, len(th))); atl = np.zeros_like(arl)
    for l in range(LMAX + 1):
        arl[l] = Pl[l] * (-(l + 1) * rp ** (-l - 2.0) * I[l])
        atl[l] = dPl[l] / rp * (rp ** (-l - 1.0) * I[l])
    return arl, atl, -a_sun * np.cos(th), a_sun * np.sin(th)


def field_general(m, re, te, rp, th, Mcore=0.0, ac15=False):
    """interior / exterior split at the exact radius rp (MS3's R1). ac15=True uses AC15's centroid radius and point
    P_l at cell centres (for KA1c); otherwise finite-volume averages. Returns arl, atl (L, nth) and Sun's term."""
    tc = 0.5 * (te[1:] + te[:-1])
    if ac15:
        rc = 0.75 * (re[1:] ** 4 - re[:-1] ** 4) / (re[1:] ** 3 - re[:-1] ** 3)
        x = np.cos(tc); Pc = np.array([eval_legendre(l, x) for l in range(LMAX + 1)])
        mom = np.einsum("it,lt->li", m, Pc)
        Iext1_0 = np.sum(mom[1] * rc ** (-2.0))
        j = int(np.searchsorted(re, rp, side="right") - 1)
        lo_, hi_ = re[j], re[j + 1]
        f_in = (rp ** 3 - lo_ ** 3) / (hi_ ** 3 - lo_ ** 3)
        r_a = 0.75 * (rp ** 4 - lo_ ** 4) / (rp ** 3 - lo_ ** 3) if f_in > 0 else rp
        r_b = 0.75 * (hi_ ** 4 - rp ** 4) / (hi_ ** 3 - rp ** 3) if f_in < 1 else rp
        inner = np.arange(len(rc)) < j; outer = np.arange(len(rc)) > j
        Pl = np.array([eval_legendre(l, np.cos(th)) for l in range(LMAX + 1)])
        dPl = np.zeros_like(Pl); xx = np.cos(th)
        for l in range(1, LMAX + 1):
            dPl[l] = l * (xx * Pl[l] - Pl[l - 1]) / np.where(np.abs(xx ** 2 - 1) > 1e-14, xx ** 2 - 1, 1e-14) * (-np.sin(th))
        arl = np.zeros((LMAX + 1, len(th))); atl = np.zeros_like(arl)
        for l in range(LMAX + 1):
            Ilt = np.sum(mom[l][inner] * rc[inner] ** l) + f_in * mom[l][j] * r_a ** l
            Igt = np.sum(mom[l][outer] * rc[outer] ** (-l - 1.0)) + (1 - f_in) * mom[l][j] * r_b ** (-l - 1.0)
            if l == 0:
                Ilt += Mcore
            arl[l] = Pl[l] * (-(l + 1) * rp ** (-l - 2.0) * Ilt + l * rp ** (l - 1.0) * Igt)
            atl[l] = dPl[l] / rp * (rp ** (-l - 1.0) * Ilt + rp ** l * Igt)
        return arl, atl, -Iext1_0 * np.cos(th), Iext1_0 * np.sin(th)
    # finite-volume version with interior / exterior split by whole shells (shell containing rp split by volume)
    Pbar = cell_avg_legendre(te); mom = np.einsum("it,lt->li", m, Pbar)
    rm_, rp_ = re[:-1], re[1:]
    inner = rp_ <= rp; outer = rm_ >= rp; mid = ~(inner | outer)
    Pl, dPl = legendre_and_dtheta(th)
    arl = np.zeros((LMAX + 1, len(th))); atl = np.zeros_like(arl)
    for l in range(LMAX + 1):
        rl_in = 3 * (rp_ ** (l + 3) - rm_ ** (l + 3)) / ((l + 3) * (rp_ ** 3 - rm_ ** 3))
        rl_out = np.where(l == 2, 3 * np.log(rp_ / rm_) / (rp_ ** 3 - rm_ ** 3),
                          3 * (rp_ ** (2 - l) - rm_ ** (2 - l)) / ((2 - l if l != 2 else 1) * (rp_ ** 3 - rm_ ** 3)))
        Ilt = np.sum(mom[l][inner] * rl_in[inner]) + (Mcore if l == 0 else 0.0)
        Igt = np.sum(mom[l][outer] * rl_out[outer])
        for k in np.where(mid)[0]:
            lo_, hi_ = rm_[k], rp_[k]; vol = hi_ ** 3 - lo_ ** 3
            Ilt += mom[l][k] * 3 * (rp ** (l + 3) - lo_ ** (l + 3)) / ((l + 3) * vol)
            Igt += mom[l][k] * (3 * math.log(hi_ / rp) / vol if l == 2 else 3 * (hi_ ** (2 - l) - rp ** (2 - l)) / ((2 - l) * vol))
        arl[l] = Pl[l] * (-(l + 1) * rp ** (-l - 2.0) * Ilt + l * rp ** (l - 1.0) * Igt)
        atl[l] = dPl[l] / rp * (rp ** (-l - 1.0) * Ilt + rp ** l * Igt)
    rinv2 = 3 * (rp_ - rm_) / (rp_ ** 3 - rm_ ** 3)
    a_sun = float(np.sum(mom[1] * rinv2))
    return arl, atl, -a_sun * np.cos(th), a_sun * np.sin(th)


TH = np.linspace(0.0, math.pi, 721)


def grade_core_snap(fpath, twin=""):
    """quantities for one core-mode snapshot (SI ratios to the lines)."""
    s = np.load(fpath)
    foot = str(s["foot"]); un = units(foot)
    q, re, te = s["q"], s["re"], s["te"]
    dV = 2 * np.pi * ((re[1:] ** 3 - re[:-1] ** 3) / 3)[:, None] * (np.cos(te[:-1]) - np.cos(te[1:]))[None, :]
    m = q * dV
    I, a_sun, _ = moments_fv(m, re, te)
    conv = Gn * un["Mu"] / un["RA"] ** 2
    out = dict(t=float(s["t"]), m_sum_code=float(m.sum()), m_sum_kg=float(m.sum() * un["Mu"]),
               a_sun_SI=a_sun * conv, I=[float(x) for x in I])
    clip = (np.abs(s["u"]) >= 3.0 - 1e-9) | (np.abs(s["v"]) >= 3.0 - 1e-9)
    out["clipped_charge_frac"] = float(m[clip].sum() / m.sum())             # D2 diagnostic
    drop = 1 if twin == "T2" else 0                              # T2: removes l = 1 instead of l = 0
    geo = (TH >= GEO[0]) & (TH <= GEO[1])
    for pl, (dAU, line) in PLAN.items():
        rp = dAU * AU / un["RA"]
        arl, atl, ars, ats = field_exterior(I, a_sun, rp, TH)
        ar_c, at_c = arl.sum(0) + ars, atl.sum(0) + ats
        keep = [l for l in range(LMAX + 1) if l != drop]
        ar_a, at_a = arl[keep].sum(0) + ars, atl[keep].sum(0) + ats
        ar2p, at2p = arl[2:].sum(0), atl[2:].sum(0)
        cnt = np.hypot(ar_c, at_c) * conv; ab = np.hypot(ar_a, at_a) * conv
        out[pl] = dict(counted=float(cnt.max() / line), absorbed=float(ab.max() / line),
                       absorbed_geo=float(ab[geo].max() / line), l_ge2=float(np.hypot(ar2p, at2p).max() * conv / line),
                       G2=float((ab.max() - ab.min()) / line), mono=float(abs(arl[0][0]) * conv / line),
                       drag=float(abs(a_sun) * conv / line),
                       frac_l=[float(np.hypot(arl[l], atl[l]).max() / max(np.hypot(arl[0], atl[0]).max(), 1e-300)) for l in range(1, LMAX + 1)])
        if pl == "Saturn":
            out[pl]["Qeff_over_park"] = float(np.hypot(arl[2], atl[2]).max() * conv / (rp * un["RA"]) / Q2_PARK)
    rp1 = AU / un["RA"]
    arl, atl, _, _ = field_exterior(I, a_sun, rp1, TH)
    norm = GMS / AU ** 2 * (W / cl) ** 2
    out["alpha2"] = float(np.hypot(arl[2], atl[2]).max() * conv / norm / ALPHA2_LINE)
    # shape: radius where q falls to 1e-3 of its max, per theta
    qmax = q.max(); rcen = np.sqrt(re[1:] * re[:-1])
    edge = [float(rcen[np.where(q[:, j] >= 1e-3 * qmax)[0].max()]) if np.any(q[:, j] >= 1e-3 * qmax) else 0.0 for j in range(q.shape[1])]
    out["edge_min_max_RA"] = [min(edge), max(edge)]
    out["frac_moment_l1_4"] = [float(abs(I[l]) / (abs(I[0]) * max(out["edge_min_max_RA"][1], 1e-30) ** l)) for l in range(1, 5)]
    return out


def snaps(tag):
    return sorted(glob.glob(os.path.join(PARTS, tag, "snap_*.npz")))


def tagof(kg, foot, reading, res, twin="", wind=1.0):
    return f"core{kg:.4g}_{foot}_{reading}_{res}" + (f"_{twin}" if twin else "") + (f"_wind{wind:g}" if wind != 1.0 else "")


def run_stats(tag, twin=""):
    fs = snaps(tag)
    if len(fs) != 5:
        return None
    rows = [grade_core_snap(f, twin) for f in fs]
    st = {}
    for conv_ in ("absorbed", "counted"):
        for pl in PLAN:
            v = [r[pl][conv_] for r in rows]; st[f"{pl}_{conv_}"] = (float(np.mean(v)), float(max(v) - min(v)))
    v = [r["alpha2"] for r in rows]; st["alpha2"] = (float(np.mean(v)), float(max(v) - min(v)))
    for k in ("absorbed_geo", "l_ge2", "G2", "mono", "drag"):
        for pl in PLAN:
            v = [r[pl][k] for r in rows]; st[f"{pl}_{k}"] = (float(np.mean(v)), float(max(v) - min(v)))
    v = [r["Saturn"]["Qeff_over_park"] for r in rows]; st["Saturn_Qeff_over_park"] = (float(np.mean(v)), float(max(v) - min(v)))
    st["m_sum_kg"] = [r["m_sum_kg"] for r in rows]; st["edge_RA"] = rows[-1]["edge_min_max_RA"]
    st["frac_moment_l1_4"] = rows[-1]["frac_moment_l1_4"]; st["a_sun_SI"] = [r["a_sun_SI"] for r in rows]
    st["frac_l_Mars_last"] = rows[-1]["Mars"]["frac_l"]
    st["clipped_charge_frac_max"] = max(r["clipped_charge_frac"] for r in rows)
    return st


# ================================================================== KA1
def ka1():
    new = os.path.join(PARTS, "M234_transmit_uniform_coarse_t1000", "snap_04.npz")
    old = os.path.join(REPO, "action_search_2026_11_05/AC24_moving_sun_powered/parts/M234_transmit_uniform_coarse_t1000/snap_04.npz")
    An, Bo = np.load(new), np.load(old)
    oka = all(np.array_equal(An[k], Bo[k]) for k in ("q", "u", "v")) and float(An["t"]) == float(Bo["t"])
    mx = max(float(np.max(np.abs(An[k] - Bo[k]))) for k in ("q", "u", "v"))
    check("KA1a", oka, f"legacy-mode rerun (M234 TRANSMIT UNIFORM coarse t1000) snap_04 == AC24's committed snap_04 bit for bit: max abs diff {mx:.1e}")
    # (b) MS3's grader path, executed from the original files (as ms3_grade.py:36-66)
    AC15 = os.path.join(REPO, "action_search_2026_11_05", "AC15_moving_sun_nonlinear")
    src = open(os.path.join(AC15, "grade.py")).read().split("\n")
    i0 = next(i for i, l in enumerate(src) if l.startswith("# ------------------------------------------------------------------ physical inputs"))
    i1 = next(i for i, l in enumerate(src) if l.startswith("# field-code test"))
    block = "\n".join(src[i0:i1])
    OLD = "    dq = qq - 1.0\n"; assert block.count(OLD) == 1
    block = block.replace(OLD, "    dq = qq - 1.0 + (PLANT(rc, tc, Mcell) if PLANT is not None else 0.0)\n")
    NS = {"np": np, "math": math, "glob": glob, "os": os, "json": json, "P": lambda s="": None,
          "PARTS": os.path.join(AC15, "parts"), "PLANT": None, "eval_legendre": eval_legendre}
    exec(compile(block, "AC15_grade_block", "exec"), NS)
    ms3 = open(os.path.join(REPO, "closure_2026_11_06/MS3_moving_sun_light/ms3_grade.py")).read()
    R_OLD1 = ms3[ms3.index('R_OLD1 = ('):ms3.index('R_NEW1 = (')]
    R_NEW1 = ms3[ms3.index('R_NEW1 = ('):ms3.index('R_OLD2 = (')]
    R_OLD2 = ms3[ms3.index('R_OLD2 = ('):ms3.index('R_NEW2 = (')]
    R_NEW2 = ms3[ms3.index('R_NEW2 = ('):ms3.index('assert fsrc.count')]
    loc = {}
    for chunk_ in (R_OLD1, R_NEW1, R_OLD2, R_NEW2):
        exec(chunk_, {}, loc)
    fsrc = block[block.index("def field("):block.index("def grade_snap(")]
    assert fsrc.count(loc["R_OLD1"]) == 1 and fsrc.count(loc["R_OLD2"]) == 1
    exec(compile(fsrc.replace("def field(", "def field_fixed(").replace(loc["R_OLD1"], loc["R_NEW1"]).replace(loc["R_OLD2"], loc["R_NEW2"]),
                 "R1_field_fixed", "exec"), NS)
    NS["field"] = NS["field_fixed"]
    cache = json.load(open(os.path.join(REPO, "closure_2026_11_06/MS3_moving_sun_light/rows_cache.json")))
    keyb = "action_search_2026_11_05/AC24_moving_sun_powered/parts/M234_transmit_uniform_coarse_t1000/snap_04.npz"
    s = dict(np.load(new)); bad = []; n = 0; worst = 0.0
    for uq in (0, 1):
        got = NS["grade_snap"](s, bool(uq)); ref = cache[f"{keyb}|{uq}|fixed|None"]
        for gi, ri in zip(got, ref):
            for k, v in ri.items():
                n += 1; e = abs(gi[k] - v) / max(abs(v), 1e-300)
                worst = max(worst, e)
                if e > 1e-12:
                    bad.append((uq, k, gi[k], v))
    check("KA1b", not bad, f"MS3's grader path on the new snapshot reproduces MS3 rows_cache.json ({n} values: q and q_B readouts, "
          f"12 cells, 7 gates) to 1e-12 rel: worst {worst:.1e}; mismatches {len(bad)}")
    # (c) this lane's field code (AC15 mode) with the same charge and the core cap reproduces the q-readout gates
    CELLS, conv_bad, n2, w2 = NS["CELLS"], [], 0, 0.0
    q, re, te, Mrun = s["q"], s["re"], s["te"], float(s["M"])
    tc = 0.5 * (te[1:] + te[:-1])
    dV = 2 * np.pi * ((re[1:] ** 3 - re[:-1] ** 3) / 3)[:, None] * (np.cos(te[:-1]) - np.cos(te[1:]))[None, :]
    ref = cache[f"{keyb}|0|fixed|None"]
    PL3 = {"Earth": (1.0, 8.7e-15), "Mars": (1.524, 1.4e-15), "Saturn": (9.58, 7.0e-15)}
    for c, rr in zip(CELLS, ref):
        scale = max((c["M"] / Mrun) ** 2, 1.0); m = (q - 1.0) * dV * scale
        rin = re[0]; Mcore = 4 * np.pi * c["M"] ** 2 * (rin ** 2 / 4 + rin ** 3 / 6)
        cv = Gn * c["rho"] * c["RA"]
        for pl, (d, line) in PL3.items():
            rp = d * AU / c["RA"]
            arl, atl, ars, ats = field_general(m, re, te, rp, tc, Mcore=Mcore, ac15=True)
            ar, at = arl.sum(0) + ars, atl.sum(0) + ats
            mag = np.hypot(ar, at) * cv
            for k, v in ((f"G1_{pl}", mag.max() / line), (f"G2_{pl}", (mag.max() - mag.min()) / line)):
                n2 += 1; e = abs(v - rr[k]) / max(abs(rr[k]), 1e-300); w2 = max(w2, e)
                if e > 1e-9:
                    conv_bad.append((k, v, rr[k]))
            if pl == "Saturn":
                v = np.hypot(arl[2], atl[2]).max() * cv / (rp * c["RA"]) / 5.2e-27
                n2 += 1; e = abs(v - rr["G3"]) / max(abs(rr["G3"]), 1e-300); w2 = max(w2, e)
                if e > 1e-9:
                    conv_bad.append(("G3", v, rr["G3"]))
    check("KA1c", not conv_bad, f"this lane's field code (AC15 mode) reproduces the q-readout G1 / G2 / G3 of all 12 cells ({n2} values) "
          f"to 1e-9 rel: worst {w2:.1e}; mismatches {len(conv_bad)}")


# ================================================================== KA2
def ka2(twin=""):
    out = {}; ok = True
    rungs = ("coarse", "medium") if twin == "T1" else LADDER   # D1: T1 also on medium, where line (c) applies
    for r in rungs:
        tag = tagof(SUPPLY["canonical"], "canonical", "static", r, twin)
        fs = snaps(tag)
        if len(fs) != 5:
            out[r] = "missing"; ok = False; continue
        s = np.load(fs[-1]); s0 = np.load(fs[0])
        g = grade_core_snap(fs[-1])
        fl = max(g["Mars"]["frac_l"])
        re = s["re"]; te = s["te"]; q = s["q"]
        rcv = 0.75 * (re[1:] ** 4 - re[:-1] ** 4) / (re[1:] ** 3 - re[:-1] ** 3)
        rcore = float(s["r_core"]); rin = re[0]
        sel = (rcv >= 2 * rin) & (rcv <= 0.8 * rcore)
        qhs = 0.5 * (1 / rcv[sel] - 1 / rcore)
        err = float(np.median(np.abs(q[sel] / qhs[:, None] - 1)))
        dm = abs(float(s["m_sum"]) / float(s0["m_sum"]) - 1)
        dm0 = abs(float(s["m_sum"]) / float(s["m_grid"]) - 1)
        ok_r = fl <= 1e-10 and dm0 <= 1e-10 and (err <= 2e-2 or r == "coarse")
        ok &= ok_r
        out[r] = dict(frac_l_max=fl, mass_change=dm0, mass_change_snap0=dm, profile_median_err=err, r_core_RA=rcore,
                      r_core_AU=rcore * units("canonical")["RA"] / AU, ok=ok_r)
        P(f"  KA2{(' ' + twin) if twin else ''} {r}: max_l>=1 |a_l|/|a_0| at Mars {fl:.2e} (1e-10); charge change {dm0:.2e} (1e-10); "
          f"median |q/q_hs - 1| {err:.2e} (2e-2 on medium/fine); r_c {rcore:.4f} R_A = {out[r]['r_core_AU']:.4f} AU")
    check("KA2" + (f"_{twin}" if twin else ""), ok, json.dumps(out))
    return out


# ================================================================== KA3
def ka3():
    res = {}; ok = True
    for foot in ("canonical", "alt"):
        un = units(foot); RA = un["RA"]
        rho0 = RHO0[foot] * MSUN / PC ** 3
        alpha = 4 * math.pi * GMS * rho0 / W ** 2                 # lambda = alpha T, kg/m^2 (G alpha = 4 pi G GM rho / u^2)
        Lw = W * 230e6 * 3.15576e7 / RA
        dln = 0.0125; NTk = 640
        nr = int(math.ceil(math.log(Lw / 2.0) / dln)); re = 2.0 * np.exp(dln * np.arange(nr + 1)); re[-1] = Lw
        te = np.linspace(0, math.pi, NTk + 1)
        m = np.zeros((nr, NTk))
        m[:, -1] = alpha * RA ** 2 * (re[1:] ** 2 - re[:-1] ** 2) / 2 / un["Mu"]   # line mass per shell, downstream axis cell
        s_sat = 9.58 * AU / RA
        arl, atl, _, _ = field_general(m, re, te, s_sat, TH)
        Qeff = float(np.hypot(arl[2], atl[2]).max() * Gn * un["Mu"] / RA ** 2 / (9.58 * AU))
        closed = 1.25 * math.sqrt(7 / 3) * Gn * alpha / (9.58 * AU)
        e = Qeff / closed - 1
        ok &= abs(e) <= 0.02
        res[foot] = dict(G_alpha=Gn * alpha, Qeff=Qeff, closed=closed, rel=e)
        P(f"  KA3 {foot}: G alpha {Gn * alpha:.4e} m/s^2; field code Q_eff at Saturn {Qeff:.4e} s^-2 vs (5/4) sqrt(7/3) G alpha / s "
          f"{closed:.4e} (MVS2 8.496e-33 / 9.769e-33): rel {e:+.2e}")
    check("KA3", ok, json.dumps(res))
    return res


# ================================================================== the ladder and the words
QKEYS = {"absorbed": ("Mars_absorbed", "Saturn_absorbed", "alpha2"), "counted": ("Mars_counted", "Saturn_counted", "alpha2")}


def ladder_word(stats_by_rung, conv_):
    """stats_by_rung: {rung: run_stats}; returns per-quantity brackets and the word."""
    det = {}; conv_ok = True; under = True; over = False
    for k in QKEYS[conv_]:
        X = [stats_by_rung[r][k][0] for r in LADDER]; Ss = max(stats_by_rung[r][k][1] for r in LADDER)
        D = abs(X[2] - X[1])
        L = max(0.0, min(X) - D - Ss); U = max(X) + D + Ss
        cv = D <= 0.3 * max(X[1], X[2]) or U < 1e-2
        conv_ok &= cv; under &= U < 1; over |= L > 1
        det[k] = dict(X=X, D=D, S=Ss, L=L, U=U, converged=cv)
    if not conv_ok:
        w = "NOT DECIDED (CONVERGENCE)"
    elif under:
        w = "UNDER THE LINE"
    elif over:
        w = "OVER THE LINE"
    else:
        w = "NOT DECIDED (CONVERGENCE)"
    return w, det


def grade():
    ka1(); k2 = ka2(); ka3()
    P("Twin T1 (stiffness x 1e3 in the solver's equation of state), KA2 configuration on coarse:")
    t1 = ka2("T1")
    RES["twin_T1_bites"] = not RES["checks"]["KA2_T1"]["ok"]
    P(f"  T1 bites (KA2 fails): {RES['twin_T1_bites']}")
    # power control P1
    base = run_stats(tagof(SUPPLY["canonical"], "canonical", "S", "coarse"))
    pw = run_stats(tagof(SUPPLY["canonical"], "canonical", "S", "coarse", wind=1e12))
    if base and pw:
        rise = pw["Mars_absorbed"][0] / max(base["Mars_absorbed"][0], 1e-300)
        check("P1", rise >= 1e4, f"wind x 1e12: absorbed Mars ratio {pw['Mars_absorbed'][0]:.3e} vs base {base['Mars_absorbed'][0]:.3e}: "
              f"rise {rise:.3e} (>= 1e4); alpha2 {pw['alpha2'][0]:.3e}; l>=2 {pw['Mars_l_ge2'][0]:.3e}; edge {pw['edge_RA']}")
        RES["P1"] = dict(base=base, power=pw)
    else:
        check("P1", False, "runs missing")
    kas_ok = all(RES["checks"][k]["ok"] for k in ("KA1a", "KA1b", "KA1c", "KA2", "KA3", "P1"))
    words = {}; table = {}
    for foot in ("canonical", "alt"):
        for reading in ("S", "N"):
            for kg in MASSES[foot]:
                st = {r: run_stats(tagof(kg, foot, reading, r), A.twin) for r in LADDER}
                key = f"{foot}|{reading}|{kg:.4g}"
                table[key] = st
                for conv_ in ("absorbed", "counted"):
                    if not kas_ok:
                        words[f"{key}|{conv_}"] = dict(word="NOT DECIDED (KNOWN ANSWER FAILED)"); continue
                    miss = [r for r in LADDER if st[r] is None]
                    if miss:
                        words[f"{key}|{conv_}"] = dict(word="NOT DECIDED (COMPUTE)", missing=miss,
                                                       reached={r: (st[r][QKEYS[conv_][0]] if st[r] else None) for r in LADDER}); continue
                    w, det = ladder_word(st, conv_)
                    words[f"{key}|{conv_}"] = dict(word=w, det=det, largest=max(det[k]["X"][2] for k in det),
                                                   largest_U=max(det[k]["U"] for k in det))
    RES["words"] = words; RES["table"] = table
    P("=" * 110)
    P(f"WORDS{' (twin ' + A.twin + ')' if A.twin else ''}: footing | reading | core mass kg | convention -> word; graded ratio on fine "
      f"(Mars, Saturn, alpha2) and bracket U")
    for k, v in words.items():
        if "det" in v:
            d = v["det"]
            P(f"  {k:42s} {v['word']:28s} " + "  ".join(f"{q_}: fine {d[q_]['X'][2]:.3e} U {d[q_]['U']:.3e}{'' if d[q_]['converged'] else ' (not conv.)'}"
                                                         for q_ in d))
        else:
            P(f"  {k:42s} {v['word']} {v.get('missing', '')}")
    P("=" * 110)
    P("Per-run detail (five-snapshot means; spread in brackets): absorbed Mars / Saturn, counted Mars, alpha2, l>=2 Mars, drag Mars, "
      "Mars real geometry, Saturn Q_eff / Park, edge radius (R_A), charge kg")
    for key, st in table.items():
        for r in LADDER:
            x = st[r]
            if x is None:
                P(f"  {key:30s} {r:7s} missing"); continue
            P(f"  {key:30s} {r:7s} abs {x['Mars_absorbed'][0]:.3e} ({x['Mars_absorbed'][1]:.1e}) / {x['Saturn_absorbed'][0]:.3e}; "
              f"cnt {x['Mars_counted'][0]:.3e}; a2 {x['alpha2'][0]:.3e} ({x['alpha2'][1]:.1e}); l>=2 {x['Mars_l_ge2'][0]:.3e}; "
              f"drag {x['Mars_drag'][0]:.3e}; geo {x['Mars_absorbed_geo'][0]:.3e}; Qeff/Park {x['Saturn_Qeff_over_park'][0]:.3e}; "
              f"edge {x['edge_RA'][0]:.4f}-{x['edge_RA'][1]:.4f}; m {x['m_sum_kg'][-1]:.4e} (t6 {x['m_sum_kg'][0]:.4e}); "
              f"clipped {x['clipped_charge_frac_max']:.1e}")


if A.mode == "ka1":
    ka1()
elif A.mode == "ka2":
    ka2(); ka2("T1") if snaps(tagof(SUPPLY["canonical"], "canonical", "static", "coarse", "T1")) else None
elif A.mode == "ka3":
    ka3()
else:
    grade()
RES["rss_MB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024 if sys.platform == "darwin" else 1024)
P(f"RSS {RES['rss_MB']:.0f} MB.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
sfx = f"_{A.twin}" if A.twin else ""
json.dump(RES, open(os.path.join(HERE, f"msc1_{A.mode}{sfx}.json"), "w"), indent=1, default=lambda o: None if o is None else float(o))
open(os.path.join(HERE, f"msc1_{A.mode}{sfx}.out"), "w").write("\n".join(OUT) + "\n")
