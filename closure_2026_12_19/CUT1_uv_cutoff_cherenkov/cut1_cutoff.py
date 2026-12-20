#!/usr/bin/env python3
"""CUT1: does the record's own UV scale (LVUV1's z = 3 Horava operators at Lambda_HL) switch off the gravitational
Cherenkov loss that CHER1 found closes CONE1's subluminal window?

Charter FROZEN_CRITERIA.md, addenda ADDENDUM_A1.md, ADDENDUM_A2.md. Machinery executed unedited:
  - CHER1's committed cher1_cherenkov.py (vertex j, strength routine, slowed-tensor reference), not its main();
  - LVUV1's committed lvuv1_uv.py up to the start of its grid (UV operators, mats_uv, modes_uv; C5 underneath).
Names are rebound, not edited (ADDENDUM_A2): CHER1's null_vectors uses LVUV1's sign-preserving congruence; CHER1's modes
are LVUV1's modes_uv. Information only; frozen v3s kappa = 1/2 FITTED; footings computed separately, never pooled.

  OMP_NUM_THREADS=1 nice -n 10 python3 -B cut1_cutoff.py [--mutate M1|M2|M3]
"""
import io, json, math, os, sys, time, contextlib
import multiprocessing as mpr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CH = os.path.join(ROOT, "closure_2026_12_19", "CHER1_gravitational_cherenkov_window", "cher1_cherenkov.py")
LV = os.path.join(ROOT, "closure_2026_12_19", "LVUV1_lorentz_violating_uv", "lvuv1_uv.py")
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
TAG = f"_MUTATE_{MUT}" if MUT else ""
OUTF = os.path.join(HERE, f"cut1_cutoff{TAG}.out")
JSONF = os.path.join(HERE, f"cut1_results{TAG}.json")

# ------------------------------------------------------------------ load CHER1 (no main) then LVUV1 (to its grid)
_argv = sys.argv
sys.argv = [CH]
gc = {"__name__": "cher1lib", "__file__": CH}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(open(CH).read(), CH, "exec"), gc)
_src = open(LV).read()
_src = _src[:_src.index("def point(task):")]
sys.argv = [LV] + (["--mutate", "M2"] if MUT == "M1" else [])     # CUT1 M1 = LVUV1's own M2 (no P-sector z = 3 term)
gl = {"__name__": "lvuv1lib", "__file__": LV}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(_src, LV, "exec"), gl)
sys.argv = _argv
mp, sp = gl["mp"], gl["sp"]
assert mp.mp.dps == 700

if MUT == "M2":                     # flip the sign of the lapse operator +(1/4L^4)(Delta d_i n)^2 (LVUV1's tachyonic sign)
    F, lap, d, Lam = gl["F"], gl["lap"], gl["d"], gl["Lam"]
    lapse = sp.expand(sum(lap(d(F["n"], i)) ** 2 for i in range(3)) / 4 / Lam ** 4)
    dML = gl["quad_matrix"](lapse, [F[nm] for nm in gl["NAMES"]], (gl["t_"], gl["z_"]), {})
    gl["dM_f"] = sp.lambdify([gl["k"], Lam, gl["gL_s"], gl["gF_s"]], gl["dM"] - 2 * dML, "mpmath")

def null_vectors_scaled(Ms, r):
    """CHER1's null_vectors with LVUV1's diagonal congruence D A D (D > 0): null v' of DAD gives v = D v' (ADDENDUM_A2)."""
    A = Ms[0] + r * Ms[1] + r * r * Ms[2]
    n = A.rows
    # row scale from the size of the pencil's terms, not of A (A cancels at the root; ADDENDUM_A2)
    sc = [1 / mp.sqrt(max(max(abs(Ms[0][i, j]) + abs(r * Ms[1][i, j]) + abs(r * r * Ms[2][i, j]) for j in range(n)),
                          mp.mpf(10) ** -650)) for i in range(n)]
    As = mp.matrix([[sc[i] * A[i, j] * sc[j] for j in range(n)] for i in range(n)])
    U, Sv, V = mp.svd_c(As)
    Vh = V.transpose_conj()
    out = []
    for i in range(n):
        if Sv[i] < mp.mpf(10) ** -200 * Sv[0]:
            v = mp.matrix([sc[a] * Vh[a, i] for a in range(n)])
            out.append(v / mp.norm(v))
    return out
gc["null_vectors"] = null_vectors_scaled

bg, a0L, strength, ref_R, VT2 = gc["bg"], gc["a0L"], gc["strength"], gc["ref_R"], gc["VT2"]
modes_uv, summarize, EV_TO_L = gl["modes_uv"], gl["summarize"], gl["EV_TO_L"]
LAM_LO_EV, LAM_HI_EV = gl["LAM_LO_EV"], gl["LAM_HI_EV"]
HBARC_GEVM = mp.mpf("1.97327e-16")
MPL = mp.mpf("1.2209e19")
GNAT = 1 / MPL ** 2
PC = gc["PC"]
PATHS = {"10 kpc": mp.mpf(1e4) * PC, "100 Mpc": mp.mpf(1e8) * PC}
PEV = {"1e19 eV": mp.mpf("1e19"), "1e20 eV": mp.mpf("1e20")}
MP_EV = mp.mpf("938.272e6")
def vp_of(pev):
    gam = pev / MP_EV
    return 1 - 1 / (2 * gam ** 2)
VP_BIS = vp_of(PEV["1e19 eV"])                                     # bisection uses the slower particle (A2)
SMUL = mp.mpf("1e6") if MUT == "M3" else mp.mpf(1)

FOOTS = ["canonical", "alt"]
ETAS = [mp.mpf("1.25"), mp.mpf(1) + mp.mpf("1e-6"), mp.mpf(2), mp.mpf(4)]
GLx = [(1 - mp.sqrt(mp.mpf(3) / 5)) / 2, mp.mpf(1) / 2, (1 + mp.sqrt(mp.mpf(3) / 5)) / 2]   # CHER1's cos(theta) nodes
GLw = [mp.mpf(5) / 18, mp.mpf(8) / 18, mp.mpf(5) / 18]
LAMS_EV = [LAM_LO_EV, mp.mpf(1), mp.mpf("1e3"), mp.mpf("1e6"), mp.mpf("1e9"), mp.mpf("1e11"), mp.mpf("1e12"),
           mp.mpf("1e13"), LAM_HI_EV]
KR = [mp.mpf(x) for x in ("1e-3", "1e-2", "0.1", "0.3", "1", "3", "10", "1e2", "1e3", "1e4", "1e5", "1e6")]
YSAT = mp.mpf("1e8")
if MUT in ("M1", "M2"):                                             # reduced mutation grid (ADDENDUM_A2)
    ETAS = [mp.mpf("1.25")]; GLx = [mp.mpf(1) / 2]; GLw = [mp.mpf(1)]

lines, checks, res = [], [], {"mutate": MUT}
def log(s):
    print(s, flush=True); lines.append(s)
def check(cid, ok, val, thr):
    checks.append({"id": cid, "pass": bool(ok), "value": str(val), "threshold": thr})
    log(f"{cid} {'PASS' if ok else 'FAIL'}  {val}  [{thr}]")

# ------------------------------------------------------------------ one k
def solve(par, foot, kk, lamv, with_S):
    try:
        mo = modes_uv(par, kk, lamv)
    except mp.libmp.libhyper.NoConvergence:
        kk = kk * (1 + mp.mpf("1e-6")); mo = modes_uv(par, kk, lamv)
    if mo.get("failed"):
        return {"k": kk, "failed": True, "modes": [], "healthy": False}
    sm = summarize(mo, kk)
    healthy = not (sm["n_ghost"] or sm["n_unstable"] or sm["zero_roots"] or sm["n_modes"] < 5)
    seen, out = [], []
    Rref = ref_R(kk, VT2, foot=foot)[0] if with_S else None
    for rr in mo["roots"]:
        r = rr["w"]
        if abs(mp.im(r)) > mp.mpf(10) ** -20 * abs(r) or mp.re(r) <= 0:
            continue
        if any(abs(r - q) <= mp.mpf(10) ** -12 * abs(q) for q in seen):
            continue
        seen.append(r)
        v = mp.re(r) / kk
        S, n = None, None
        if with_S:
            if v < VP_BIS:
                R, n = strength(mo["Ms"], mp.re(r), kk, v)
                S = VT2 * (1 - VT2) ** 2 * R / Rref * SMUL
            else:
                S, n = mp.mpf(0), 0
        out.append({"v": v, "S": S, "n": n})
    out.sort(key=lambda m: m["v"])
    return {"k": kk, "modes": out, "healthy": healthy, "failed": False}

def n_em(pt, vp):
    return sum(1 for m in pt["modes"] if m["v"] < vp)

# ------------------------------------------------------------------ one combo (footing, eta, cos theta, Lambda)
def combo(task):
    foot, etaf, ct, lam_ev = task
    lamv = lam_ev * EV_TO_L
    pmax = PEV["1e20 eV"] * EV_TO_L
    par = bg(a0L(foot), y=YSAT, beta_v=mp.mpf("1e-3"), etaf=etaf, gFf=1, mu=0, theta=mp.acos(ct))
    ks = [lamv * q for q in KR if lamv * q <= pmax]
    for pev in PEV.values():
        pk = pev * EV_TO_L
        if lamv * KR[0] < pk < lamv * KR[-1] and all(abs(pk / q - 1) > 1e-9 for q in ks):
            ks.append(pk)
    ks.sort()
    pts = [solve(par, foot, kk, lamv, True) for kk in ks]
    nb = 0
    edges = []
    for a, b in zip(list(pts), list(pts[1:])):
        na, nb_ = n_em(a, VP_BIS), n_em(b, VP_BIS)
        if na == nb_:
            continue
        lo, hi = a["k"], b["k"]
        while hi / lo - 1 > mp.mpf("1e-3"):
            mid = mp.sqrt(lo * hi)
            pm = solve(par, foot, mid, lamv, False); nb += 1
            if n_em(pm, VP_BIS) == na: lo = mid
            else: hi = mid
        A, B = solve(par, foot, lo, lamv, True), solve(par, foot, hi, lamv, True)
        edges.append({"k_lo_over_Lam": mp.nstr(lo / lamv, 8), "k_hi_over_Lam": mp.nstr(hi / lamv, 8),
                      "n_em_lo": na, "n_em_hi": nb_})
        pts += [A, B]
    pts.sort(key=lambda q: q["k"])
    ser = []
    for q in pts:
        ser.append({"k_over_Lam": mp.nstr(q["k"] / lamv, 12), "kL": mp.nstr(q["k"], 12), "healthy": q["healthy"],
                    "failed": q["failed"],
                    "modes": [{"v": mp.nstr(m["v"], 30), "S": mp.nstr(m["S"], 15) if m["S"] is not None else None,
                               "n": m["n"]} for m in q["modes"]]})
    return {"foot": foot, "etaf": mp.nstr(etaf, 10), "ct": mp.nstr(ct, 12), "lam_ev": mp.nstr(lam_ev, 6),
            "points": ser, "edges": edges, "n_bisect": nb}

# ------------------------------------------------------------------ loss from one combo
def loss_I(cmb, pev):
    """I = int S_tot k dk (GeV^2) over emitted modes up to k = p; trapezoid in ln k of S_tot k^2. Rule 7 status."""
    vp, pk = vp_of(pev), pev * EV_TO_L
    xs, ys = [], []
    top_emitting = False
    for q in cmb["points"]:
        kL = mp.mpf(q["kL"])
        if kL > pk * (1 + mp.mpf("1e-9")):
            continue
        kG = kL / EV_TO_L * mp.mpf("1e-9")
        st = sum(mp.mpf(m["S"]) for m in q["modes"] if mp.mpf(m["v"]) < vp and m["S"] is not None)
        xs.append(mp.log(kG)); ys.append(st * kG ** 2)
    I = sum((xs[i + 1] - xs[i]) * (ys[i] + ys[i + 1]) / 2 for i in range(len(xs) - 1))
    last = [q for q in cmb["points"] if mp.mpf(q["kL"]) <= pk * (1 + mp.mpf("1e-9"))][-1]
    reached_p = abs(mp.mpf(last["kL"]) / pk - 1) < 1e-6
    if ys and ys[-1] > 0 and not reached_p:
        top_emitting = True
    return I, ("UNRESOLVED" if top_emitting else "ok")

def D_of(I, pev):
    if I <= 0:
        return mp.inf
    pG = pev * mp.mpf("1e-9")
    return HBARC_GEVM / (GNAT * pG * I)

def run_lams(pool, lams):
    tasks = [(f, e, c, L) for L in lams for f in FOOTS for e in ETAS for c in GLx]
    out = []
    for i, r in enumerate(pool.imap_unordered(combo, tasks, chunksize=1)):
        out.append(r)
        if (i + 1) % 12 == 0:
            log(f"    {i + 1}/{len(tasks)} combos  {time.time() - T0:.0f} s")
    return out

def survival(cmbs, lam_ev):
    """per footing, eta, p, path: angle-averaged I (GL weights), D; survive iff D > path. Returns (all_ok, table, flags)."""
    key = mp.nstr(lam_ev, 6)
    tab, ok, unres, unhealthy = {}, True, False, False
    for foot in FOOTS:
        for e in ETAS:
            cs = {q["ct"]: q for q in cmbs if q["lam_ev"] == key and q["foot"] == foot and q["etaf"] == mp.nstr(e, 10)}
            for pn, pev in PEV.items():
                Ibar, st = mp.mpf(0), "ok"
                for w_, c in zip(GLw, GLx):
                    q = cs[mp.nstr(c, 12)]
                    I, s_ = loss_I(q, pev)
                    Ibar += w_ * I
                    if s_ != "ok": st = s_
                    if not all(pt["healthy"] for pt in q["points"]): unhealthy = True
                D = D_of(Ibar, pev)
                for path, L in PATHS.items():
                    sv = D > L
                    tab[f"{foot}|eta={mp.nstr(e, 8)}|{pn}|{path}"] = {"D_m": mp.nstr(D, 5), "survive": bool(sv), "status": st}
                    ok &= sv
                if st != "ok": unres = True
    return ok and not unres and not unhealthy, tab, {"unresolved": unres, "unhealthy": unhealthy}

T0 = time.time()
def main():
    log(f"CUT1  mutate={MUT}  beta=1e-3  gamma_F=gamma_L  mu_K=0  L*=24 pc  y={mp.nstr(YSAT, 3)} (saturated self-field)  dps {mp.mp.dps}")
    log(f"  Lambda_HL range (LVUV1 addendum A1): [{mp.nstr(LAM_LO_EV, 4)}, {mp.nstr(LAM_HI_EV, 4)}] eV; "
        f"v_p(1e19 eV) = 1 - {mp.nstr(1 - VP_BIS, 4)}")
    # control K0 (ADDENDUM_A2): no UV block, CHER1's saturated strength S_inf = (8/3)(a0 L*/c^2)^2 must come back
    k0 = {}
    for foot in FOOTS:
        par0 = lambda c_: bg(a0L(foot), y=YSAT, beta_v=mp.mpf("1e-3"), etaf=mp.mpf("1.25"), gFf=1, mu=0, theta=mp.acos(c_))
        Sb = mp.mpf(0)
        for w_, c_ in zip([mp.mpf(5) / 18, mp.mpf(8) / 18, mp.mpf(5) / 18],
                          [(1 - mp.sqrt(mp.mpf(3) / 5)) / 2, mp.mpf(1) / 2, (1 + mp.sqrt(mp.mpf(3) / 5)) / 2]):
            pt = solve(par0(c_), foot, mp.mpf(10) ** 24, None, True)
            Sb += w_ * sum(m["S"] for m in pt["modes"] if m["v"] < VP_BIS) / SMUL
        k0[foot] = Sb / a0L(foot) ** 2
    k0_dev = max(abs(v / (mp.mpf(8) / 3) - 1) for v in k0.values())
    res["K0"] = {f: mp.nstr(v, 12) for f, v in k0.items()}
    check("K0", k0_dev < mp.mpf("1e-6"), f"S_inf/(a0L)^2 {res['K0']} (rel dev from 8/3 {mp.nstr(k0_dev, 3)})",
          "control: CHER1's S_inf reproduced without the UV block to 1e-6")
    with mpr.get_context("fork").Pool(6) as pool:
        if MUT == "M3":                     # reuse the normal run's solves; S x 1e6 (ADDENDUM_A2)
            cmbs = json.load(open(os.path.join(HERE, "cut1_results.json")))["combos"]
            for q in cmbs:
                for pt in q["points"]:
                    for m in pt["modes"]:
                        if m["S"] is not None:
                            m["S"] = mp.nstr(mp.mpf(m["S"]) * SMUL, 15)
        else:
            cmbs = run_lams(pool, LAMS_EV)
        res["grid_combos"] = len(cmbs)
        surv = {}
        for L in LAMS_EV:
            ok, tab, fl = survival(cmbs, L)
            surv[mp.nstr(L, 6)] = {"all_survive": ok, **fl, "table": tab}
            Dmin = min(mp.mpf(v["D_m"]) for v in tab.values())
            log(f"  Lambda {mp.nstr(L, 4)} eV: survive all {ok}; min D {mp.nstr(Dmin, 4)} m; unresolved {fl['unresolved']}; "
                f"unhealthy {fl['unhealthy']}")
        # upper-edge bisection to 0.1 dex (normal and M3 only)
        edge = None
        oks = [mp.nstr(L, 6) for L in LAMS_EV if surv[mp.nstr(L, 6)]["all_survive"]]
        if oks and MUT not in ("M1", "M2"):
            idx = max(i for i, L in enumerate(LAMS_EV) if surv[mp.nstr(L, 6)]["all_survive"])
            if idx + 1 < len(LAMS_EV):
                lo, hi = LAMS_EV[idx], LAMS_EV[idx + 1]
                while mp.log10(hi / lo) > mp.mpf("0.1"):
                    mid = mp.sqrt(lo * hi)
                    cm = run_lams(pool, [mid]); cmbs += cm
                    okm, tabm, flm = survival(cm, mid)
                    surv[mp.nstr(mid, 6)] = {"all_survive": okm, **flm, "table": tabm}
                    log(f"  bisect Lambda {mp.nstr(mid, 5)} eV: survive all {okm}")
                    if okm: lo = mid
                    else: hi = mid
                edge = (lo, hi)
            else:
                edge = (LAMS_EV[idx], None)
    res["survival"] = surv
    res["combos"] = cmbs

    # ---------------- information only (ADDENDUM_A2): dense integral over the emission band vs the graded trapezoid
    if MUT is None:
        dens = {}
        for foot in FOOTS:
            q = [c_ for c_ in cmbs if c_["foot"] == foot and c_["etaf"] == mp.nstr(mp.mpf("1.25"), 10)
                 and c_["ct"] == mp.nstr(mp.mpf(1) / 2, 12) and c_["lam_ev"] == mp.nstr(mp.mpf(1), 6)][0]
            lamv = EV_TO_L
            par = bg(a0L(foot), y=YSAT, beta_v=mp.mpf("1e-3"), etaf=mp.mpf("1.25"), gFf=1, mu=0, theta=mp.acos(mp.mpf(1) / 2))
            ed = [mp.mpf(e_["k_lo_over_Lam"]) for e_ in q["edges"]]
            klo, khi = min(ed) / 2, max(ed)
            xs = [klo * (khi / klo) ** (mp.mpf(i) / 40) for i in range(41)]
            ys = []
            for kr in xs:
                pt = solve(par, foot, kr * lamv, lamv, True)
                kG = kr * mp.mpf("1e-9")
                ys.append(sum(m["S"] for m in pt["modes"] if m["v"] < VP_BIS) * kG ** 2)
            Id = sum((mp.log(xs[i + 1] / xs[i])) * (ys[i] + ys[i + 1]) / 2 for i in range(40))
            Ig, _ = loss_I(q, PEV["1e19 eV"])
            dens[foot] = {"I_dense_41pt": mp.nstr(Id, 6), "I_graded": mp.nstr(Ig, 6), "graded/dense": mp.nstr(Ig / Id, 6)}
        res["info_dense_band_Lambda_1eV"] = dens
        log(f"  info: dense 41-point band integral vs graded trapezoid at Lambda = 1 eV (eta 1.25, ct 0.5): {dens}")

    # ---------------- K1 crossover of the modes slow below Lambda
    k1_rows, k1_ok = [], True
    for q in cmbs:
        lamv = mp.mpf(q["lam_ev"]) * EV_TO_L
        below = [p for p in q["points"] if mp.mpf(p["k_over_Lam"]) <= mp.mpf("0.1") + mp.mpf("1e-9")]
        nslow = max((sum(1 for m in p["modes"] if mp.mpf(m["v"]) < VP_BIS) for p in below), default=0)
        above = [p for p in q["points"] if mp.mpf(p["k_over_Lam"]) >= 10]
        nslow_top = min((sum(1 for m in p["modes"] if mp.mpf(m["v"]) < VP_BIS) for p in above), default=None)
        crosses = nslow_top == 0
        k1_ok &= crosses
        k1_rows.append((q["foot"], q["etaf"], q["ct"], q["lam_ev"], nslow, nslow_top, q["edges"]))
    v2 = mp.mpf("0.8")
    toy = (VP_BIS ** 2 - v2) ** mp.mpf("0.25")
    ex = [r for r in k1_rows if r[1] == mp.nstr(mp.mpf("1.25"), 10)][:2]
    log(f"  K1 toy k_x/Lambda for v^2 = 0.8: {mp.nstr(toy, 6)}; examples (foot, eta, ct, Lambda, n_slow below, n_slow k>=10 Lambda, edges): {ex}")
    check("K1", k1_ok, f"every combo: no slow mode at k >= 10 Lambda ({len(k1_rows)} combos)",
          "every mode slow below Lambda crosses above v_p (k_x exists) at every grid Lambda")
    res["K1"] = {"toy_kx_over_Lam": mp.nstr(toy, 8), "rows": [list(map(str, r[:6])) + [r[6]] for r in k1_rows]}

    # ---------------- K2 the heavy mode (slowest mode at k >= Lambda)
    k2 = {}
    reopen = False
    for q in cmbs:
        if q["etaf"] != mp.nstr(mp.mpf("1.25"), 10) or q["ct"] != mp.nstr(GLx[len(GLx) // 2], 12) or q["foot"] != "canonical":
            continue
        rows = []
        for p in q["points"]:
            kr = mp.mpf(p["k_over_Lam"])
            if kr < 1 - mp.mpf("1e-9") or not p["modes"]:
                continue
            m = p["modes"][0]
            em = mp.mpf(m["v"]) < VP_BIS
            rows.append({"k_over_Lam": mp.nstr(kr, 6), "v": mp.nstr(mp.mpf(m["v"]), 8), "S": m["S"], "emitted": bool(em)})
            if em and m["S"] is not None and mp.mpf(m["S"]) > 0 and kr >= 10:
                reopen = True
        k2[q["lam_ev"]] = rows
    res["K2_heavy_mode_canonical_eta1.25_ct0.5"] = k2
    first = k2[sorted(k2, key=lambda s: mp.mpf(s))[0]]
    log(f"  K2 heavy (slowest) mode, canonical, eta = 1.25, ct = 0.5, Lambda = lab end: {first}")
    log(f"  K2 reopens the channel at k >= 10 Lambda: {reopen}")

    # ---------------- K3 survival
    k3_ok = bool(edge) and not (MUT in ("M1", "M2"))
    if MUT in ("M1", "M2"):
        k3_ok = any(v["all_survive"] for v in surv.values())
    rng = None
    if edge:
        rng = [mp.nstr(LAMS_EV[0], 4), mp.nstr(edge[0], 4)] if edge[1] is not None else [mp.nstr(LAMS_EV[0], 4), "upper end"]
        surv_list = sorted((mp.mpf(k_) for k_, v in surv.items() if v["all_survive"]))
        rng = [mp.nstr(surv_list[0], 4), mp.nstr(edge[0], 4), mp.nstr(edge[1], 4) if edge[1] is not None else None]
    res["K3_range_eV"] = rng
    check("K3", k3_ok, f"surviving Lambda_HL [lowest, edge_lo, edge_hi] = {rng}",
          "some Lambda_HL in LVUV1's range survives 1e19/1e20 eV x 10 kpc/100 Mpc on both footings, all eta, "
          "no UNRESOLVED mode, no failed health point; edge bisected to 0.1 dex")

    # ---------------- K4 static bound and other bounds
    if rng:
        lam_min = mp.mpf(rng[0])
        AU = mp.mpf("1.495978707e11")
        lam_m = HBARC_GEVM * mp.mpf("1e9") / lam_min           # m
        stat = {r_: (lam_m / R_) ** 2 for r_, R_ in (("1 AU", AU), ("24 pc", 24 * PC), ("1 kpc", 1e3 * PC))}
        k4_ok = max(stat.values()) < mp.mpf("1e-20")
        res["K4_static_(r Lambda)^-2"] = {k_: mp.nstr(v, 4) for k_, v in stat.items()}
        res["K4_other_bounds"] = [
            "GW dispersion and speed (GW170817; LIGO-Virgo-KAGRA modified-dispersion tests): probe hbar omega ~ 1e-13 eV "
            "<< Lambda_lo; correction ~ (E/Lambda)^4 < 1e-40. UNREAD in full here.",
            "Ultra-high-energy photon and neutrino vacuum-Cherenkov / threshold tests: apply to matter-sector Lorentz "
            "violation, already inside LVUV1's |dc| < 1e-23 upper end. UNREAD in full here."]
        check("K4", k4_ok, f"static (r Lambda_min)^-2: {res['K4_static_(r Lambda)^-2']}", "< 1e-20 at 1 AU, 24 pc, 1 kpc")
    else:
        check("K4", False, "no surviving range", "needs a K3 range")

    # ---------------- K5 strong coupling restated (C5 H8 formulas)
    import math as m_
    c = 299792458.0; G = 6.6743e-11; hb = 1.054571817e-34; eV = 1.602176634e-19
    Mp = m_.sqrt(hb * c ** 5 / G) / eV
    Kn = 4 * m_.pi / Mp ** 2
    k5 = {}
    for foot, a0 in (("canonical", 9.360324825027975e-11), ("alt", 1.1312035414413022e-10)):
        a0n = a0 * (hb / eV) / c
        for bt in (1e-3, 1.0):
            H = m_.sqrt(64 * m_.pi * a0n ** 2 / (3 * (2 + 3 * bt)))
            Ln = 24 * 3.0856775814913673e16 / 1.97327e-7
            al = Kn * Ln ** 2 / 2; B = Kn * (2 + 3 * bt)
            pB = Kn ** 4 / (9 * a0n ** 2 * m_.sqrt(B) * al ** 2.5)
            pe = Kn ** 2 / (3 * a0n * al ** 1.5)
            k5[f"{foot}|beta={bt}"] = {"p_B/H": pB / H, "p_eta/H": pe / H}
    k5_ok = all(v["p_B/H"] < 1 and v["p_eta/H"] < 1 for v in k5.values())
    res["K5"] = k5
    check("K5", k5_ok, f"max p_sc/H {max(max(v.values()) for v in k5.values()):.3e}", "< 1: strong coupling gives no cutoff (information)")

    # ---------------- word
    K = {c_["id"]: c_["pass"] for c_ in checks}
    if MUT:
        word = "MUTATION RUN"
    elif K["K1"] and K["K3"] and K["K4"]:
        word = "CUT1-UV-SCALE-SAVES-WINDOW"
    elif not any(v["all_survive"] for v in surv.values()) and not any(v["unresolved"] for v in surv.values()):
        word = "CUT1-CHANNEL-STAYS-OPEN"
    elif all(v["unresolved"] for v in surv.values()):
        word = "NOT EVALUABLE"
    else:
        word = "CUT1-CHANNEL-STAYS-OPEN"
    res["checks"], res["word"] = checks, word
    log(f"CUT1 checks {sum(c_['pass'] for c_ in checks)}/{len(checks)}   WORD: {word}   ({time.time() - T0:.0f} s)")
    open(OUTF, "w").write("\n".join(lines) + "\n")
    with open(JSONF, "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    # mutations: exit 1 when the mutation bites (its registered check fails), 0 when it does not
    if MUT == "M1":
        log(f"M1 bites (K3 fails at every Lambda): {not K['K3']}")
        open(OUTF, "w").write("\n".join(lines) + "\n")
        sys.exit(1 if not K["K3"] else 0)
    if MUT == "M2":
        bad = all(v["unhealthy"] for v in surv.values())
        log(f"M2 bites (every Lambda flagged unhealthy): {bad}")
        open(OUTF, "w").write("\n".join(lines) + "\n")
        sys.exit(1 if bad else 0)
    if MUT == "M3":
        try:
            n_edge = json.load(open(os.path.join(HERE, "cut1_results.json")))["K3_range_eV"]
            shift = mp.log10(mp.mpf(n_edge[1]) / mp.mpf(rng[1]))
            bite = abs(shift - 3) <= mp.mpf("0.2")
        except Exception as ex:
            shift, bite = f"n/a ({ex})", False
        log(f"M3 edge shift (dex, normal/M3 lower bracket): {shift}; bites (3 +- 0.2): {bite}")
        open(OUTF, "w").write("\n".join(lines) + "\n")
        sys.exit(1 if bite else 0)

if __name__ == "__main__":
    main()
