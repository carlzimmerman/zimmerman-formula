#!/usr/bin/env python3
"""SPC1: is CONE1's mildly superluminal causal branch (eta < gamma_L) open? S1 health, S2 causality, S3 Cherenkov
closure, S5 PFT1 bounds (driver), S6 eta window. S4 (the z = 3 heavy mode) is spc1_heavy.py.

Charter FROZEN_CRITERIA.md, addenda CHARTER_ADDENDUM_A1.md, _A2.md and _A3.md (precision ladder from C5's dps 120;
CHER1's null_vectors rebound to CUT1's term-magnitude congruence routine; every strength validated at dps 300; control C0). C5 loaded as CONE1/CHER1 do (outputs to devnull); CHER1's
committed cher1_cherenkov.py executed without main() for strength / ref_R / VT2; nothing committed is edited.
Information only; frozen v3s kappa = 1/2 FITTED; footings computed separately, never pooled.

  OMP_NUM_THREADS=1 nice -n 10 python3 -B spc1_branch.py [--mutate M1|M2|M3]
"""
import io, json, os, subprocess, sys, time, contextlib
import multiprocessing as mpr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CH = os.path.join(ROOT, "closure_2026_12_19", "CHER1_gravitational_cherenkov_window", "cher1_cherenkov.py")
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
TAG = f"_MUTATE_{MUT}" if MUT else ""
OUTF = os.path.join(HERE, f"spc1_branch{TAG}.out")
JSONF = os.path.join(HERE, f"spc1_results{TAG}.json")

_argv = sys.argv
sys.argv = [CH]
gc = {"__name__": "cher1lib", "__file__": CH}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(open(CH).read(), CH, "exec"), gc)      # loads C5 (cut at H4, outputs to devnull) inside CHER1
sys.argv = _argv
mp, bg, modes, PC = gc["mp"], gc["bg"], gc["modes"], gc["PC"]
summarize = gc["g"]["summarize"]
strength, ref_R, VT2, a0L, FOOT, LPC = gc["strength"], gc["ref_R"], gc["VT2"], gc["a0L"], gc["FOOT"], gc["LPC"]
assert mp.mp.dps == 120                                   # C5's own precision (A2 repair 1)

def null_vectors_scaled(Ms, r):
    """CUT1's committed null_vectors_scaled (cut1_cutoff.py, ADDENDUM_A2 there): diagonal congruence by the size of the
    pencil's terms, null v' of D A D gives v = D v'. Constants tied to the working precision (SPC1 A2 repair 2):
    floor 10^-(dps - 50), null threshold 10^-floor(2 dps/7); at dps 700 these are CUT1's 1e-650 and 1e-200."""
    A = Ms[0] + r * Ms[1] + r * r * Ms[2]
    n = A.rows
    floor = mp.mpf(10) ** -(mp.mp.dps - 50)
    sc = [1 / mp.sqrt(max(max(abs(Ms[0][i, j]) + abs(r * Ms[1][i, j]) + abs(r * r * Ms[2][i, j]) for j in range(n)),
                          floor)) for i in range(n)]
    As = mp.matrix([[sc[i] * A[i, j] * sc[j] for j in range(n)] for i in range(n)])
    U, Sv, V = mp.svd_c(As)
    Vh = V.transpose_conj()
    out = []
    for i in range(n):
        if Sv[i] < mp.mpf(10) ** -((2 * mp.mp.dps) // 7) * Sv[0]:
            v = mp.matrix([sc[a] * Vh[a, i] for a in range(n)])
            out.append(v / mp.norm(v))
    return out
gc["null_vectors"] = null_vectors_scaled                  # used by CHER1's strength and ref_R (A2 repair 2)

HBARC_EVM = mp.mpf("1.97327e-7")
HBARC_GEVM = mp.mpf("1.97327e-16")
MPL = mp.mpf("1.2209e19")
GNAT = 1 / MPL ** 2
LSTAR_M = LPC * PC
MP_EV = mp.mpf("938.272e6")
EN = {"1e19 eV": mp.mpf("1e19"), "1e20 eV": mp.mpf("1e20")}
def vp(E): return 1 - MP_EV ** 2 / (2 * E ** 2)
def kL(E): return E / HBARC_EVM * LSTAR_M
VP_HI = vp(EN["1e20 eV"])
PATHS = {"10 kpc": mp.mpf(1e4) * PC, "100 Mpc": mp.mpf(1e8) * PC}
FOOTS = ["canonical", "alt"]

BETA = mp.mpf("1e-3")
ETA_C = mp.mpf("0.99")
ETAS_SCAN = [1 - mp.mpf("1e-12"), 1 - mp.mpf("1e-6"), 1 - mp.mpf("1e-3"), mp.mpf("0.99"), mp.mpf("0.9"), mp.mpf("0.8"),
             mp.mpf("0.5"), mp.mpf("0.25"), mp.mpf("0.1")]
U_FULL = [mp.mpf(i) / 10 for i in range(10)] + [mp.mpf("0.999")]
U_RED = [mp.mpf(0), mp.mpf("0.5"), mp.mpf("0.999")]
def ys_of(us): return [u / (1 - u) for u in us] + [mp.mpf("1e8")]
TH_FULL = [mp.pi / 2 * j / 6 for j in range(7)]
TH_RED = [mp.mpf(0), mp.pi / 4, mp.pi / 2]
KS = sorted([mp.mpf("2.4e-9")] + [mp.mpf(10) ** e for e in (-7, -5, -3, -1, 1, 3, 5, 6, 9, 12)]
            + [mp.mpf(10) ** e for e in range(15, 43, 3)] + [kL(E) for E in EN.values()])
KS = [k_ for k_ in KS if k_ <= kL(EN["1e20 eV"]) * (1 + mp.mpf("1e-12"))]

lines, checks, res = [], [], {"mutate": MUT}
def log(s):
    print(s, flush=True); lines.append(s)
def check(cid, ok, val, thr):
    checks.append({"id": cid, "pass": bool(ok), "value": str(val), "threshold": thr})
    log(f"{cid} {'PASS' if ok else 'FAIL'}  {val}  [{thr}]")

# ------------------------------------------------------------------ one (background, k)
def modes_ladder(par, kk):
    """A2 repair 1: dps 120, nudge, dps 300, dps 800; first with 5 modes accepted."""
    err = None
    for dps, nudge in ((120, False), (120, True), (300, False), (800, False)):
        mp.mp.dps = dps
        k_ = kk * (1 + mp.mpf("1e-6")) if nudge else kk
        try:
            mo = modes(par, k_)
            sm = summarize(mo, k_)
            if sm["n_modes"] >= 5:
                return mo, sm, k_, dps
            err = f"n_modes {sm['n_modes']}"
        except Exception as ex:
            err = repr(ex)[:120]
    return None, None, kk, err

def S_of(Ms, r, kk, foot):
    v = mp.re(r) / kk
    R, _ = strength(Ms, mp.re(r), kk, v)
    return VT2 * (1 - VT2) ** 2 * R / ref_R(kk, VT2, foot=foot)[0]

def S_fallback(par, kk, foot, r0):
    """A3: strength raised at the working precision -> dps 300 and dps 800, each re-solved; agree to 1e-6 or UNRESOLVED."""
    vals = []
    for dps in (300, 800):
        mp.mp.dps = dps
        try:
            mo2 = modes(par, kk)
            r2 = min(roots_pos(mo2), key=lambda q: abs(q - r0))
            vals.append(S_of(mo2["Ms"], r2, kk, foot))
        except Exception:
            vals.append(None)
    mp.mp.dps = 120
    a, b = vals
    if a is not None and b is not None and ((a == 0 and b == 0) or (b != 0 and abs(a / b - 1) < mp.mpf("1e-6"))):
        return a, "validated (120 raised)"
    return mp.mpf(0), "UNRESOLVED"

def roots_pos(mo):
    seen = []
    for rr in mo["roots"]:
        r = rr["w"]
        if abs(mp.im(r)) > mp.mpf(10) ** -20 * abs(r) or mp.re(r) <= 0:
            continue
        if any(abs(r - q) <= mp.mpf(10) ** -12 * abs(q) for q in seen):
            continue
        seen.append(r)
    return seen

def solve(par, kk, foot, with_S=True):
    mo, sm, kk, d0 = modes_ladder(par, kk)
    if mo is None:
        mp.mp.dps = 120
        return {"k": kk, "failed": True, "err": d0, "healthy": False, "modes": [], "w2k2": []}
    healthy = not (sm["n_ghost"] or sm["n_unstable"] or sm["zero_roots"] or sm["n_modes"] != 5)
    out = []
    for r in roots_pos(mo):
        v = mp.re(r) / kk
        m = {"v": v, "S": mp.mpf(0), "S_status": "kinematic-zero", "r": r}
        if with_S and v < VP_HI:                      # S for every mode a 1e20 eV proton could emit
            try:
                m["S"] = S_of(mo["Ms"], r, kk, foot)
                m["S_status"] = ("unvalidated (accepted at dps %d)" % d0) if d0 != 120 else "pending"
            except Exception:
                m["S"], m["S_status"] = S_fallback(par, kk, foot, r)
                mp.mp.dps = d0
        out.append(m)
    w2k2 = sorted(mp.re(x) for x in sm["w2_over_k2"])
    pend = [m for m in out if m["S_status"] == "pending"]     # A2 repair 3: validate every S at dps 300
    if pend:
        mp.mp.dps = 300
        try:
            mo2 = modes(par, kk)
            rs2 = roots_pos(mo2)
            for m in pend:
                r2 = min(rs2, key=lambda q: abs(q - m["r"]))
                S2 = S_of(mo2["Ms"], r2, kk, foot)
                ok = (S2 == 0 and m["S"] == 0) or (S2 != 0 and abs(m["S"] / S2 - 1) < mp.mpf("1e-6"))
                m["S_status"] = "validated" if ok else "UNRESOLVED"
                m["S_300"] = S2
        except Exception:
            for m in pend:
                m["S_status"] = "unvalidated (dps-300 solve failed)"
    for m in out:
        m.pop("r", None)
    out.sort(key=lambda m: m["v"])
    mp.mp.dps = 120
    return {"k": kk, "failed": False, "healthy": healthy, "modes": out, "w2k2": w2k2, "dps": d0,
            "n": (sm["n_modes"], sm["zero_roots"], sm["n_ghost"], sm["n_unstable"])}

def nontensor(pt):
    """drop the two tensor modes (|v - 1| < 1e-15) at k >= 1e5 (A1 sec. 5)."""
    if pt["k"] < mp.mpf(10) ** 5:
        return pt["modes"]
    return [m for m in pt["modes"] if abs(m["v"] - 1) >= mp.mpf("1e-15")]

def n_slow(pt, v_):
    return sum(1 for m in nontensor(pt) if m["v"] < v_)

def point(task):
    foot, etaf, y, th = task
    par = bg(a0L(foot), y=y, beta_v=BETA, etaf=etaf, gFf=1, mu=0, theta=th)
    pts = [solve(par, kk, foot) for kk in KS]
    # crossover bisection (A1 sec. 4) on the 1e20 eV threshold
    extra = []
    for a, b in zip(pts, pts[1:]):
        if a["failed"] or b["failed"] or n_slow(a, VP_HI) == n_slow(b, VP_HI):
            continue
        lo, hi, na = a["k"], b["k"], n_slow(a, VP_HI)
        while hi / lo - 1 > mp.mpf("1e-3"):
            mid = mp.sqrt(lo * hi)
            pm = solve(par, mid, foot, with_S=False)
            if not pm["failed"] and n_slow(pm, VP_HI) == na: lo = mid
            else: hi = mid
        extra += [solve(par, lo, foot), solve(par, hi, foot)]
    pts = sorted(pts + extra, key=lambda q: q["k"])
    # front speeds from k = 1e5, 1e6 (CONE1)
    p5 = next(q for q in pts if q["k"] == mp.mpf(10) ** 5); p6 = next(q for q in pts if q["k"] == mp.mpf(10) ** 6)
    front = None
    if not p5["failed"] and not p6["failed"] and len(p5["w2k2"]) == len(p6["w2k2"]):
        k1, k2 = mp.mpf(10) ** 5, mp.mpf(10) ** 6
        front = [(y2 * k2 ** 2 - y1 * k1 ** 2) / (k2 ** 2 - k1 ** 2) for y1, y2 in zip(p5["w2k2"], p6["w2k2"])]
    gl, et, gf = par["gamma_L"], par["eta"], par["gamma_F"]
    Delta = 1 + 4 * et * par["P0"] ** 2
    expected = sorted([gl * Delta / et, gf / et, gf / et, mp.mpf(1), mp.mpf(1)])
    # loss integrals I(E) in GeV^2 (trapezoid in ln k of S_tot k^2), emission iff v < v_p(E)
    I, unres, bad_S = {}, {}, {}
    for En, E in EN.items():
        xs, ys_ = [], []
        good = [q for q in pts if not q["failed"] and q["k"] <= kL(E) * (1 + mp.mpf("1e-9"))]
        for q in good:
            kG = q["k"] / LSTAR_M * HBARC_GEVM
            st = sum(m["S"] for m in nontensor(q) if m["v"] < vp(E))
            if any(m["S_status"] == "UNRESOLVED" for m in nontensor(q) if m["v"] < vp(E)):
                bad_S[En] = True
            xs.append(mp.log(kG)); ys_.append(st * kG ** 2)
        I[En] = sum((xs[i + 1] - xs[i]) * (ys_[i] + ys_[i + 1]) / 2 for i in range(len(xs) - 1))
        top = good[-1] if good else None
        unres[En] = bool(top is None or (abs(top["k"] / kL(E) - 1) > 1e-6 and ys_[-1] > 0) or bad_S.get(En, False))
    vmin = min((m["v"] for q in pts if not q["failed"] for m in nontensor(q)), default=mp.mpf("nan"))
    kvmin = min(((m["v"], q["k"]) for q in pts if not q["failed"] for m in nontensor(q)), default=(None, None))[1]
    ctdev = [abs(m["v"] - 1) for q in pts if not q["failed"] and q["k"] >= mp.mpf(10) ** 5 for m in q["modes"]
             if abs(m["v"] - 1) < mp.mpf("1e-15")]
    return {"foot": foot, "etaf": mp.nstr(etaf, 15), "y": mp.nstr(y, 8), "th_deg": mp.nstr(th * 180 / mp.pi, 4),
            "n_k": len(pts), "failed": [mp.nstr(q["k"], 4) for q in pts if q["failed"]],
            "unhealthy": [(mp.nstr(q["k"], 4), q.get("n")) for q in pts if not q["healthy"]],
            "front_v2": [mp.nstr(x, 20) for x in front] if front else None,
            "expected_v2": [mp.nstr(x, 20) for x in expected],
            "front_dev": mp.nstr(max(abs(a / b - 1) for a, b in zip(front, expected)), 5) if front else "inf",
            "vmin": mp.nstr(vmin, 30), "k_at_vmin": mp.nstr(kvmin, 6) if kvmin is not None else None,
            "emit_k_1e20": [mp.nstr(q["k"], 6) for q in pts if not q["failed"] and n_slow(q, VP_HI) > 0],
            "I_GeV2": {k_: mp.nstr(v_, 8) for k_, v_ in I.items()}, "unresolved": unres,
            "S_rows": [(mp.nstr(q["k"], 6), mp.nstr(m["v"], 10), mp.nstr(m["S"], 8), m["S_status"]) for q in pts
                       if not q["failed"] for m in q["modes"] if m["S_status"] != "kinematic-zero"],
            "dps_used": sorted(set(q.get("dps") for q in pts if not q["failed"])),
            "max_cT_minus_1": mp.nstr(max(ctdev), 5) if ctdev else None}

def run(pool, etaf, us, ths, label):
    tasks = [(f, etaf, y, th) for f in FOOTS for y in ys_of(us) for th in ths]
    out = []
    for i, r in enumerate(pool.imap_unordered(point, tasks, chunksize=1)):
        out.append(r)
        if (i + 1) % 24 == 0:
            log(f"    [{label}] {i + 1}/{len(tasks)} points  {time.time() - T0:.0f} s")
    return out

def grade(pts):
    """S1, S2, S3 on a set of points (A1 sec. 5)."""
    s1 = all(not p["failed"] and not p["unhealthy"] for p in pts)
    s2 = all(p["front_v2"] is not None and all(0 < mp.mpf(x) < mp.inf for x in p["front_v2"])
             and mp.mpf(p["front_dev"]) < mp.mpf("1e-6") for p in pts)
    vmin = min(mp.mpf(p["vmin"]) for p in pts)
    s3_speed = vmin >= VP_HI
    D, surv, unres = {}, True, any(any(p["unresolved"].values()) for p in pts)
    for foot in FOOTS:
        for En, E in EN.items():
            Imax = max(mp.mpf(p["I_GeV2"][En]) for p in pts if p["foot"] == foot)      # conservative: max, not mean
            Dm = HBARC_GEVM / (GNAT * E * mp.mpf("1e-9") * Imax) if Imax > 0 else mp.inf
            D[f"{foot}|{En}"] = mp.nstr(Dm, 6)
            surv &= all(Dm > L for L in PATHS.values())
    s3 = s3_speed or (surv and not unres)
    return {"S1": s1, "S2": s2, "S3": s3, "S3_speed_only": s3_speed, "vmin": mp.nstr(vmin, 25),
            "one_minus_vp_1e20": mp.nstr(1 - VP_HI, 6), "D_m": D, "unresolved": unres,
            "front_v2_scalar_sup": mp.nstr(max(mp.mpf(p["front_v2"][-1]) for p in pts if p["front_v2"]), 12),
            "front_v2_min_nontensor": mp.nstr(min(min(mp.mpf(x) for x in p["front_v2"] if abs(mp.mpf(x) - 1) > mp.mpf("1e-12"))
                                                  for p in pts if p["front_v2"]), 12) if all(p["front_v2"] for p in pts) else None,
            "max_cT_minus_1": max((p["max_cT_minus_1"] for p in pts if p["max_cT_minus_1"]), key=lambda s: mp.mpf(s), default=None),
            "n_points": len(pts), "n_unhealthy_points": sum(1 for p in pts if p["failed"] or p["unhealthy"])}

def pft1(eta, alpha=False):
    cmd = [sys.executable, "-B", os.path.join(HERE, "spc1_pft1.py"), "--eta", eta] + (["--alpha"] if alpha else [])
    return subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)

def pft1_read(eta, alpha=False):
    f = os.path.join(HERE, f"spc1_pft1_eta{eta}" + ("_MUTATE_M3" if alpha else "") + ".json")
    d = json.load(open(f))
    flags = {c["id"]: c["pass"] for c in d["checks"]}
    return {"O1-O4": all(flags[c] for c in ("O1", "O2", "O3", "O4")), "flags": flags, "word": d.get("word")}

T0 = time.time()
def main():
    log(f"SPC1  mutate={MUT}  beta={mp.nstr(BETA, 3)}  candidate eta/gamma_L={mp.nstr(ETA_C, 4)}  gamma_F=gamma_L  mu_K=0  "
        f"L*={LPC} pc  dps {mp.mp.dps}; v_p(1e20 eV) = 1 - {mp.nstr(1 - VP_HI, 4)}; k_L(1e20 eV) = {mp.nstr(kL(EN['1e20 eV']), 5)}; "
        f"{len(KS)} k values")
    if MUT == "M3":
        p = pft1("0.99", alpha=True); p.wait()
        r = pft1_read("0.99", alpha=True)
        res["S5"] = r
        check("S5", r["O1-O4"], f"PFT1 O1-O4 at eta = 0.99, alpha = 1e-2: {r['flags']}", "all of O1-O4 pass")
        bite = not r["O1-O4"]
        log(f"M3 bites (S5 fails): {bite}")
        open(OUTF, "w").write("\n".join(lines) + "\n"); json.dump(res, open(JSONF, "w"), indent=1, default=str)
        sys.exit(1 if bite else 0)
    if MUT in ("M1", "M2"):
        etaf = mp.mpf("1.25") if MUT == "M1" else -ETA_C
        with mpr.get_context("fork").Pool(4) as pool:
            pts = run(pool, etaf, U_RED, TH_RED, MUT)
        gr = grade(pts)
        res["grade"], res["points"] = gr, pts
        log(f"  {MUT} eta/gamma_L = {mp.nstr(etaf, 4)}: {gr}")
        reg = "S3" if MUT == "M1" else "S1"
        bite = not gr[reg]
        check(reg, gr[reg], f"{reg} at eta/gamma_L = {mp.nstr(etaf, 4)}", "registered bite: must FAIL")
        log(f"{MUT} bites ({reg} fails): {bite}")
        open(OUTF, "w").write("\n".join(lines) + "\n"); json.dump(res, open(JSONF, "w"), indent=1, default=str)
        sys.exit(1 if bite else 0)

    # ---------------- control C0 (A2 repair 4): CHER1's S_inf with the rebinding
    GLx = [(1 - mp.sqrt(mp.mpf(3) / 5)) / 2, mp.mpf(1) / 2, (1 + mp.sqrt(mp.mpf(3) / 5)) / 2]
    GLw = [mp.mpf(5) / 18, mp.mpf(8) / 18, mp.mpf(5) / 18]
    c0 = {}
    for foot in FOOTS:
        Sb = mp.mpf(0)
        for w_, c_ in zip(GLw, GLx):
            par0 = bg(a0L(foot), y=mp.mpf("1e8"), beta_v=BETA, etaf=mp.mpf("1.25"), gFf=1, mu=0, theta=mp.acos(c_))
            pt = solve(par0, mp.mpf(10) ** 24, foot)
            Sb += w_ * sum(m["S"] for m in pt["modes"] if m["v"] < VP_HI)
        c0[foot] = Sb / a0L(foot) ** 2
    c0dev = max(abs(v_ / (mp.mpf(8) / 3) - 1) for v_ in c0.values())
    res["C0"] = {f: mp.nstr(v_, 12) for f, v_ in c0.items()}
    check("C0", c0dev < mp.mpf("1e-6"), f"S_inf/(a0L*/c^2)^2 {res['C0']} (rel dev from 8/3 {mp.nstr(c0dev, 3)})",
          "control: CHER1's saturated strength reproduced with the A2 rebinding")

    # ---------------- PFT1 at every scan eta (S5, S6), two at a time, while the grids run
    etas_str = [mp.nstr(e, 15) for e in ETAS_SCAN]
    queue, running = list(etas_str), []
    def pump():
        running[:] = [p for p in running if p.poll() is None]
        while queue and len(running) < 2:
            running.append(pft1(queue.pop(0)))
    pump()
    with mpr.get_context("fork").Pool(4) as pool:
        # candidate: full grid
        cand = run(pool, ETA_C, U_FULL, TH_FULL, "candidate"); pump()
        gC = grade(cand)
        res["candidate"] = gC
        res["candidate_points"] = cand
        log(f"  candidate grid: {gC}")
        scan = {}
        for e, es in zip(ETAS_SCAN, etas_str):
            pump()
            pts = run(pool, e, U_RED, TH_RED, f"eta {es}")
            scan[es] = {"grade": grade(pts), "points": pts}
            log(f"  scan eta/gamma_L = {es}: {scan[es]['grade']}")
    while queue or running:
        pump(); time.sleep(5)
    for es in etas_str:
        try:
            scan[es]["S5"] = pft1_read(es)
        except Exception as ex:
            scan[es]["S5"] = {"O1-O4": False, "error": repr(ex)}
    res["scan"] = scan

    # ---------------- checks
    check("S1", gC["S1"], f"candidate: {gC['n_unhealthy_points']} unhealthy of {gC['n_points']} points x {len(KS)}+ k",
          "5 modes, no zero root, no ghost, no instability everywhere")
    check("S2", gC["S2"], f"front v^2: scalar sup {gC['front_v2_scalar_sup']}, min non-tensor {gC['front_v2_min_nontensor']}; "
          f"all finite, closed form to 1e-6", "every front speed finite and positive (foliation Cauchy)")
    check("S3", gC["S3"], f"min non-tensor phase speed {gC['vmin']} vs v_p(1e20 eV) = 1 - {gC['one_minus_vp_1e20']}; "
          f"speed-only {gC['S3_speed_only']}; D {gC['D_m']}; max |c_T - 1| {gC['max_cT_minus_1']}",
          "v_min >= v_p, or D > 10 kpc and 100 Mpc for 1e19 and 1e20 eV on both footings, nothing UNRESOLVED")
    s5 = scan[mp.nstr(ETA_C, 15)]["S5"]
    check("S5", s5["O1-O4"], f"PFT1 at eta = 0.99: {s5.get('flags')}", "PFT1 O1-O4 all pass")
    window = [es for es in etas_str if all(scan[es]["grade"][c] for c in ("S1", "S2", "S3")) and scan[es]["S5"]["O1-O4"]]
    res["S6_window"] = window
    log(f"S6 window (S1, S2, S3, S5 pass) eta/gamma_L: {window}")
    K = {c["id"]: c["pass"] for c in checks}
    res["S6_info_own_tensor_dev"] = {es: scan[es]["grade"]["max_cT_minus_1"] for es in etas_str}
    res["S6_info_fail_only_PFT1_O3"] = [es for es in etas_str if all(scan[es]["grade"][c] for c in ("S1", "S2", "S3"))
                                        and not scan[es]["S5"]["O1-O4"]
                                        and all(scan[es]["S5"].get("flags", {}).get(c) for c in ("O1", "O2", "O4"))]
    log(f"  S6 info: own tensor |c_T - 1| per eta {res['S6_info_own_tensor_dev']}; fail S5 only via PFT1 O3 selector: "
        f"{res['S6_info_fail_only_PFT1_O3']}")
    if not K["C0"]:
        word = "NOT EVALUABLE (control C0 failed)"
    elif all(K[c] for c in ("S1", "S2", "S3", "S5")):
        word = "BRANCH-OPEN (pending S4: OPEN if S4 passes, OPEN-EFT-ONLY if not)"
    elif not window:
        word = "SPC1-BRANCH-CLOSED"
    else:
        word = "candidate fails; window " + str(window)
    res["checks"], res["partial_word"] = checks, word
    log(f"SPC1 branch checks {sum(K.values())}/{len(K)}   PARTIAL WORD (without S4): {word}   ({time.time() - T0:.0f} s)")
    open(OUTF, "w").write("\n".join(lines) + "\n")
    with open(JSONF, "w") as fh:
        json.dump(res, fh, indent=1, default=str)

if __name__ == "__main__":
    main()
