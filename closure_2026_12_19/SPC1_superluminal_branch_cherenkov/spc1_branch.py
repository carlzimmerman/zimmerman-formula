#!/usr/bin/env python3
"""SPC1: is CONE1's mildly superluminal causal branch (eta < gamma_L) open? S1 health, S2 causality, S3 Cherenkov
closure, S5 PFT1 bounds (driver), S6 eta window. S4 (the z = 3 heavy mode) is spc1_heavy.py.

Charter FROZEN_CRITERIA.md, addendum CHARTER_ADDENDUM_A1.md. C5 loaded as CONE1/CHER1 do (outputs to devnull); CHER1's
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
mp.mp.dps = 300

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
def solve(par, kk, foot, with_S=True):
    mo, err = None, None
    for dps in (300, 800):
        mp.mp.dps = dps
        try:
            try:
                mo = modes(par, kk)
            except mp.libmp.libhyper.NoConvergence:
                kk = kk * (1 + mp.mpf("1e-6")); mo = modes(par, kk)
            sm = summarize(mo, kk)
            if sm["n_modes"] >= 5:
                break
        except Exception as ex:                       # counted as an unhealthy point (A1 sec. 2)
            mo, err = None, repr(ex)
    if mo is None:
        mp.mp.dps = 300
        return {"k": kk, "failed": True, "err": err, "healthy": False, "modes": [], "w2k2": []}
    healthy = not (sm["n_ghost"] or sm["n_unstable"] or sm["zero_roots"] or sm["n_modes"] != 5)
    seen, out = [], []
    Rref = None
    for rr in mo["roots"]:
        r = rr["w"]
        if abs(mp.im(r)) > mp.mpf(10) ** -20 * abs(r) or mp.re(r) <= 0:
            continue
        if any(abs(r - q) <= mp.mpf(10) ** -12 * abs(q) for q in seen):
            continue
        seen.append(r)
        v = mp.re(r) / kk
        S = mp.mpf(0)
        if with_S and v < VP_HI:                      # S computed for every mode a 1e20 eV proton could emit
            if Rref is None:
                Rref = ref_R(kk, VT2, foot=foot)[0]
            R, _ = strength(mo["Ms"], mp.re(r), kk, v)
            S = VT2 * (1 - VT2) ** 2 * R / Rref
        out.append({"v": v, "S": S})
    out.sort(key=lambda m: m["v"])
    w2k2 = sorted(mp.re(x) for x in sm["w2_over_k2"])
    mp.mp.dps = 300
    return {"k": kk, "failed": False, "healthy": healthy, "modes": out, "w2k2": w2k2,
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
    I, unres = {}, {}
    for En, E in EN.items():
        xs, ys_ = [], []
        good = [q for q in pts if not q["failed"] and q["k"] <= kL(E) * (1 + mp.mpf("1e-9"))]
        for q in good:
            kG = q["k"] / LSTAR_M * HBARC_GEVM
            st = sum(m["S"] for m in nontensor(q) if m["v"] < vp(E))
            xs.append(mp.log(kG)); ys_.append(st * kG ** 2)
        I[En] = sum((xs[i + 1] - xs[i]) * (ys_[i] + ys_[i + 1]) / 2 for i in range(len(xs) - 1))
        top = good[-1] if good else None
        unres[En] = bool(top is None or (abs(top["k"] / kL(E) - 1) > 1e-6 and ys_[-1] > 0))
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

    # ---------------- PFT1 at every scan eta (S5, S6), three at a time, while the grids run
    etas_str = [mp.nstr(e, 15) for e in ETAS_SCAN]
    queue, running = list(etas_str), []
    def pump():
        running[:] = [p for p in running if p.poll() is None]
        while queue and len(running) < 3:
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
    if all(K[c] for c in ("S1", "S2", "S3", "S5")):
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
