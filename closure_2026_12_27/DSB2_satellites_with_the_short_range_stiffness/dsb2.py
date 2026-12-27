#!/usr/bin/env python3
"""DSB2 (criteria 5a3b1e3f80, K3 amended in AMENDMENT_K3.md before any graded number): the satellites under DSB1's full error budget, with the action's short-range stiffness in the law.

    nice -n 10 python3 -B dsb2.py            -> dsb2.out / dsb2.json
    nice -n 10 python3 -B dsb2.py --mutate   -> dsb2_MUTATE.out / dsb2_MUTATE.json   (L* ten times too large / too small; must bite)

DSB1's program is read as text and run up to its main part; nothing in its folder is written. One thing changes: the law's pull at the half-light
radius and at the edge of the halo comes from the action's static equation for a round Plummer body,
    (L^2/2)(p'' + 2p'/r - 2p/r^2) = p^2/(1-p) - g_N,   L = L*/R_h,   g = g_N + p   (a0 = 1, R_h = 1).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.ndimage import map_coordinates, spline_filter
T0 = time.time(); MUT = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
DSB = os.path.join(REPO, "closure_2026_11_10", "DSB1_dwarf_systematics_blind"); RB = os.path.join(REPO, "closure_2026_11_09", "RB2_form_b_hosted_rows")
SYN = os.path.join(REPO, "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN17_no_outside_pull", "syn17_dwarfs.out")
LINES = []
def P(*x):
    s = " ".join(str(v) for v in x); print(s, flush=True); LINES.append(s)
RES = dict(lane="DSB2", criteria="5a3b1e3f80", mutate=MUT, checks={}, note="Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
def check(name, ok, msg):
    RES["checks"][name] = dict(ok=bool(ok), msg=msg); P(f"{name} {'PASS' if ok else 'FAIL'}  {msg}"); return bool(ok)

# ------------------------------------------------------------ the action's static equation, solved on a log grid for many bodies at once
NX = 1400; XG = np.linspace(math.log(1e-3), math.log(1e3), NX); RG = np.exp(XG); H = XG[1] - XG[0]
gNp = lambda r, y: y * r / (1.0 + r * r) ** 1.5
def p_law(gN): v = 0.5 * (gN + np.sqrt(gN * gN + 4.0 * gN)); return v / (1.0 + v)
def solve_p(y, lam, itmax=80):
    """p on RG for arrays y, lam; Newton steps, tridiagonal solves done for all bodies together."""
    y = np.atleast_1d(np.asarray(y, float)); lam = np.atleast_1d(np.asarray(lam, float)); n = len(y)
    gN = gNp(RG[:, None], y[None, :]); pl = p_law(gN); p = pl.copy()
    A = 0.5 * lam[None, :] ** 2 / RG[:, None] ** 2
    lo = A * (1 / H ** 2 - 1 / (2 * H)); up = A * (1 / H ** 2 + 1 / (2 * H)); di = A * (-2 / H ** 2 - 2)
    e = math.exp(-H)
    for it in range(itmax):
        F = np.empty_like(p)
        F[1:-1] = lo[1:-1] * p[:-2] + di[1:-1] * p[1:-1] + up[1:-1] * p[2:] - p[1:-1] ** 2 / (1 - p[1:-1]) + gN[1:-1]
        F[0] = p[0] - e * p[1]; F[-1] = p[-1] - pl[-1]
        dg = di - (2 * p - p * p) / (1 - p) ** 2
        a = lo.copy(); b = dg.copy(); c = up.copy(); d = -F
        b[0] = 1.0; c[0] = -e; b[-1] = 1.0; a[-1] = 0.0
        cp = np.empty_like(p); dp = np.empty_like(p)
        cp[0] = c[0] / b[0]; dp[0] = d[0] / b[0]
        for i in range(1, NX):
            m = b[i] - a[i] * cp[i - 1]; cp[i] = c[i] / m; dp[i] = (d[i] - a[i] * dp[i - 1]) / m
        x = np.empty_like(p); x[-1] = dp[-1]
        for i in range(NX - 2, -1, -1): x[i] = dp[i] - cp[i] * x[i + 1]
        new = np.clip(p + x, 0.1 * p, p + 0.9 * (1 - p)); err = float(np.max(np.abs(new - p) / np.maximum(new, 1e-30))); p = new
        if err < 1e-11: break
    return p, err, it + 1

# ------------------------------------------------------------ the table: log10(p / p_law) on (log y, log L, ln r), cubic splines
LY = np.arange(-7.0, 3.0001, 0.2); LL = np.arange(-2.6, 2.0001, 0.1); SUB = np.arange(0, NX, 7)
YY, LLm = np.meshgrid(LY, LL, indexing="ij")
TB = np.empty((len(LY), len(LL), len(SUB))); worst = 0.0; itw = 0
for k in range(0, YY.size, 600):
    yk, lk = 10 ** YY.ravel()[k:k + 600], 10 ** LLm.ravel()[k:k + 600]
    pk, er, it = solve_p(yk, lk); worst = max(worst, er); itw = max(itw, it)
    TB.reshape(-1, len(SUB))[k:k + 600] = np.log10(pk[SUB] / p_law(gNp(RG[SUB][:, None], yk[None, :]))).T
CO = spline_filter(TB, order=3); X0, DX = XG[SUB[0]], XG[SUB[1]] - XG[SUB[0]]; XMAX = XG[SUB[-1]]
P(f"table: {YY.size} bodies, {len(SUB)} radii, largest last step {worst:.1e}, at most {itw} Newton steps, {time.time()-T0:.0f} s")
def g_scr(r, y, lam):
    """the law's pull with the stiffness in, at r (R_h = 1), for arrays y, lam."""
    y = np.asarray(y, float); r = np.broadcast_to(np.asarray(r, float), y.shape); lam = np.broadcast_to(np.asarray(lam, float), y.shape)
    x = np.clip(np.log(r), X0, XMAX); c = np.array([(np.clip(np.log10(y), LY[0], LY[-1]) - LY[0]) / 0.2, (np.clip(np.log10(lam), LL[0], LL[-1]) - LL[0]) / 0.1, (x - X0) / DX])
    s = map_coordinates(CO, c.reshape(3, -1), order=3, prefilter=False, mode="nearest").reshape(y.shape); gN = gNp(r, y); return gN + p_law(gN) * 10 ** s

# ------------------------------------------------------------ DSB1's program, up to its main part, with the law's pull replaced
src = open(os.path.join(DSB, "dsb1.py")).read(); mark = "# ============================================================== main"; assert src.count(mark) == 1; top = src[:src.index(mark)]
def rep(old, new):
    global top
    assert top.count(old) == 1, (top.count(old), old); top = top.replace(old, new)
rep("rJ[m] = rJ_reading(y[m], a_m[m], dh[m], VC[r[\"host\"]], a0, reading, edge_of(r), vfi)", "_size(a_m[m]); rJ[m] = rJ_reading(y[m], a_m[m], dh[m], VC[r[\"host\"]], a0, reading, edge_of(r), vfi)")
rep("    g = gB(R12, y, rJ)\n    gobs = 3.0 * (sig * 1e3) ** 2 / (R12 * a_m) * go", "    _size(a_m); g = gB(R12, y, rJ)\n    gobs = 3.0 * (sig * 1e3) ** 2 / (R12 * a_m) * go")
rep("    rJ = rJ_iso(y, K)\n    g = gB(R12, y, rJ)\n    gobs = 3.0 * (sig * 1e3) ** 2 / (R12 * a) * gofac", "    _size(a); rJ = rJ_iso(y, K)\n    g = gB(R12, y, rJ)\n    gobs = 3.0 * (sig * 1e3) ** 2 / (R12 * a) * gofac")
NOW = dict(L=0.0, lam=None)
def _size(a_m): NOW["lam"] = (NOW["L"] * 3.0856775814913673e16 / np.asarray(a_m, float)) if NOW["L"] > 0 else None
argv = sys.argv; sys.argv = ["dsb1.py", "--amend"]; ns = {"__file__": os.path.join(DSB, "dsb1.py"), "__name__": "dsb1_top", "_size": _size}
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(compile(top, "dsb1.py (up to its main part)", "exec"), ns)
sys.argv = argv
rJ0, gB0, R12, A0 = ns["rJ_iso"], ns["gB"], ns["R12"], ns["A0"]
def rJ_S(y, K):
    if NOW["L"] <= 0: return rJ0(y, K)
    y = np.asarray(y, float); K = np.broadcast_to(np.asarray(K, float), y.shape); lam = np.broadcast_to(NOW["lam"], y.shape)
    out = np.full(y.shape, np.inf); need = g_scr(3.0, y, lam) / 3.0 <= K                 # an edge beyond three half-light radii cannot touch the pull at 4/3 of one, in any reading
    if need.any():
        yy, kk, ll = y[need], K[need], lam[need]; lo = np.full(yy.shape, -3.0); hi = np.full(yy.shape, math.log10(3.0))
        for _ in range(40):
            mid = 0.5 * (lo + hi); ab = g_scr(10 ** mid, yy, ll) / 10 ** mid > kk; lo = np.where(ab, mid, lo); hi = np.where(ab, hi, mid)
        out[need] = 10 ** (0.5 * (lo + hi))
    return out
def gB_S(r, y, rJ):
    if NOW["L"] <= 0: return gB0(r, y, rJ)
    y = np.asarray(y, float); rJ = np.broadcast_to(np.asarray(rJ, float), y.shape); lam = np.broadcast_to(NOW["lam"], y.shape)
    gi = g_scr(r, y, lam); cut = np.isfinite(rJ) & (rJ < r)
    if cut.any():
        rj = rJ[cut]; gi = np.array(gi); gi[cut] = gNp(r, y[cut]) + (g_scr(rj, y[cut], lam[cut]) - gNp(rj, y[cut])) * rj ** 2 / r ** 2
    return gi
ns["rJ_iso"] = rJ_S; ns["gB"] = gB_S                                                      # the widths T11 and T13 were computed above, with DSB1's own functions
GR, REP, FOOTS = ns["GRADED"], ns["REPORTED"], ns["FOOTS"]
def run(cls, f, L, reading="prim", extra=0, **kw):
    NOW["L"] = L; st = ns["run_class"](cls, f, reading, seed=ns["seed_of"](cls, f, reading if extra == 0 else "prim", extra), **kw); NOW["L"] = 0.0
    S = ns["summ"](st); md = ns["mdo"](st); return dict(S, MDO=md, label=ns["label_of"](S, md))
show = lambda d: f"{d['median']:+.3f} [{d['ci95'][0]:+.3f}, {d['ci95'][1]:+.3f}] {d['label']}"
J = json.load(open(os.path.join(DSB, "dsb1_amended.json")))
FL = dict(canonical=21.68, alt=22.85); RUNL = 25.0; UFD = "MW ultra-faint"

if MUT:
    P("SABOTAGE: L* ten times too large, then ten times too small"); bite1 = bite2 = True
    for f in FOOTS:
        big = {c: run(c, f, 10 * RUNL) for c in GR}; small = run(UFD, f, RUNL / 10); base = J["footings"][f][UFD]["prim"]["median"]; good = run(UFD, f, RUNL)
        P(f"[{f}] L* 250 pc: " + "; ".join(f"{c} {show(big[c])}" for c in GR)); P(f"[{f}] L* 2.5 pc: {UFD} {show(small)}; DSB1 {base:+.3f}; L* 25 pc {show(good)}")
        bite1 &= big[UFD]["median"] - good["median"] > 0.4 and any(big[c]["label"] == "B FAILS HIGH" for c in GR if c != UFD); bite2 &= abs(small["median"] - base) <= 0.03
        RES[f] = dict(big=big, small=small, good=good)
    a = check("S1", bite1, "L* ten times too large raises the ultra-faint median by more than 0.4 dex and fails one more class, on both footings")
    b = check("S2", bite2, "L* ten times too small gives DSB1's ultra-faint median back to within 0.03 dex, on both footings"); code = 1 if (a and b) else 0
    P("THE SABOTAGE BITES" if code else "THE SABOTAGE DOES NOT BITE")
else:
    ok = True
    d = max(max(abs(r["median"] - w["median"]), abs(r["ci95"][0] - w["ci95"][0]), abs(r["ci95"][1] - w["ci95"][1])) for f in FOOTS for c in GR for r, w in [(run(c, f, 0.0), J["footings"][f][c]["prim"])])
    ok &= check("K1", d <= 1e-9, f"L* = 0: DSB1's eight stored medians and intervals come back, largest difference {d:.1e} (line 1e-9)")
    sys.path.insert(0, RB); import rb2_d10_copy as D10
    rng = np.random.default_rng(20261227); ky = 10 ** rng.uniform(-4.5, 0.5, 24); kl = 10 ** rng.uniform(-1.6, 1.0, 24); pk, _, _ = solve_p(ky, kl); dk = []
    for i in range(24):
        rs, gs, st = D10.iso_1d(ky[i], kl[i]); mine = gNp(R12, ky[i]) + math.exp(np.interp(math.log(R12), XG, np.log(pk[:, i]))); dk.append(abs(math.log10(mine / math.exp(np.interp(math.log(R12), np.log(rs), np.log(gs))))) if st == 0 else 9.9)
    ok &= check("K2", max(dk) <= 0.002, f"this solver against the record's own (D10 iso_1d) at 24 random bodies: largest difference of g at the half-light radius {max(dk):.1e} dex (line 0.002)")
    qy = 10 ** rng.uniform(-6.5, 2.5, 200); ql = 10 ** rng.uniform(-2.0, 1.8, 200); qr = 10 ** rng.uniform(-1.0, 0.5, 200); pq, _, _ = solve_p(qy, ql)
    dq = max(abs(math.log10(float(g_scr(qr[i], qy[i:i + 1], ql[i:i + 1])[0]) / (gNp(qr[i], qy[i]) + math.exp(np.interp(math.log(qr[i]), XG, np.log(pq[:, i])))))) for i in range(200))
    law = ns["gl"](gNp(R12, qy)); feel = 0.01 ** 2 / (2 * (law - gNp(R12, qy)) * R12 ** 2); sel = feel <= 0.003                          # AMENDMENT_K3.md: the stiffness is felt through L^2/(2 p r^2), not through L alone
    dl = float(np.max(np.abs(np.log10(g_scr(R12, qy, np.full(200, 0.01)) / law))[sel])); dm = 0.0
    for l in (-6.5, -5.5, -4.5, -3.5):
        rs, gs, st = D10.iso_1d(10 ** l, 0.01); dm = max(dm, abs(math.log10(float(g_scr(R12, np.array([10 ** l]), np.array([0.01]))[0]) / math.exp(np.interp(math.log(R12), np.log(rs), np.log(gs))))) if st == 0 else 9.9)
    ok &= check("K3", dq <= 0.003 and dl <= 0.003 and dm <= 0.003 and sel.sum() > 50, f"table against direct solutions at 200 random points {dq:.1e} dex; as amended, at L = 0.01: against the closed law {dl:.1e} dex ({int(sel.sum())} bodies), against D10's solver for four light bodies {dm:.1e} dex (line 0.003)")
    RJ = json.load(open(os.path.join(RB, "rb2.json"))); RNG = np.random.default_rng(20261031); DS = {}
    for f in FOOTS:
        DS[f] = ns["build"](ns["SMP"], A0[f], RNG, mvrule=True); ns["build"](ns["SMP"], A0[f], RNG, ups=4.0, binmode="f07", sig_src="lower", drop_ul=True, mvrule=True)
    def off(f, cls, L):
        X = DS[f]; per = []
        for i, r in enumerate(X["rows"]):
            if ns["klass"](r) != cls: continue
            y = 10 ** X["ly"][i]; a_m = 10 ** X["la"][i] * ns["PC"]; NOW["L"] = L; _size(a_m)
            rJ = ns["rJ_reading"](y, a_m, ns["Rh_X1"](r), ns["VC"][r["host"]], A0[f], "prim", ns["edge_of"](r)) if r["host"] in ns["VC"] else np.full(y.shape, np.inf)
            v = X["lb"][i] - np.log10(gB_S(R12, y, rJ) / (y / (2 * R12 ** 2))); NOW["L"] = 0.0; per.append((float(np.median(v)), float(np.std(v))))
        return ns["boot_median"]([a for a, _ in per], [b for _, b in per])
    dd = []; t = []
    for f in FOOTS:
        for c in (UFD, "MW classical", "bright M31"):
            a = off(f, c, FL[f])["median"]; b = RJ["footings"][f]["classes"][c]["stats"]["screened"]["median"]; dd.append(abs(a - b)); t.append(f"{f[:3]} {c} {a:+.3f} ({b:+.3f})")
    d90 = [abs(off(f, UFD, 90.0)["median"] - w) for f, w in (("canonical", 1.892), ("alt", 1.895))]; txt = open(SYN).read(); assert "+1.892" in txt and "+1.895" in txt
    ok &= check("K4", max(dd) <= 0.03 and max(d90) <= 0.05, f"budget off, RB2's convention at its floor, this lane (RB2): " + "; ".join(t) + f"; at 90 pc against SYN17: {d90[0]:.3f} / {d90[1]:.3f} dex")
    RES["known_answers_ok"] = ok
    if not ok: P("A KNOWN ANSWER FAILED: no word."); code = 2
    else:
        P("\nmeasured minus forecast at the half-light radius, log10 of the pull, median [95 per cent], DSB1's full budget; graded at L* = 25 pc")
        LS = {f: (("13.1/13.7", dict(canonical=13.1, alt=13.7)[f]), ("floor", FL[f]), ("25", RUNL), ("28.4/29.2", dict(canonical=28.41, alt=29.24)[f])) for f in FOOTS}
        for f in FOOTS:
            RES[f] = dict(classes={}, ultra_faint_variants={}, least={})
            for c in GR + REP:
                R = {k: run(c, f, L) for k, L in LS[f]} if c in GR else {"25": run(c, f, RUNL)}; R["none (DSB1)"] = J["footings"][f][c]["prim"]; RES[f]["classes"][c] = R
                P(f"[{f}] {c:15s} no stiffness {show(R['none (DSB1)'])} | " + " | ".join(f"{k} pc {show(R[k])}" for k, _ in LS[f] if k in R))
            V = {"limits at their edge": run(UFD, f, RUNL, extra=1, off=("T18",)), "limits dropped": run(UFD, f, RUNL, extra=2, cens_mode="drop"), "flagged rows dropped": run(UFD, f, RUNL, extra=3, drop_flag=True),
                 "weak tide": run(UFD, f, RUNL, "weak"), "strong tide": run(UFD, f, RUNL, "strong")}
            RES[f]["ultra_faint_variants"] = V; P(f"[{f}] ultra-faints at 25 pc, " + " | ".join(f"{k} {show(v)}" for k, v in V.items()))
            LG = {str(L): run(UFD, f, L) for L in (1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0)}; RES[f]["least"] = LG; P(f"[{f}] ultra-faints at a smaller L* (information): " + " | ".join(f"{k} pc {show(v)}" for k, v in LG.items()))
        w = {f: RES[f]["classes"][UFD]["25"]["label"] for f in FOOTS}
        word = "FAILS AGAIN WITH THE STIFFNESS IN" if all(v == "B FAILS HIGH" for v in w.values()) else "STILL NO POWER" if all(RES[f]["classes"][UFD]["25"]["ci95"][0] <= 0 <= RES[f]["classes"][UFD]["25"]["ci95"][1] for f in FOOTS) else "SPLIT"
        fr = {f: any(x["label"] != w[f] for x in list(RES[f]["ultra_faint_variants"].values()) + [RES[f]["classes"][UFD][k] for k in ("13.1/13.7", "floor", "28.4/29.2")]) for f in FOOTS}
        RES["word"] = word; RES["fragile"] = fr; P(f"\nTHE WORD: {word}; FRAGILE: {fr}"); P("other graded classes at 25 pc: " + "; ".join(f"{c} " + " / ".join(RES[f]["classes"][c]["25"]["label"] for f in FOOTS) for c in GR if c != UFD)); code = 0
P(f"\n{time.time()-T0:.0f} s. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
TAG = "dsb2_MUTATE" if MUT else "dsb2"; RES["runtime_s"] = round(time.time() - T0)
json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=lambda o: o.item() if isinstance(o, np.generic) else o); open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(LINES) + "\n"); sys.exit(code)
