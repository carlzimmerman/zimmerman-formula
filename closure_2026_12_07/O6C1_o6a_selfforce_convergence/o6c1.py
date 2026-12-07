#!/usr/bin/env python3
"""O6C1: carry FPP2's O6a all-space self-force R6 to convergence (criteria: FROZEN_CRITERIA.md, committed alone first).
Usage: python3 o6c1.py   -> o6c1.json / o6c1.out (stdout); checkpoint o6c1_parts.json (resumable; SIGTERM-safe).
Exit 1 if MUTATE M1 (per-body phantom) does not read CLOSED. Adopts nothing. kappa = 1/2 FITTED. Footings never pooled."""
import json, os, signal, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FPP2 = os.path.join(HERE, "..", "FPP2_open_cells_O3_O6")
G, C, MSUN, KPC = 6.674e-11, 2.99792458e8, 1.98847e30, 3.0856775814913673e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
nu = lambda y: 0.5 + np.sqrt(0.25 + 1.0 / y)
MA, MB, D, EPS = 5e10 * MSUN, 5e9 * MSUN, 40 * KPC, 2 * KPC
xA, xB = -D * MB / (MA + MB), D * MA / (MA + MB)
LINE = 0.01
QUICK = "--quick" in sys.argv               # smoke test only: small ladder, parts in $O6C1_SCRATCH, no outputs
NLAD = [32, 48, 64] if QUICK else [128, 192, 256, 384, 512, 768]
NMUT = [32, 48, 64] if QUICK else [128, 192, 256, 384, 512]
KCUBES = range(7)                      # L_k = 200 x 2^k kpc
def say(*a):
    print(*a, flush=True)

PARTS_FN = os.path.join(os.environ["O6C1_SCRATCH"], "quick_parts.json") if QUICK else os.path.join(HERE, "o6c1_parts.json")
PARTS = json.load(open(PARTS_FN)) if os.path.exists(PARTS_FN) else {}
def save():
    tmp = PARTS_FN + ".tmp"
    json.dump(PARTS, open(tmp, "w"), indent=0)
    os.replace(tmp, PARTS_FN)
def on_term(sig, frm):
    save(); say("SIGTERM: checkpoint saved"); sys.exit(143)
signal.signal(signal.SIGTERM, on_term)

frozen = json.load(open(os.path.join(FPP2, "fpp2.json")))["O6"]
FA = {fo: abs(frozen[f"O6a_{fo}"]["FA_x"]) for fo in A0}
FA_b = {fo: abs(frozen[f"O6b_{fo}"]["FA_x"]) for fo in A0}

# ------------------------------------------------------------------ analytic field pieces
def body(M, x0, X, Y, Z):
    """g (3), tidal T_ij = d_j g_i (6 independent), div g, for one Plummer sphere."""
    dx = X - x0
    s2 = dx * dx + Y * Y + Z * Z + EPS**2
    i3 = G * M / (s2 * np.sqrt(s2))           # GM / s^3
    i5 = 3 * i3 / s2                          # 3 GM / s^5
    g = (-i3 * dx, -i3 * Y, -i3 * Z)
    T = {"xx": -i3 + i5 * dx * dx, "yy": -i3 + i5 * Y * Y, "zz": -i3 + i5 * Z * Z,
         "xy": i5 * dx * Y, "xz": i5 * dx * Z, "yz": i5 * Y * Z}
    divg = -3 * i3 + i5 * (dx * dx + Y * Y + Z * Z)
    return g, T, divg
def divW(g, T, divg, a0):
    """div[(nu(|g|/a0) - 1) g] analytically."""
    gx, gy, gz = g
    m2 = gx * gx + gy * gy + gz * gz
    m = np.maximum(np.sqrt(m2), 1e-300)
    y = m / a0
    gTg = (T["xx"] * gx * gx + T["yy"] * gy * gy + T["zz"] * gz * gz
           + 2 * (T["xy"] * gx * gy + T["xz"] * gx * gz + T["yz"] * gy * gz))
    nup = -1.0 / (y * y) / (2 * np.sqrt(0.25 + 1.0 / y))
    return (nu(y) - 1) * divg + nup / a0 * gTg / m
def add(p, q):
    return tuple(a + b for a, b in zip(p, q))

def cube_sum(L, N, inner, want_mut):
    """-sum rho_ph g_x h^3 over the cube of side L (inner cube of side `inner` masked), both footings; z-slabs."""
    h = L / N
    ax = (np.arange(N) - N / 2 + 0.5) * h
    Yg, Zg = np.meshgrid(ax, ax, indexing="ij")
    out = {fo: 0.0 for fo in A0}
    mut = {fo: 0.0 for fo in A0}
    mph = {fo: 0.0 for fo in A0}
    nsl = max(1, int(4e6 // (N * N)))
    for i0 in range(0, N, nsl):
        xs = ax[i0:i0 + nsl][:, None, None]
        X = np.broadcast_to(xs, (len(xs), N, N)); Y = np.broadcast_to(Yg, X.shape); Z = np.broadcast_to(Zg, X.shape)
        gA, TA, dA = body(MA, xA, X, Y, Z)
        gB, TB, dB = body(MB, xB, X, Y, Z)
        g = add(gA, gB); T = {k: TA[k] + TB[k] for k in TA}; dg = dA + dB
        w = np.ones(X.shape)
        if inner:
            q = inner / 2
            w = np.where((np.abs(X) < q) & (np.abs(Y) < q) & (np.abs(Z) < q), 0.0, 1.0)
        for fo, a0 in A0.items():
            dv = divW(g, T, dg, a0)
            out[fo] += float(np.sum(w * dv * g[0])) / (4 * np.pi * G) * h**3     # -rho_ph g_x = divW g_x / 4 pi G
            mph[fo] += float(np.sum(w * dv)) / (-4 * np.pi * G) * h**3
            if want_mut:
                dvm = divW(gA, TA, dA, a0) + divW(gB, TB, dB, a0)
                mut[fo] += float(np.sum(w * dvm * g[0])) / (4 * np.pi * G) * h**3
    return out, mut, mph

# ------------------------------------------------------------------ exact surface (stress) term
def Pfun(y):
    """P(|g|^2) / a0^2 = int_0^y (nu(y') - 1) y' dy'."""
    u = y + 2.0
    r = np.sqrt(np.maximum(u * u - 4.0, 0.0))
    I = 0.5 * ((u * r - 4.0 * np.log(u + r)) / 2.0 + 2.0 * np.log(2.0))
    return I - y * y / 4.0
def surface(L, a0, panels=8, nodes=16):
    """F_S(L) = (1/4 pi G) oint [(W.n) g_x - P n_x] dS on the cube of side L (x component)."""
    t, wt = np.polynomial.legendre.leggauss(nodes)
    edges = np.linspace(-L / 2, L / 2, panels + 1)
    pts = np.concatenate([(edges[i] + edges[i + 1]) / 2 + t * (edges[i + 1] - edges[i]) / 2 for i in range(panels)])
    wts = np.concatenate([wt * (edges[i + 1] - edges[i]) / 2 for i in range(panels)])
    U, V = np.meshgrid(pts, pts, indexing="ij"); WW = np.outer(wts, wts)
    tot = 0.0
    for axis in range(3):
        for sgn in (-1, 1):
            c = [None, None, None]; c[axis] = np.full(U.shape, sgn * L / 2)
            others = [a for a in range(3) if a != axis]; c[others[0]] = U; c[others[1]] = V
            gA, _, _ = body(MA, xA, *c); gB, _, _ = body(MB, xB, *c)
            g = add(gA, gB)
            m = np.sqrt(g[0]**2 + g[1]**2 + g[2]**2); y = m / a0
            Wn = (nu(y) - 1) * g[axis] * sgn
            P = a0 * a0 * Pfun(y)
            integrand = Wn * g[0] - (P * sgn if axis == 0 else 0.0)
            tot += float(np.sum(WW * integrand))
    return tot / (4 * np.pi * G)

OUT = {"criteria": "FROZEN_CRITERIA.md", "FA_frozen": FA}
t0 = time.time()
# ------------------------------------------------------------------ controls
say("=== controls")
# K4 analytic rho_ph vs centred FD
def divW_point(p, a0):
    X, Y, Z = (np.array([v]) for v in p)
    gA, TA, dA = body(MA, xA, X, Y, Z); gB, TB, dB = body(MB, xB, X, Y, Z)
    return float(divW(add(gA, gB), {k: TA[k] + TB[k] for k in TA}, dA + dB, a0)[0])
def W_point(p, a0):
    X, Y, Z = (np.array([v]) for v in p)
    g = add(body(MA, xA, X, Y, Z)[0], body(MB, xB, X, Y, Z)[0])
    m = np.sqrt(sum(c * c for c in g))
    return [float(((nu(m / a0) - 1) * c)[0]) for c in g]
K4 = []
for p in ((3 * KPC, 1 * KPC, -2 * KPC), (20 * KPC, 15 * KPC, 4 * KPC), (-60 * KPC, 30 * KPC, 80 * KPC)):
    hh = 1e-4 * KPC
    fd = 0.0
    for i in range(3):
        pp = list(p); pm = list(p); pp[i] += hh; pm[i] -= hh
        fd += (W_point(pp, A0["canonical"])[i] - W_point(pm, A0["canonical"])[i]) / (2 * hh)
    an = divW_point(p, A0["canonical"])
    K4.append(abs(an - fd) / abs(an))
OUT["K4_rel_diff"] = K4; OUT["K4_pass"] = max(K4) < 1e-4
# P check: d/dy (a0^2 P) vs (nu-1) y a0^2
yy = np.array([0.01, 0.3, 2.0, 15.0]); dP = (Pfun(yy * (1 + 1e-6)) - Pfun(yy * (1 - 1e-6))) / (2e-6 * yy)
OUT["P_check_rel"] = float(np.max(np.abs(dP / ((nu(yy) - 1) * yy) - 1)))
say("K4 analytic vs FD rel diff:", K4, " P'(y) check:", OUT["P_check_rel"])
# K5 surface quadrature convergence; surface ladder
SURF = {}
for fo, a0 in A0.items():
    rows = []
    for k in KCUBES:
        L = 200 * KPC * 2**k
        s1, s2 = surface(L, a0, 8), surface(L, a0, 16)
        rows.append({"L_kpc": 200 * 2**k, "FS_over_FA": s2 / FA[fo], "K5_change": abs(s2 - s1) / FA[fo]})
    SURF[fo] = rows
    say(fo, "surface F_S(L)/|F_A|:", [(r["L_kpc"], f"{r['FS_over_FA']:.3e}") for r in rows])
OUT["surface"] = SURF
OUT["K5_pass"] = all(r["K5_change"] < 1e-5 for fo in A0 for r in SURF[fo])
for fo in A0:
    Ls = np.array([r["L_kpc"] for r in SURF[fo]][3:]); Fs = np.array([abs(r["FS_over_FA"]) for r in SURF[fo]][3:])
    OUT[f"tail_logslope_{fo}"] = float(np.polyfit(np.log(Ls), np.log(np.maximum(Fs, 1e-300)), 1)[0])
say("tail log-slopes (by hand ~ -4):", {fo: OUT[f"tail_logslope_{fo}"] for fo in A0}, "K5 pass:", OUT["K5_pass"])
save()

# K1 frozen grader (code from fpp2.py, unchanged), plus its own ladder (information)
src = open(os.path.join(FPP2, "fpp2.py")).read()
seg = src[src.index("def plummer_grid"):src.index("O6 = {}")]
ns = {"np": np, "G_SI": G, "C": C, "MSUN": MSUN, "KPC": KPC, "nu": nu}
exec(seg, ns)
FROZ = {}
for N in ((128,) if QUICK else (128, 192, 256)):
    for fo, a0 in A0.items():
        key = f"frozen|{fo}|{N}"
        if key not in PARTS:
            d = list(ns["plummer_grid"].__defaults__); d[0] = N; ns["plummer_grid"].__defaults__ = tuple(d)
            r = ns["o6"](a0)
            PARTS[key] = {"R6": r["R6"], "Fnet_x": r["Fnet_x"], "FA_x": r["FA_x"]}; save()
        FROZ[key] = PARTS[key]
        say("frozen grader", key, PARTS[key], f"[{time.time() - t0:.0f} s]")
    d = list(ns["plummer_grid"].__defaults__); d[0] = 128; ns["plummer_grid"].__defaults__ = tuple(d)
OUT["frozen_grader_ladder"] = FROZ
OUT["frozen_box_continuum_R6"] = {fo: abs(SURF[fo][0]["FS_over_FA"]) for fo in A0}
OUT["K1"] = {fo: FROZ[f"frozen|{fo}|128"]["R6"] for fo in A0}
OUT["K1_pass"] = abs(OUT["K1"]["canonical"] - 0.020788796478926327) < 1e-4 and abs(OUT["K1"]["alt"] - 0.022005250630034473) < 1e-4
# K3 O6b point-mass form
OUT["K3"] = {}
for fo, a0 in A0.items():
    key = f"o6b|{fo}"
    if key not in PARTS:
        r = ns["o6"](a0, perbody=True); PARTS[key] = {"R6": r["R6"], "point_R6": r["point_R6"]}; save()
    OUT["K3"][fo] = PARTS[key]
OUT["K3_pass"] = abs(OUT["K3"]["canonical"]["point_R6"] - 0.6596) < 1e-3 and abs(OUT["K3"]["alt"]["point_R6"] - 0.6619) < 1e-3
say("K1:", OUT["K1"], OUT["K1_pass"], " K3:", OUT["K3"], OUT["K3_pass"])

# K2 D1 (fpp2_d1.py's shell, unchanged) and its FD ladder (information)
src = open(os.path.join(FPP2, "fpp2_d1.py")).read()
seg = src[src.index("G, MSUN, KPC"):src.index("main = json.load")]
nd = {"np": np}; exec(seg, nd)
FD = {}
for N in ((128,) if QUICK else (128, 192, 256, 384)):
    for fo, a0 in A0.items():
        key = f"fd|{fo}|{N}"
        if key not in PARTS:
            F = nd["shell"](200 * KPC, 192 if N == 128 else N, None, a0)[0]   # D1's own recipe at N = 128: 192 inner
            for k in range(1, 7):
                Lk = 200 * KPC * 2**k
                F += nd["shell"](Lk, N, Lk / 2, a0)[0]
            PARTS[key] = F / FA[fo]; save()
        FD[key] = PARTS[key]
        say("D1-style FD all-space", key, f"{FD[key]:.6f}", f"[{time.time() - t0:.0f} s]")
OUT["fd_ladder_signed"] = FD
OUT["K2"] = {fo: abs(FD[f"fd|{fo}|128"]) for fo in A0}
OUT["K2_pass"] = abs(OUT["K2"]["canonical"] - 0.004746699033971383) < 1e-5 and abs(OUT["K2"]["alt"] - 0.004858278613067227) < 1e-5
say("K2:", OUT["K2"], OUT["K2_pass"])

# ------------------------------------------------------------------ primary ladder (+ M1 on NMUT)
say("=== primary: analytic rho_ph, nested cubes to 12.8 Mpc")
for N in NLAD:
    for k in KCUBES:
        key = f"prim|{N}|{k}"
        if key in PARTS:
            continue
        L = 200 * KPC * 2**k
        o, m, mp = cube_sum(L, N, None if k == 0 else L / 2, N in NMUT)
        PARTS[key] = {"o6a": o, "m1": m if N in NMUT else None, "mph": mp}; save()
        say(key, {fo: f"{o[fo] / FA[fo]:+.3e}" for fo in A0}, f"[{time.time() - t0:.0f} s]")

def ladder(fo, kind, Ns, kmax=6, tail=True):
    res = {}
    for N in Ns:
        F = sum(PARTS[f"prim|{N}|{k}"][kind][fo] for k in range(kmax + 1))
        if tail:
            F -= SURF[fo][kmax]["FS_over_FA"] * FA[fo]           # F_tail(L) = -F_S(L)
        res[N] = F / (FA[fo] if kind == "o6a" else FA_b[fo])
    return res
def rule(R, Ns):
    n1, n2, n3 = Ns[-3:]
    r1, r2, r3 = R[n1], R[n2], R[n3]
    d1, d2 = r2 - r1, r3 - r2
    h1, h2, h3 = 1 / n1, 1 / n2, 1 / n3
    fit = None
    if d1 != 0 and d2 != 0 and np.sign(d1) == np.sign(d2):
        from scipy.optimize import brentq
        f = lambda p: (h1**p - h2**p) / (h2**p - h3**p) - d1 / d2
        try:
            p = brentq(f, 0.5, 6.0)
            Cc = d2 / (h3**p - h2**p); Rinf = r3 - Cc * h3**p
            fit = {"p": p, "R_inf": Rinf}
        except ValueError:
            fit = None
    if fit:
        Rinf = fit["R_inf"]; sig = max(abs(r3 - Rinf), abs(d2))
    else:
        Rinf = r3; sig = 3 * abs(d2)
    dist = abs(LINE - abs(r3))
    steps_ok = abs(d1) < 0.1 * dist and abs(d2) < 0.1 * dist
    return {"R": {str(n): R[n] for n in R}, "fit": fit, "R_inf": Rinf, "sigma": sig, "steps": [d1, d2],
            "dist_to_line": dist, "steps_ok": bool(steps_ok)}
def word(r, box_ok, controls_ok=True):
    if not controls_ok:
        return "NOT EVALUABLE"
    if not (r["steps_ok"] and box_ok):
        return "NOT CONVERGED"
    if abs(r["R_inf"]) + r["sigma"] < LINE:
        return "SURVIVES"
    if abs(r["R_inf"]) - r["sigma"] > LINE:
        return "CLOSED"
    return "NOT CONVERGED"

say("=== words")
WORDS = {}
ctrl_ok = OUT["K1_pass"] and OUT["K2_pass"] and OUT["K3_pass"] and OUT["K5_pass"]
Nfin = NLAD[-1]
for fo in A0:
    R = ladder(fo, "o6a", NLAD)
    r = rule(R, NLAD)
    box = {200 * 2**km: ladder(fo, "o6a", [Nfin], kmax=km)[Nfin] for km in range(7)}
    spread = max(box[200 * 2**km] for km in range(2, 7)) - min(box[200 * 2**km] for km in range(2, 7))
    box_ok = spread < 0.1 * r["dist_to_line"]
    vol200 = PARTS[f"prim|{Nfin}|0"]["o6a"][fo] / FA[fo]
    k6 = abs(vol200 - SURF[fo][0]["FS_over_FA"]) < 0.1 * r["dist_to_line"]
    w = word(r, box_ok and k6 and OUT["K4_pass"], ctrl_ok)
    # M1
    Rm = ladder(fo, "m1", NMUT, tail=False)
    rm = rule(Rm, NMUT)
    wm = word(rm, True, ctrl_ok)
    WORDS[fo] = {"O6a": w, "rule": r, "box_ladder_R6_at_Nmax": box, "box_spread": spread, "box_ok": bool(box_ok),
                 "K6_vol200": vol200, "K6_surface200": SURF[fo][0]["FS_over_FA"], "K6_pass": bool(k6),
                 "phantom_mass_12p8Mpc_over_MA": sum(PARTS[f"prim|{Nfin}|{k}"]["mph"][fo] for k in range(7)) / MA,
                 "M1_word": wm, "M1_rule": rm}
    say(fo, "O6a all-space ladder:", {n: f"{R[n]:+.3e}" for n in NLAD})
    say(fo, f"  R_inf = {r['R_inf']:+.3e} +- {r['sigma']:.1e}, fit {r['fit']}, steps {r['steps']}, box spread {spread:.1e}",
        f"K6 vol {vol200:+.4e} vs surf {SURF[fo][0]['FS_over_FA']:+.4e} -> WORD {w}")
    say(fo, "  M1 per-body ladder:", {n: f"{Rm[n]:+.4f}" for n in NMUT}, f"R_inf {rm['R_inf']:+.4f} -> {wm}")
OUT["words"] = WORDS
OUT["M1_bites"] = all(WORDS[fo]["M1_word"] == "CLOSED" for fo in A0)
OUT["controls_ok"] = ctrl_ok
OUT["runtime_s"] = time.time() - t0
if not QUICK:
    json.dump(OUT, open(os.path.join(HERE, "o6c1.json"), "w"), indent=1, default=str)
say("controls:", {k: OUT[k] for k in ("K1_pass", "K2_pass", "K3_pass", "K4_pass", "K5_pass")}, " M1 bites:", OUT["M1_bites"])
sys.exit(0 if OUT["M1_bites"] else 1)
