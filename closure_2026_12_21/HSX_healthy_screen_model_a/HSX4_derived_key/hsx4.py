#!/usr/bin/env python3
"""HSX4 main part: a derived external-field key for model A (CANDIDATES.md). Reads hsx4_field.json (run hsx4_field.py first).
    nice -n 10 python3 -B hsx4.py              -> hsx4.out
    MUTATE=1 nice -n 10 python3 -B hsx4.py     -> hsx4_MUTATE.out (K-a2's smoothing removed: its word must change, exit non-zero)
Record code copied, not edited: SHO25's sun(), flux, smoothing and Pal 4 machinery (which itself execs PAL1 and P4R1 read-only).
Information only. No gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import os, sys, json, math, io, contextlib, time, resource
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.special import erf
import sympy as sp
np.seterr(all="ignore")
T0 = time.time()
MUT = os.environ.get("MUTATE") == "1"; TAG = "_MUTATE" if MUT else ""
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
rel = lambda p: os.path.join(REPO, p)
OUT, FAILS, WORD = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg):
    P(f"{'PASS' if ok else 'FAIL'} {name}: {msg}")
    if not ok: FAILS.append(name)
    return ok
def gate(kid, name, ok, msg):
    """K-a2 is the lane's binding candidate (CANDIDATES: MUTATE acts on it); the others are graded and printed, not asserted"""
    if kid == "K-a2": return check(name, ok, msg)
    P(f"INFO {name}: {'met' if ok else 'NOT MET'}: {msg}"); return ok
FOOT = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G, MS, AU, PC, KPC, C, HBARC_EVM = 6.6743e-11, 1.98892e30, 1.495978707e11, 3.0856775814913673e16, 3.0856775814913673e19, 2.99792458e8, 1.973269804e-7
KAU = 1e3 * AU; PARK = 5.2e-27; PLAN = {"Earth": (1.0, 8.6e-15), "Mars": (1.524, 1.40e-15), "Saturn": (9.58, 6.9e-15)}
GEXT_G1, GPRI, GCAS = 1.778e-10, 1.9e-10, 2.32e-10
LLO = {"canonical": 6.978, "alt": 7.234}; LHI_PC = 30.0; XC_A = 0.12
SHO31 = {"canonical": dict(Q2=1.690e-27, sat=0.902, S4=1.1631, EXT=1.1672), "alt": dict(Q2=1.775e-27, sat=0.988, S4=1.2194, EXT=1.1975)}
FLD = json.load(open(os.path.join(HERE, "hsx4_field.json")))
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / np.maximum(y, 1e-300))
eta_of = lambda g, a0: (g / a0) ** 2 / (1 + g / a0)
lam_y = lambda y: -(1 / y) / (2 * math.sqrt(0.25 + 1 / y))        # y nu'(y)
def h_sw(X, xc): return np.exp(-(np.asarray(X, float) / xc) ** 2)
def ell2(X, f, xc=XC_A, lhi_pc=LHI_PC): llo = LLO[f] * KAU; lhi = lhi_pc * PC; return llo ** 2 + (lhi ** 2 - llo ** 2) * h_sw(X, xc)
def dl2(X, llo, lhi, xc): return (lhi ** 2 - llo ** 2) * (-2 * np.asarray(X, float) / xc ** 2) * h_sw(X, xc)
def d2l2(X, llo, lhi, xc): X = np.asarray(X, float); return (lhi ** 2 - llo ** 2) * (4 * X ** 2 / xc ** 4 - 2 / xc ** 2) * h_sw(X, xc)
P(f"HSX4{' MUTATE (K-a2 key not smoothed)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41, L* FITTED; no gate word moves")

# ------------------------------------------------------------------ SHO25 solver pieces (copied verbatim)
MU, WMU = np.polynomial.legendre.leggauss(96); ST = np.sqrt(1 - MU ** 2)
def mG(t):
    t = np.asarray(t, float); return np.where(t < 1e-2, math.sqrt(2 / math.pi) * (t ** 3 / 3 - t ** 5 / 10), erf(t / math.sqrt(2)) - math.sqrt(2 / math.pi) * t * np.exp(-t * t / 2))
def flux(x, mass, eta):
    gr = -(mass / x ** 2)[:, None] + eta * MU[None, :]; gt = -eta * ST[None, :] * np.ones_like(gr); n = nu(np.hypot(gr, gt)); ne = float(nu(eta)) if eta > 0 else 1.0
    return (n - 1) * gr - (ne - 1) * eta * MU[None, :], (n - 1) * gt + (ne - 1) * eta * ST[None, :]
def shells(r, a, xi):
    r, a = r[:, None], a[None, :]; s = math.sqrt(2) * xi
    return 0.5 * (erf((r - a) / s) + erf((r + a) / s)) - xi / (a * math.sqrt(2 * math.pi)) * (np.exp(-(r - a) ** 2 / (2 * xi * xi)) - np.exp(-(r + a) ** 2 / (2 * xi * xi)))
def smooth_mass(x, m, xi, xo=None):
    xo = x if xo is None else xo; am = np.sqrt(x[1:] * x[:-1]); return m[0] * mG(xo / xi) + shells(xo, am, xi) @ np.diff(m)
def center(x, Fr, Ft, xi):
    t = x / xi; Gk = (2 * math.pi * xi * xi) ** -1.5 * np.exp(-t * t / 2); p = np.where(t < 1e-2, (2 * math.pi * xi * xi) ** -1.5 * (1 / 3 - t * t / 10), mG(t) / (4 * math.pi * x ** 3))
    B = np.where(t < 1e-2, -(2 * math.pi * xi * xi) ** -1.5 * t * t / 5, Gk - 3 * p); dG = -x / xi ** 2 * Gk; dA = B / x; dB = dG - 3 * B / x
    vol = 2 * math.pi * x ** 3; du = math.log(x[1] / x[0])
    tr = np.sum((Fr @ WMU) * dG * vol) * du
    zz = np.sum(((Fr * (dA[:, None] + dB[:, None] * MU[None, :] ** 2) + Ft * (-2 * B / x)[:, None] * MU[None, :] * ST[None, :]) @ WMU) * vol) * du
    return tr, zz
X = np.geomspace(1e-5, 1e5, 2001)
def sun(f, gext, lkau):
    a0 = A0[f]; rM = math.sqrt(G * MS / a0); xi = lkau * KAU / rM; Fr, Ft = flux(X, mG(X / xi), eta_of(gext, a0)); tr, zz = center(X, Fr, Ft, xi)
    Q2 = 1.5 * abs(zz - tr / 3) * a0 / rM; return Q2 / PARK, {k: abs(tr) / 3 * (r * AU / rM) * a0 / line for k, (r, line) in PLAN.items()}
def boost(f, M, sep, lkau, gext=GPRI):
    a0 = A0[f]; rM = math.sqrt(G * M * MS / a0); xi = lkau * KAU / rM; Fr, _ = flux(X, mG(X / xi), eta_of(gext, a0)); m = -X ** 2 * (Fr @ WMU) / 2
    return smooth_mass(X, m, xi, np.asarray(sep, float) * KAU / rM)
SEP = np.array([2, 5, 10, 20, 30.0])
def pick(tb, xc):
    """the row of a table keyed by X_c with the smallest X_c >= xc (leakage grows with X_c, so this is an upper bound); the largest row if none"""
    ks = sorted(tb, key=float); up = [k for k in ks if float(k) >= xc - 1e-9]; k = up[0] if up else ks[-1]; return float(k), tb[k]

# =========================================================================================== 1. keys at the points
P("\n== 1. The key at the points that matter (in a0). Model A: Newtonian external field smoothed over 1 kpc")
NAT = {f: math.sqrt(G * MS / A0[f]) for f in FOOT}
KEYS = {}
for f in FOOT:
    a0 = A0[f]; xi = LLO[f] * KAU / NAT[f]; ownmax = 0.2141 / xi ** 2      # largest field of 1 Msun smoothed at l_lo (max of mG(t)/t^2 = 0.2141), in a0
    KEYS[f] = {}
    for fk, g in (("1.778", GEXT_G1), ("1.90", GPRI), ("2.32", GCAS)):
        e, et = eta_of(g, a0), g / a0; Ka1 = FLD[f][fk]
        KEYS[f][fk] = {"model A": (e, e), "C0": (0.0, None), "K-a0": (0.0, None), "K-a1": (Ka1["Ka1_Xmin"], Ka1["Ka1_Xmax"]), "K-a2": (et, et), "K-c": (e, e)}
        P(f"[{f}] Sun at {fk}e-10: model A {e:.3f}; C0 raw Newtonian 0 at the saddle {1 / math.sqrt(e) * NAT[f] / KAU:.2f} kAU from the Sun; K-a0 raw clock 0 at "
          f"{1 / math.sqrt(et) * NAT[f] / KAU:.2f} kAU; K-a1 {Ka1['Ka1_Xmin']:.3f} to {Ka1['Ka1_Xmax']:.3f} (no saddle: largest smoothed own field {ownmax:.3f} < {et:.3f}); K-a2 {et:.3f}; K-c {e:.3f}")
    for M in (1.0, 2.5):
        et = GPRI / a0; KEYS[f][f"bin{M}"] = (et - M * ownmax, et + M * ownmax)
        P(f"[{f}] binary of {M} Msun at 1.90e-10: K-a1 key dips to {et - M * ownmax:.3f} near the pair (point-mass bound); K-a2 {et:.3f}; model A {eta_of(GPRI, a0):.3f}")
for f in FOOT:
    p4 = FLD[f]["Pal 4"]
    P(f"[{f}] Pal 4 (E_mid, Ups 1.6, inside 2 r_h): model A {p4['eta']:.4f}; C0 raw {p4['X_C0 raw Newtonian'][0]:.4f}-{p4['X_C0 raw Newtonian'][1]:.4f}; "
      f"K-a0 raw clock {p4['X_K-a0 raw clock'][0]:.4f}-{p4['X_K-a0 raw clock'][1]:.4f}; K-a2 {p4['X_K-a2 clock at l_hi'][0]:.4f}-{p4['X_K-a2 clock at l_hi'][1]:.4f}")
P("Web: model A reads 0.010 / 0.008. A clock that falls freely on the linear web (FMC2) has A = 0, so K-a reads 0; with SHO30's lambda the clock rests and K-a reads "
  "0.010 / 0.008. Every reading is far below any X_c used here, so the length on the web is l_hi for every key, as in model A")

# =========================================================================================== 2. X_c rule (CANDIDATES item 2)
P("\n== 2. X_c by the frozen rule: hi from the Sun (length moves < 0.1 per cent), lo from Pal 4 (switch >= 90 per cent open, worst cell)")
PS = open(rel("closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py")).read(); RS = open(rel("closure_2026_12_08/P4R1_pal4_robustness/p4r1.py")).read()
argv = sys.argv; sys.argv = [argv[0]]
ns = {"__file__": rel("closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py"), "__name__": "slice"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(PS[:PS.index("# ------------------------------------------------------------------ K2 Newton limit")], ns); ns["UPSG"] = np.geomspace(0.1, 8.0, 15)
    exec(PS[PS.index("# ------------------------------------------------------------------ binaries and likelihoods"):PS.index("# ------------------------------------------------------------------ words")], ns)
    rs = {"np": np, "math": math, "json": json, "os": os, "time": time, "HERE": rel("closure_2026_12_08/P4R1_pal4_robustness"), "REPO": REPO, "T0": T0, "MUTATE": False, "ns": ns, "P": lambda *a: None,
          "PAL1DIR": rel("closure_2026_12_07/PAL1_outer_halo_globulars"), "PAL1CHK": {"K0": {"value": "0"}}, "CHK": {}, "check": lambda *a: None}
    a = RS.index("np_ = np; G, Msun"); exec(RS[a:RS.index("# ------------------------------------------------------------------ K0: PAL1 reproduced")], rs)
sys.argv = argv
P4J = json.load(open(rel("closure_2026_12_08/P4R1_pal4_robustness/p4r1.json"))); rf = ns["GR"].re[1:-1]; UPSG = ns["UPSG"]; Gp, Mp, PCp, kpcp = ns["G"], ns["Msun"], ns["PC"], ns["kpc"]
Rg = np.geomspace(1e-3, 1e4, 420)
from functools import lru_cache
@lru_cache(maxsize=12)
def sm(xi):
    """SHO25's smoothing matrices; cache kept small (an unbounded cache reached 6.8 GB in the first run, DEPARTURES)"""
    am = np.sqrt(Rg[1:] * Rg[:-1]); return (shells(Rg, am, xi), mG(Rg / xi))
def internal_total(f, ek, n, s, ups):
    """model A's internal total field (Newton + phantom, spherical average, in a0) of the cluster on Rg (units am), and Rg's scale am"""
    g = ns["GC"][n]; a0 = A0[f]; am = s * g["rhl"] * PCp; eta = eta_of(float(ns["g_of"](f, ek, g["RGC"] * kpcp)), a0)
    lp = math.sqrt(float(ell2(eta, f))) / PC; y = Gp * ups * g["LV"] * Mp / (am * am * a0); m = y * Rg ** 3 / (1 + Rg ** 2) ** 1.5
    W, w0 = sm(round(lp * PC / am, 9)); mk = m[0] * w0 + W @ np.diff(m); Fr, _ = flux(Rg, mk, eta); ph = -Rg ** 2 * (Fr @ WMU) / 2; ph = ph[0] * w0 + W @ np.diff(ph)
    return m + ph, am
def key_cluster(f, ek, n, s, ups, kid, br, xc, lhi_pc):
    """the key value at a cluster for key kid; br 'lo' = centre (no own field), 'hi' = largest inside 2 half-light radii"""
    g = ns["GC"][n]; a0 = A0[f]; gext = float(ns["g_of"](f, ek, g["RGC"] * kpcp)); et = gext / a0
    if kid in ("model A", "K-c"): return eta_of(gext, a0)
    if br == "lo": return et
    mt, am = internal_total(f, ek, n, s, ups); inside = Rg <= 2 * g["rhl"] * PCp / am
    if kid == "K-a2" and not MUT:
        W, w0 = sm(round(lhi_pc * PC / am, 9)); ms = mt[0] * w0 + W @ np.diff(mt); return et + float(np.max(np.abs(ms / Rg ** 2)[inside]))
    if kid == "K-a1":                                                          # fixed point of l -> key(l) -> l, from both ends
        res = []
        for l0 in (lhi_pc, LLO[f] * KAU / PC):
            l_ = l0
            for _ in range(40):
                if l_ * PC / am < 1e-3: k_ = et + float(np.max(np.abs(mt / Rg ** 2)[inside]))
                else: W, w0 = sm(round(l_ * PC / am, 9)); ms = mt[0] * w0 + W @ np.diff(mt); k_ = et + float(np.max(np.abs(ms / Rg ** 2)[inside]))
                l_new = math.sqrt(float(ell2(k_, f, xc, lhi_pc))) / PC
                if abs(l_new / l_ - 1) < 1e-6: break
                l_ = l_new
            res.append((k_, l_))
        KA1FP.append((f, ek, n, s, ups, res)); return res[0][0]
    return et + float(np.max(np.abs(mt / Rg ** 2)[inside]))                  # raw keys (K-a0, and K-a2 under MUTATE)
KA1FP = []
XCK, LHIK = {}, {}
for f in FOOT:
    a0 = A0[f]; XCK[f], LHIK[f] = {}, {}
    hiS = {"K-a1": FLD[f]["1.778"]["Ka1_Xmin"], "K-a2": (0.0 if MUT else GEXT_G1 / a0), "K-a0": 0.0, "C0": 0.0}
    for kid in ("C0", "K-a0", "K-a1", "K-a2"):
        hi = hiS[kid] / math.sqrt(math.log((LHI_PC * PC / (LLO[f] * KAU)) ** 2 / 2e-3))
        worst = max(key_cluster(f, ek, "Pal 4", 1.0, 1.6, kid, "hi", max(hi, 1e-3), LHI_PC) for ek in ("E_lo", "E_mid", "E_hi")); lo = worst / math.sqrt(-math.log(0.9))
        if hi <= 0: XCK[f][kid] = None; LHIK[f][kid] = None; P(f"[{f}] {kid}: hi = 0 (the key reaches 0 at the Sun's saddle): NO X_c keeps the Sun's length while opening Pal 4"); continue
        if lo <= hi: xc = math.sqrt(lo * hi); lhi_pc = LHI_PC; how = "window open, X_c = sqrt(lo hi)"
        else:
            xc = hi; worstx = worst; frac = float(h_sw(worstx, xc)); lhi_pc = math.sqrt(((30 * PC) ** 2 - (LLO[f] * KAU) ** 2) / frac + (LLO[f] * KAU) ** 2) / PC
            how = f"window EMPTY: X_c = hi and l_hi refitted to {lhi_pc:.1f} pc so the worst cell reads 30 pc (FITTED)"
        XCK[f][kid] = xc; LHIK[f][kid] = lhi_pc
        P(f"[{f}] {kid}: Sun key {hiS[kid]:.3f} -> hi {hi:.4f}; Pal 4 worst key {worst:.4f} -> lo {lo:.4f}; {how}; X_c {xc:.4f}, l_hi {lhi_pc:.1f} pc")
    XCK[f]["model A"] = XC_A; XCK[f]["K-c"] = XC_A; LHIK[f]["model A"] = LHIK[f]["K-c"] = LHI_PC

# =========================================================================================== 3. static lines at the Sun and the binaries
P("\n== 3. G1, G3 at the gate's field 1.778e-10 and G2's boost shift at 1.90e-10, with each key's leakage into the length")
STAT = {}
for f in FOOT:
    for kid in ("K-a1", "K-a2", "K-c"):
        xc, lh = XCK[f].get(kid), LHIK[f].get(kid)
        if xc is None: continue
        ks = KEYS[f]["1.778"][kid][0]; le = math.sqrt(float(ell2(ks, f, xc, lh))) / KAU
        q2, pl = sun(f, GEXT_G1, le)
        kb = {"K-a1": min(KEYS[f]["bin2.5"][0], KEYS[f]["1.90"]["K-a1"][0]), "K-a2": KEYS[f]["1.90"]["K-a2"][0], "K-c": KEYS[f]["1.90"]["K-c"][0]}[kid]
        lb = math.sqrt(float(ell2(kb, f, xc, lh))) / KAU; dsh = max(float(np.max(np.abs(boost(f, M, SEP, lb) - boost(f, M, SEP, LLO[f])))) for M in (0.5, 2.5))
        STAT[(f, kid)] = (q2, pl, le, lb, dsh)
        P(f"[{f}] {kid}: length at the Sun {le:.6f} kAU (model A {LLO[f]}); Q2 {q2 * PARK:.3e} s^-2, Saturn {pl['Saturn']:.3f}, Mars {pl['Mars']:.3f}; "
          f"length where the key is lowest near a binary {lb:.4f} kAU, boost shift (upper bracket, that length everywhere) {dsh:.1e}")
        gate(kid, f"G1_{kid}_{f}", q2 <= 1, f"Q2 {q2 * PARK:.2e} (line 5.2e-27)")
        gate(kid, f"G3_{kid}_{f}", max(pl.values()) <= 1, f"worst planet {max(pl.values()):.3f} of its line")
        g2ok = dsh < 1e-3
        P(f"{'PASS' if g2ok else 'OPEN'} G2_{kid}_{f}: boost shift {dsh:.1e} {'< 1e-3: the record values carry (SHO31: ' + str(SHO31[f]['S4']) + ' / ' + str(SHO31[f]['EXT']) + ' at 1.90)' if g2ok else '>= 1e-3 in the upper bracket: G2 not decided here'}")
        STAT[(f, kid, "G2")] = g2ok

# =========================================================================================== 4. G6, Pal 4 with P4R1's likelihood, each cell at its own length
P("\n== 4. G6 with P4R1's likelihood; each P4R1 cell and each mass-to-light value at its own length; brackets lo (centre) and hi (largest key inside 2 r_h)")
def sigma_tab2(f, ek, n, s, kid, br):
    g = ns["GC"][n]; a0 = A0[f]; am = s * g["rhl"] * PCp; unit = math.sqrt(a0 * am) / 1e3; Rb = g["Rbin_pc"] / (s * g["rhl"]); eta = eta_of(float(ns["g_of"](f, ek, g["RGC"] * kpcp)), a0)
    out, ls = [], []
    for ups in UPSG:
        k_ = key_cluster(f, ek, n, s, ups, kid, br, XCK[f][kid], LHIK[f][kid]); lp = math.sqrt(float(ell2(k_, f, XCK[f][kid], LHIK[f][kid]))) / PC; ls.append(lp)
        y = Gp * ups * g["LV"] * Mp / (am * am * a0); m = y * Rg ** 3 / (1 + Rg ** 2) ** 1.5
        W, w0 = sm(round(lp * PC / am, 9)); mk = m[0] * w0 + W @ np.diff(m)
        Fr, _ = flux(Rg, mk, eta); ph = -Rg ** 2 * (Fr @ WMU) / 2; ph = ph[0] * w0 + W @ np.diff(ph)
        gt = np.interp(np.log(rf), np.log(Rg), (m + ph) / Rg ** 2); out.append(ns["jeans_t"](rf, gt, [Rb], 1 / s)[0][0])
    return np.sqrt(np.array(out)) * unit, ls
def ml_fast(vv, e):
    s2 = np.maximum(vv.var(axis=1) - (e ** 2).mean(axis=1), 1e-4)
    for _ in range(200):
        wt = 1.0 / (s2[:, None] + e ** 2); mu = (wt * vv).sum(1) / wt.sum(1); n2 = np.maximum(((wt ** 2) * ((vv - mu[:, None]) ** 2 - e ** 2)).sum(1) / (wt ** 2).sum(1), 1e-4)
        d_ = np.max(np.abs(n2 / s2 - 1)); s2 = n2
        if d_ < 1e-5: break
    return np.sqrt(s2)
ns["ml_sigma"] = ml_fast; G6 = {}
for f in FOOT:
    cells = {k: v["cfg"] for k, v in P4J["results"][f]["cells"].items() if v["justified"]}
    for ki, kid in enumerate(("model A", "K-a1", "K-a2", "K-c")):
        if XCK[f].get(kid) is None: continue
        for bi, br in enumerate(("lo", "hi")):
            code = 7000 + 10 * ki + bi; lrange = []
            for ek in ("E_lo", "E_mid", "E_hi"):
                for n in ("Pal 4", "NGC 2419"):
                    for s in (1.0, 1.3):
                        tab, ls = sigma_tab2(f, ek, n, s, kid, br); rs["TABS"][rs["tkey"](f, ek, n, s)][f"{code}"] = tab.tolist()
                        if n == "Pal 4": lrange += ls
            r = {k: rs["cell"](f, code, c, need_p=k in ("central", "corner")) for k, c in cells.items()}; c = r["central"]; k = r["corner"]; bad = [q for q, v in r.items() if v["d100"] >= 384]
            G6[(f, kid, br)] = dict(central=c, corner=k, bad=bad, l=(min(lrange), max(lrange)))
            P(f"[{f}] {kid:7s} {br}: Pal 4 length {min(lrange):.1f}-{max(lrange):.1f} pc | central Delta {c['Delta']:+6.2f}, p {c['p_R']:.3f}, sigma {c['sig_R']:.2f} {c['word']} | "
              f"corner Delta {k['Delta']:+6.2f}, p {k['p_R']:.3f} {k['word']} | cells rejecting {len(bad)}/{len(r)}")
        ok = all(G6[(f, kid, b)]["central"]["word"] != "NEWTON PREFERRED" and G6[(f, kid, b)]["central"]["p_R"] >= 0.05 and G6[(f, kid, b)]["corner"]["word"] != "NEWTON PREFERRED" for b in ("lo", "hi"))
        G6[(f, kid)] = ok
        if kid == "model A": check(f"G6_modelA_control_{f}", abs(G6[(f, kid, 'lo')]["central"]["Delta"] - {"canonical": 1.42, "alt": 1.59}[f]) < 0.05, f"model A reproduces SHO25's central Delta ({G6[(f, kid, 'lo')]['central']['Delta']:+.2f})")
        else: gate(kid, f"G6_{kid}_{f}", ok, f"both brackets: central p >= 0.05 and not NEWTON PREFERRED, corner not NEWTON PREFERRED")
if KA1FP:
    split = [r for r in KA1FP if abs(r[5][0][1] / r[5][1][1] - 1) > 1e-3]
    P(f"K-a1 fixed point at the clusters: {len(KA1FP)} cases, started from l_hi and from l_lo; {len(split)} end at different lengths (more than one solution)")
    WORD["Ka1_multi"] = len(split)
    for r in split[:6]: P(f"  [{r[0]}] {r[1]} {r[2]} s {r[3]} Ups {r[4]:.2f}: from l_hi -> key {r[5][0][0]:.4f}, length {r[5][0][1]:.2f} pc; from l_lo -> key {r[5][1][0]:.4f}, length {r[5][1][1]:.3f} pc")
P("G10a: every key gives a length between l_lo and l_hi (refitted values included, all <= 100 pc) in every galaxy; SHO25's scan passes G10a for any length up to 100 pc "
  "(0.0595 / 0.0592 at 100 pc, line 0.0660): carried, both footings")
for f in FOOT: check(f"G10a_carry_{f}", all(v is None or v <= 100 for v in LHIK[f].values()), f"largest l_hi {max(v for v in LHIK[f].values() if v):.1f} pc <= 100")

# =========================================================================================== 5. A2's mechanism (from hsx4_field.json)
P("\n== 5. The key's own variation as a source (A2's mechanism), Sun in its field; extra Q2 over Park's line, quadrupole pull at Saturn over its line")
A2W = {}
for f in FOOT:
    for fk in ("1.778", "1.90", "2.32"):
        a2 = FLD[f][fk]["A2"]; lin, sat = a2["C0|0.12|linear"], a2["C0|0.12|saturated"]
        P(f"[{f}] {fk}e-10 C0 (no smoothing, X_c 0.12): linear {lin[0]:.2e} / {lin[1]:.2e}; saturated {sat[0]:.2e} / {sat[1]:.2e}")
        if fk == "1.778":
            check(f"C0_control_{f}", max(lin[0], sat[0]) >= 0.1 or max(lin[1], sat[1]) >= 0.1, "an unsmoothed key brings back an extra pull (frozen line: >= 0.1 x Park or 0.1 of a planet line in either bracket)")
            A2W[(f, "C0")] = (lin, sat)
        rowsK = [k for k in a2 if k.startswith("K-a0") and k.endswith("saturated")]
        P(f"[{f}] {fk}e-10 K-a0 (raw clock key), saturated, by X_c: " + "; ".join(f"{k.split('|')[1]}: {a2[k][0]:.2e} / {a2[k][1]:.2e}" for k in rowsK))
        ka1 = FLD[f][fk]["Ka1"]; xc = XCK[f]["K-a1"]
        if xc is not None:
            row, v = pick(ka1, xc)
            P(f"[{f}] {fk}e-10 K-a1 at X_c {xc:.3f} (table row {row:.2f}, an upper bound): length squared up by {v['dl2max']:.1e}; extra Q2 / Park {v['Q2']:.1e}, Saturn {v['sat']:.1e}")
            A2W[(f, "K-a1", fk)] = v
    # K-a2 at the Sun: key uniform; SHO25's dipole bound G p / L^4 with L = l_hi, p = |Int s dl2/dX| / a0
    for kid in ("K-a2", "K-c"):
        xc, lh = XCK[f].get(kid), LHIK[f].get(kid)
        if xc is None: continue
        a0 = A0[f]; rM = NAT[f]; xi = LLO[f] * KAU / rM; ks = KEYS[f]["1.778"][kid][0]; Ls = lh * PC if kid == "K-a2" else KPC
        sl = abs(float(dl2(ks, LLO[f] * KAU, lh * PC, xc))) / (LLO[f] * KAU) ** 2                         # d ln l^2 / dX at the Sun
        p = abs(FLD[f]["1.778"]["int_s_l2"]) * MS * a0 * rM * sl / a0                                         # kg m
        q2 = G * p / Ls ** 4 / PARK; pull = G * p * 0.266 / Ls ** 3
        P(f"[{f}] {kid}: slope d ln l^2/dX at the Sun {sl:.1e}; extra Q2 / Park at most {q2:.1e}, uniform pull {pull:.1e} m/s^2")
        A2W[(f, kid)] = q2

# =========================================================================================== 6. health
P("\n== 6. Health at linear order")
P("Degrees of freedom. K-a0, K-a1, K-a2: A = grad ln N and K act on the clock's leaves; neither has a time derivative, so the key adds no field and no mode (SFR1 D3 carries). "
  "K-c: psi with a time derivative is one more field, a massive scalar; without one it is a constraint and the theory is model A with a Yukawa smoothing. K-b: no new field.")
# 6a. uniform background: s = 0, only the cross term; derived here
Xs, F, Sx, c2, L2r, Mk = sp.symbols("X0 F S c2 l2p_over_l2 Mk", real=True)
cross = -2 * Xs * c2 * Mk * F * (1 - F) * Sx * L2r / (1 + Mk * F ** 2)
P(f"Uniform field (s = 0 there): the only key term at second order is the cross term (first-order s times first-order length). Ratio to the khronon's own gradient term: {cross}")
P("  with c2 = cos^2 of the angle between k and the field, Mk = (nu - 1) + c2 y nu'(y) > 0, F the filter, S <= 1 the key's own smoothing, l2p_over_l2 = (dl^2/dX)/l^2 < 0 (the switch falls)")
for f in FOOT:
    rows = []; CROSS = []
    for nm, X0 in (("web", 0.010 if f == "canonical" else 0.008), ("Sun 1.778", GEXT_G1 / A0[f]), ("Sun 2.32", GCAS / A0[f])):
        for kid in ("K-a2", "K-c", "model A"):
            xc, lh = XCK[f].get(kid), LHIK[f].get(kid)
            if xc is None: continue
            r_ = float(dl2(X0, LLO[f] * KAU, lh * PC, xc) / ell2(X0, f, xc, lh)); best = 0.0; worst = 0.0
            for cc in np.linspace(0, 1, 21):
                mk = float(nu(X0)) - 1 + cc * lam_y(X0)
                for FF in np.linspace(0, 1, 101):
                    val = -2 * X0 * cc * mk * FF * (1 - FF) * 1.0 * r_ / (1 + mk * FF ** 2); best = max(best, val); worst = min(worst, val)
            rows.append(f"{nm} {kid} {best:+.2e}"); CROSS.append(worst)
    P(f"[{f}] largest cross-term ratio (S = 1, the bound): " + "; ".join(rows) + " (positive: it adds stiffness)")
    check(f"uniform_cross_sign_{f}", min(CROSS) >= 0, f"smallest cross-term ratio on the grid {min(CROSS):+.1e}: never negative on a uniform field (Lean: cross_nonneg)")
# 6b. curved backgrounds: R = 4 pi s l2''/a0^2 (along the key) and 4 pi s l2'/(X a0^2) (across), averaged over the key's smoothing
P("Curved backgrounds. R along / across the key; a key read off the lapse needs 1 + R F_S^2 > 0; a key read off the khronon needs w F^2 + R F_S^2 > 0 (F -> 0 at short waves)")
HEALTH = {}
for f in FOOT:
    a0 = A0[f]; xi = LLO[f] * KAU / NAT[f]
    for kid in ("C0", "K-a0", "K-a1", "K-a2", "K-c", "model A"):
        xc, lh = XCK[f].get(kid), LHIK[f].get(kid); rmin, rmax, where = 0.0, 0.0, []
        for fk in ("1.778", "1.90", "2.32"):                                                     # B2 and the gate's field
            d = FLD[f][fk]
            if kid == "C0" or (kid == "K-a2" and MUT) or kid == "K-a0":
                key = "R_C0" if kid == "C0" else "R_K-a0"; v = d[key]                                  # raw keys, local (X_c 0.12 for C0, 0.35 for K-a0 as tabulated)
                lo_, hi_ = min(v[0], v[2]), max(v[1], v[3])
            elif kid == "K-a1":
                v = pick(d["Ka1"], xc)[1]["R"]
                lo_, hi_ = min(v[0], v[2]), max(v[1], v[3])
            else:
                ks = KEYS[f][fk][kid][0]; eps = d["eps_local_max"] / xi ** 2      # 4 pi max|s| (natural units)
                amp = max(abs(float(d2l2(ks, xi, lh * PC / NAT[f], xc))), abs(float(dl2(ks, xi, lh * PC / NAT[f], xc))) / ks) * eps
                lo_, hi_ = -amp, amp                                                                    # local bound; the key's smoothing only lowers it
            rmin, rmax = min(rmin, lo_), max(rmax, hi_); where.append(f"Sun {fk}: {lo_:+.1e}..{hi_:+.1e}")
        p4 = FLD[f]["Pal 4"]["R"]
        def p4row(name, xcq, LS):
            ks_ = [k for k in p4 if k.startswith(name + "|") and k.endswith("|" + LS)]
            if not ks_: return None
            best = min(ks_, key=lambda k: abs(float(k.split("|")[1]) - xcq)); v = p4[best]; return min(v[0], v[2]), max(v[1], v[3]), best
        if kid == "C0": r4 = p4row("C0 raw Newtonian", 0.12, "raw")
        elif kid == "K-a0": r4 = p4row("K-a0 raw clock", 0.35, "raw")
        elif kid in ("K-a1", "K-a2"): r4 = p4row("K-a2 clock at l_hi", xc or 0.35, "raw" if (MUT and kid == "K-a2") else "l_hi")
        else: r4 = p4row("C0 raw Newtonian", 0.12, "1 kpc") if kid == "model A" else p4row("C0 raw Newtonian", 0.12, "raw")
        if r4: rmin, rmax = min(rmin, r4[0]), max(rmax, r4[1]); where.append(f"Pal 4: {r4[0]:+.1e}..{r4[1]:+.1e} ({r4[2]})")
        HEALTH[(f, kid)] = (rmin, rmax)
        P(f"[{f}] {kid:7s}: R from {rmin:+.2e} to {rmax:+.2e} | " + "; ".join(where))
    # lines
    for kid in ("C0", "K-a0", "K-a1", "K-a2"):
        rmin = HEALTH[(f, kid)][0]; raw = kid in ("C0", "K-a0") or (kid == "K-a2" and MUT)
        if kid == "C0": ok = rmin >= 0                                                                # khronon key, F_S = 1: any R < 0 is a ghost at large k
        else: ok = 1 + rmin > 0                                                                       # lapse key
        HEALTH[(f, kid, "ok")] = ok
        gate(kid, f"H1_key_{kid}_{f}", ok,
              f"{'khronon' if kid == 'C0' else 'lapse'} key{' with no smoothing' if raw else ''}: smallest R {rmin:+.2e} -> " + ("no sign change of its sector" if ok else "its sector changes sign: ghost / loss of ellipticity"))
    # K-c: psi-sector needs eps^2 > -R_min of the raw psi key (key = |grad psi|, local in psi)
    P(f"[{f}] K-c: inside psi's own sector the key |grad psi| is local, so its R enters at every k against psi's stiffness eps^2 (section 8); at the Sun the switch is flat (X = {KEYS[f]['1.778']['K-c'][0]:.3f})")

# =========================================================================================== 7. K-b, the disformal matter metric
P("\n== 7. K-b: matter metric g~ = g + B u u, u the unit clock")
g4_ = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"g{min(i, j)}{max(i, j)}")); u4 = sp.Matrix(sp.symbols("u0:4")); v4 = sp.Matrix(sp.symbols("v0:4")); w4 = sp.Matrix(sp.symbols("w0:4")); Bs = sp.Symbol("B")
gt_ = g4_ + Bs * u4 * u4.T
diff = sp.expand((v4.T * gt_ * w4)[0] - (v4.T * g4_ * w4)[0] - Bs * (u4.T * v4)[0] * (u4.T * w4)[0])
check("Kb_leaf_metric", diff == 0, "g~(v, w) = g(v, w) + B (u.v)(u.w) identically (sympy, general g, u); on the leaves u.v = u.w = 0, so the leaf metric, the leaf Laplacian and the filter's length are unchanged")
P("  static weak limit: u = N dt, so g~_00 = -(1 + 2 Phi/c^2) + B N^2: matter feels the potential Phi - B c^2 / 2 (to first order); a function B(X) adds a force (c^2/2) B'(X) grad X, a new local "
  "potential, not a length. Light and gravitational waves: matter's cone changes by B, so |B| <= 1.4e-15 along GW170817's path (G4, line 7e-16 on |c_T/c - 1|)")
P("  K-b therefore cannot produce a length switch. A disformal potential shift is a different screen (outside model A); not pursued")

# =========================================================================================== 8. K-c numbers
P("\n== 8. K-c: the massive auxiliary psi, (lap - m^2) psi = -m^2 phi_N, from +-(eps^2 / 8 pi G)[|grad psi|^2 + m^2 (psi - phi)^2] (the static equation does not fix the sign)")
Ksym, msym = sp.symbols("k m", positive=True)
check("Kc_lowpass", sp.simplify(msym ** 2 / (Ksym ** 2 + msym ** 2) - sp.limit(msym ** 2 / (Ksym ** 2 + msym ** 2), Ksym, 0)) != 0 and sp.limit(msym ** 2 / (Ksym ** 2 + msym ** 2), Ksym, sp.oo) == 0,
      "psi_k = m^2/(k^2 + m^2) phi_k: a low-pass on the potential (1 at k -> 0, 0 at k -> infinity)")
for f in FOOT:
    a0 = A0[f]
    for Lm in (0.1, 1.0, 3.0):
        Lm_m = Lm * KPC; own = G * MS / (2 * Lm_m ** 2) / a0; own4 = G * 1.6 * ns["GC"]["Pal 4"]["LV"] * MS / (2 * Lm_m ** 2) / a0
        P(f"[{f}] 1/m = {Lm} kpc: the Sun's own psi-field {own:.1e} a0 (key at the Sun {KEYS[f]['1.778']['K-c'][0]:.3f}), Pal 4's {own4:.1e} a0 (key {FLD[f]['Pal 4']['eta']:.4f}); quanta of mass {HBARC_EVM / Lm_m:.1e} eV")
P("Newton's constant: psi enters what matter feels as +-eps^2 psi (varying phi); below 1/m psi is smooth (a uniform pull in the Solar System), above it psi -> phi, so G changes "
  "by the fraction eps^2 between scales below and above 1/m. The record's growth line (G14, 2 per cent at z = 2) bounds eps^2 (below)")
# growth bound: G_eff = (1 +- eps^2) G above 1/m; matter era D ~ a^p, p = (-1 + sqrt(1 + 24 (1 +- eps^2)))/4; from recombination (a = 1/1100) to z = 2 within 2 per cent
e2s = sp.Symbol("e2", positive=True); pexp = (-1 + sp.sqrt(1 + 24 * (1 - e2s))) / 4; dp = float(-sp.diff(pexp, e2s).subs(e2s, 0)); span = math.log(1100 / 3)
E2MAX = math.log(1 / 0.98) / (dp * span)
P(f"Growth: dp/d eps^2 = -{dp:.2f}, ln(a(z=2)/a_rec) = {span:.2f}: the 2 per cent line at z = 2 allows eps^2 <= {E2MAX:.1e} (matter-era estimate, information)")
for f in FOOT:
    p4d = FLD[f]["Pal 4"]; e4 = p4d["eta"]; d2 = float(d2l2(e4, p4d["llo"], p4d["lhi"], XC_A)); d1 = float(dl2(e4, p4d["llo"], p4d["lhi"], XC_A)) / e4
    cand = [4 * math.pi * sv * dv for sv in (p4d["s_min"], p4d["s_max"]) for dv in (d2, d1)]; Rmax = max(cand + [0.0]); Rmin = min(cand + [0.0])
    need_con, need_dyn = -Rmin, Rmax
    P(f"[{f}] K-c, psi a constraint (no time derivative; its gradient enters like the khronon's, + sign): needs eps^2 >= {need_con:.1e}; allowed <= {E2MAX:.1e}: window "
      f"{'open, factor ' + format(E2MAX / need_con, '.2f') if need_con < E2MAX else 'closed'} (Pal 4 only computed)")
    P(f"[{f}] K-c, psi a propagating massive scalar (standard signs: gradient and mass negative in L): the key's term makes omega^2 = k^2 (1 - R/eps^2) + m^2 c^2, "
      f"so eps^2 >= R_max = {need_dyn:.1e} is needed; allowed <= {E2MAX:.1e}: window {'open' if need_dyn < E2MAX else 'CLOSED'}")
    HEALTH[(f, "K-c", "win_con")] = need_con < E2MAX; HEALTH[(f, "K-c", "win_dyn")] = need_dyn < E2MAX; HEALTH[(f, "K-c", "need")] = (need_con, need_dyn)

# =========================================================================================== 9. moving bodies with the clock key
P("\n== 9. Moving bodies (K-a keys): the clock's acceleration seen by a moving source shifts by W r / (1 - W r), r = (2 + 3 lambda) v^2 / (lambda c^2) (SHO30's response)")
MB = {}
for (v, xf, lamv) in ((600e3, 0.01, 9.2e-4), (3000e3, 0.1, 8.1e-3)):
    W = float(nu(xf)) - 1; r = (2 + 3 * lamv) * (v / C) ** 2 / lamv; dX = W * r / (1 - W * r)
    for f in FOOT:
        xc = XCK[f]["K-a2"]
        if xc is None: continue
        dlnl2 = abs(float(dl2(xf, LLO[f] * KAU, LHIK[f]["K-a2"] * PC, xc) / ell2(xf, f, xc, LHIK[f]["K-a2"]))) * xf * dX
        MB[(v, f)] = (dX, dlnl2)
        P(f"[{f}] {v / 1e3:.0f} km/s in {xf} a0, lambda {lamv}: key shifts by {dX * 100:.1f} per cent; length squared by {dlnl2 * 100:.2f} per cent (a 30 pc filter; G10a moves < 0.003 dex for 20-100 pc)")

# =========================================================================================== 10. words
P("\n== 10. Words")
def w(kid):
    rows = []
    for f in FOOT:
        if kid in ("C0", "K-a0"): rows.append("NO-GO")
        elif kid == "K-b": rows.append("NO-GO")
        elif kid == "K-c": rows.append(("NOT EVALUABLE" if HEALTH[(f, "K-c", "win_con")] else "NO-GO") + " (constraint psi) / " + ("NOT EVALUABLE" if HEALTH[(f, "K-c", "win_dyn")] else "NO-GO") + " (propagating psi)")
        else:
            st = all(k in [x for x in FAILS] for k in []) or True
            okH = HEALTH[(f, kid, "ok")]; okS = (f"G1_{kid}_{f}" not in FAILS) and (f"G3_{kid}_{f}" not in FAILS) and G6.get((f, kid), False)
            rows.append("CONDITIONAL" if (okH and okS and STAT.get((f, kid, "G2"), False)) else ("NOT EVALUABLE" if okH and okS else "NO-GO"))
    return rows
for kid, der, cnt in (("C0", "derived (drops L_c)", "3 (no X_c works)"), ("K-a0", "derived", "3 (no X_c works)"), ("K-a1", "derived", "3"), ("K-a2", "derived", "3"),
                      ("K-b", "-", "-"), ("K-c", "NOT derived (m, eps added)", "5")):
    WORD[kid] = w(kid); P(f"{kid:5s}: canonical {WORD[kid][0]}, alt {WORD[kid][1]}; {der}; fitted/chosen numbers per footing {cnt} (model A 4, form B 3)")
check("K-a2_word_CONDITIONAL", WORD["K-a2"] == ["CONDITIONAL", "CONDITIONAL"], f"K-a2 reads {WORD['K-a2']}" + (" with its smoothing removed (MUTATE)" if MUT else ""))
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 3
check("resources", rss < 4, f"{rss:.2f} GB"); P(f"wall {time.time() - T0:.0f} s")
P(f"\n{len(FAILS)} FAIL {FAILS}")
open(os.path.join(HERE, f"hsx4{TAG}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAILS else 0)
