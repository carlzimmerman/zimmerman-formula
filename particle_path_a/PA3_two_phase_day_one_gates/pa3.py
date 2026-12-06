# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA3 (CRITERIA.md, sha256 in CRITERIA_SHA256.txt): a CLASS of phase rules for a two-phase dark medium on QX28's
phases, graded with PA2's graders (pa2_lib.py = byte-identical copy of PA2's pa2.py, blob 233562a07f).
Family D: condensed iff rho > C sigma^n (rho = TF density, reading A; rho = 0 never condensed); n = inf row: sigma key.
Family A: condensed iff g_N,all = G (1+R) M_b(<x) / x^2 < g_c.
    nice -n 17 python3 pa3.py   -> pa3.json / pa3.out
kappa = 1/2 and 5.41 FITTED; footings never pooled; POST HOC. Units kpc, Msun, km/s unless marked. 1 thread."""
import os, sys, json, math, hashlib, importlib.util
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pa2_lib as L
Q = L.Q; GK, R = L.GK, L.R
BANNER = L.BANNER
FEET = L.FEET
TWIN_MT4 = False

# ------------------------------------------------------------------ add g_N,all to every point (wrap PA2's rec)
_rec0 = L.rec
def _rec(cls, host, Mbt, rta, sol, Mb_fn, x, Mb_x, lgobs, a0k, **extra):
    d = _rec0(cls, host, Mbt, rta, sol, Mb_fn, x, Mb_x, lgobs, a0k, **extra)
    d["gN"] = GK * (1 + R) * Mb_x / x ** 2; d["gNb"] = GK * Mb_x / x ** 2; return d
L.rec = _rec


def hostkey(p):
    h = p["host"]
    return h.split("_f")[0] if p["cls"] == "GR" else h


def half_of(key):
    return "T" if hashlib.sha256(key.encode("utf-8")).hexdigest()[0] in "01234567" else "H"


def build(f):
    P = L.build(f)
    for p in P:
        if "gN" not in p:                                    # LE (point-mass radius) and C1 (reported only)
            p["gN"] = GK * (1 + R) * p["Mbt"] / p["x"] ** 2; p["gNb"] = GK * p["Mbt"] / p["x"] ** 2
        p["half"] = half_of(hostkey(p)) if p["cls"] in ("EL", "X", "GR") else "all"
    return P


HOT = ("EL", "X", "GR")
GATES = ("G3", "G4", "G5")                                    # = H3, H4, H5 in the criteria


def grade(P, cond, half=None):
    """PA2's gates() on the full list or on one half's hot points (+ all non-hot points so the grader runs)."""
    if half is None or TWIN_MT4: return L.gates(P, cond)
    idx = [i for i, p in enumerate(P) if p["half"] in (half, "all")]
    return L.gates([P[i] for i in idx], [cond[i] for i in idx])


# ------------------------------------------------------------------ order parameters
def qD(p, n):
    if p["rhoA"] <= 0: return -np.inf
    if n == "inf": return -math.log(p["sigma"])
    return math.log(p["rhoA"]) - n * math.log(p["sigma"])


def qA(p): return -math.log(p["gN"])                         # condensed iff q > t  <->  g_N < g_c, t = -ln g_c


def scan_q(P, qv, half=None):
    """exact scan: condensed iff q > t. Returns rows per interval (t midpoint)."""
    hv = [qv[i] for i, p in enumerate(P) if p["cls"] in HOT and np.isfinite(qv[i]) and (half is None or p["half"] == half)]
    v = np.unique(hv)
    edges = np.concatenate([[v[0] - 5.0], v, [v[-1] + 5.0]])
    rows = []
    for i in range(len(edges) - 1):
        t = 0.5 * (edges[i] + edges[i + 1])
        cond = [bool(np.isfinite(q) and q > t) for q in qv]
        g = grade(P, cond, half)
        rows.append(dict(t=float(t), t_lo=float(edges[i]), t_hi=float(edges[i + 1]), **{k: g[k] for k in GATES},
                         G3_D=g["G3_D"], X_mean=g["X_mean"], X_rms=g["X_rms"], G_fst0=g["G_fst0"], G_fst1=g["G_fst1"], viol=g["viol"],
                         C2=g["C2_raw"], G7=g["G7_median_shift"]))
    return rows


def nfail(r): return sum(not r[k] for k in GATES)
def vmax(r): return max(max(v, 0.0) for v in r["viol"].values())
def badness(r): return (nfail(r), vmax(r))

NGRID = [float(x) for x in np.arange(-4, 12.0001, 0.25)] + [15.0, 20.0, 30.0, 50.0, 100.0, "inf"]


def family_scan(P, half=None):
    out = {}
    for n in NGRID:
        qv = [qD(p, n) for p in P]; out[("D", n)] = scan_q(P, qv, half)
    qv = [qA(p) for p in P]; out[("A", None)] = scan_q(P, qv, half)
    return out


def family_word(cells):
    allthree = [c for c in cells if all(c[1][k] for k in GATES)]
    pairs = {pr for c in cells for pr in (("G3", "G4"), ("G3", "G5"), ("G4", "G5")) if c[1][pr[0]] and c[1][pr[1]]}
    if allthree: return "PASSES ALL THREE", allthree, pairs
    if pairs: return "PASSES TWO (" + ", ".join("+".join(p) for p in sorted(pairs)) + ")", [], pairs
    return "FAILS", [], pairs


def cells_of(sc, fam):
    return [(key, r) for key, rows in sc.items() if key[0] == fam for r in rows]


def layout_for(P, fam, n, t):
    qv = [qD(p, n) for p in P] if fam == "D" else [qA(p) for p in P]
    return [bool(np.isfinite(q) and q > t) for q in qv]


# ------------------------------------------------------------------ SPARC per-point order parameters (P2, slope report)
def sparc_items(f):
    S = L.sparc_build(f)
    for it in S:
        q = it["q"]; mt = q["meta"]; rd = mt["Rdisk"] if mt["Rdisk"] > 0 else Q.rd_of(it["Mb"]); fn = Q.expdisc(it["Mb"], 3.2 * rd)
        it["gN"] = np.array([GK * (1 + R) * fn(x) / x ** 2 for x in q["R"]]); it["Vflat"] = mt["Vflat"]; it["name"] = q["name"]
    return S


def sparc_cond(it, fam, n, t):
    if fam == "A": return -np.log(it["gN"]) > t
    rA, s = it["rA"], it["sig"]
    with np.errstate(divide="ignore"):
        q = np.where(rA > 0, (-np.log(s)) if n == "inf" else (np.log(np.where(rA > 0, rA, 1.0)) - n * np.log(s)), -np.inf)
    return q > t


# ------------------------------------------------------------------ main
if __name__ == "__main__":
    OUT = []
    def P_(s=""): print(s, flush=True); OUT.append(str(s))
    P_(BANNER)
    P_("PA3: a class of phase rules (family D rho > C sigma^n; family A g_N,all < g_c) on QX28's phases, PA2's graders. kappa = 1/2 and 5.41 FITTED; footings never pooled; POST HOC.")
    pa2j = json.load(open(os.path.join(HERE, "..", "PA2_local_phase_rule", "pa2.json")))
    Q28M = L.Q28M
    RES = dict(banner=BANNER, lane="PA3", note="kappa = 1/2 and 5.41 FITTED; a Path A result; POST HOC; adopts nothing", per_foot={})
    allka = True
    for f in FEET:
        E = RES["per_foot"][f] = {}
        P_(f"\n===== [{f}] a0 {Q.Q8.FOOT[f]:.5g} m/s^2, K_min {L.KMIN[f]:.4g}")
        P = build(f)
        nh = {c: sum(p["cls"] == c for p in P) for c in ("EL", "X", "GR", "LE", "DS", "C1")}
        halves = {c: {h: len({hostkey(p) for p in P if p["cls"] == c and p["half"] == h}) for h in "TH"} for c in HOT}
        P_(f"points {nh}; hosts per half {halves}")
        E["halves"] = halves
        # ---------------- KA1: n = 3 with C = Q_m(m) equals PA2's layout
        conv = 1e9 / L.RHO_U                                    # Q_SI -> Msun kpc^-3 (km/s)^-3
        rows2 = L.scan(P, "mA"); bad = 0; badT = 0
        for r in rows2:
            m = r["m"]; t = math.log(L.Qm_SI(m) * conv); tT = math.log(L.Qm_SI(m) / m * conv)   # MT1 twin: m^3
            mine = [bool(p["rhoA"] > 0 and qD(p, 3.0) > t) for p in P]; twin = [bool(p["rhoA"] > 0 and qD(p, 3.0) > tT) for p in P]
            pa2l = L.layout(P, m, "mA")
            bad += sum(a != b for a, b in zip(mine, pa2l)); badT += sum(a != b for a, b in zip(twin, pa2l))
        # windows mapped to m from my n = 3 scan
        sc3 = scan_q(P, [qD(p, 3.0) for p in P])
        def t2m(t): return (math.exp(t) / conv * (2 * math.pi) ** 1.5 * L.HBAR ** 3 / L.ZETA) ** 0.25 / L.EV
        def win(rows, need):
            w = []; cur = None
            for r in rows:
                ok = all(r[k] for k in need)
                if ok and cur is None: cur = [r["t_lo"], r["t_hi"]]
                elif ok: cur[1] = r["t_hi"]
                elif cur is not None: w.append(cur); cur = None
            if cur is not None: w.append(cur)
            return w
        wG3 = [(t2m(a), t2m(b)) for a, b in win(sc3, ("G3",))]; wG5 = [(t2m(a), t2m(b)) for a, b in win(sc3, ("G5",))]; wG4 = win(sc3, ("G4",))
        ref = dict(canonical=dict(G3=(5.252, 5.556)), alt=dict(G3=(5.356, 5.762)))[f]
        okw = (len(wG3) == 1 and abs(wG3[0][0] / ref["G3"][0] - 1) <= 1e-3 and abs(wG3[0][1] / ref["G3"][1] - 1) <= 1e-3
               and len(wG5) >= 1 and abs(wG5[-1][1] / 3.423 - 1) <= 1e-3 and not wG4)
        ka1 = bool(bad == 0 and okw); mt1 = bool(badT > 0)
        P_(f"KA1 n = 3, C = Q_m(m): layout mismatches vs PA2 over {len(rows2)} PA2 intervals x {len(P)} points: {bad}; G3 window {[(round(a,3),round(b,3)) for a,b in wG3]} eV "
           f"(PA2 {ref['G3']}); G5 upper end {wG5[-1][1] if wG5 else None:.4g} (3.423); G4 window {'none' if not wG4 else wG4} -> {'PASS' if ka1 else 'FAIL'}; "
           f"MT1 (m^3) mismatches {badT} -> {'BITES' if mt1 else 'DOES NOT BITE'}")
        E["KA1"] = dict(mismatch=bad, G3_window_eV=wG3, G5_windows_eV=wG5, G4=wG4, ok=ka1, MT1_mismatch=badT, MT1_bites=mt1)
        # ---------------- KA2 ends
        gDlow = grade(P, [p["rhoA"] > 0 for p in P]); gP = L.gates(P, L.layout(P, 1e-6, "mA"))
        okD = all(abs(gDlow[k] - gP[k]) <= 1e-12 for k in ("G3_D", "X_mean", "X_rms", "G_fst0", "G_fst1"))
        M1, M2 = Q28M["M1"][f], Q28M["M2"][f]
        gAall = grade(P, [True] * len(P)); gNall = grade(P, [False] * len(P))
        okA = all(abs(gAall[k] - M1[k]) <= 1e-3 for k in ("G3_D", "X_mean", "X_rms", "G_fst0", "G_fst1"))
        okN = abs(gNall["G3_D"] - M2["G3_D"]) <= 1e-3
        # MT2: inverted D at C -> 0 (condensed iff rho < C sigma^n): nothing condensed -> must not match the D end
        gMT2 = grade(P, [False for p in P]); mt2 = not all(abs(gMT2[k] - gP[k]) <= 1e-3 for k in ("G3_D", "X_mean"))
        # MT3: inverted A at g_c -> inf: condensed iff g_N > inf -> nothing condensed -> must fail the M1 match
        gMT3 = grade(P, [p["gN"] > 1e300 for p in P]); mt3 = not all(abs(gMT3[k] - M1[k]) <= 1e-3 for k in ("G3_D", "X_mean", "X_rms"))
        ka2 = bool(okD and okA and okN)
        P_(f"KA2 D end (all rho>0 condensed) = PA2 m->0: {okD} (G3 {gDlow['G3_D']:+.4f}, X-COP {gDlow['X_mean']:+.4f}/{gDlow['X_rms']:.4f}, groups [{gDlow['G_fst1']:+.4f},{gDlow['G_fst0']:+.4f}]); "
           f"A end (all condensed) = QX28 M1: {okA} (G3 {gAall['G3_D']:+.4f}, X-COP {gAall['X_mean']:+.4f}/{gAall['X_rms']:.4f}); all normal = M2: {okN} (G3 {gNall['G3_D']:+.4f}) -> {'PASS' if ka2 else 'FAIL'}; "
           f"MT2 {'BITES' if mt2 else 'DOES NOT BITE'}; MT3 {'BITES' if mt3 else 'DOES NOT BITE'}")
        E["KA2"] = dict(D_end=dict(G3=gDlow["G3_D"], X=[gDlow["X_mean"], gDlow["X_rms"]], GR=[gDlow["G_fst1"], gDlow["G_fst0"]], ok=okD),
                        A_end=dict(G3=gAall["G3_D"], X=[gAall["X_mean"], gAall["X_rms"]], GR=[gAall["G_fst1"], gAall["G_fst0"]], ok=okA),
                        all_normal_G3=gNall["G3_D"], ok=ka2, MT2_bites=mt2, MT3_bites=mt3)
        # ---------------- full scans
        sc = family_scan(P)
        # KA3: A keyed on g_N,b with g_c/(1+R) gives identical layouts
        qb = [-math.log(p["gNb"]) for p in P]; rowsA = sc[("A", None)]; diff3 = 0; diff3T = 0
        for r in rowsA:
            la = layout_for(P, "A", None, r["t"]); lb = [q > r["t"] + math.log(1 + R) for q in qb]; diff3 += sum(a != b for a, b in zip(la, lb))
            lw = [q > r["t"] - math.log(1 + R) for q in qb]; diff3T += sum(a != b for a, b in zip(la, lw))   # MT-KA3 (D1)
        ka3 = diff3 == 0; mtka3 = diff3T > 0
        P_(f"MT-KA3 (D1: the first run's sign fault kept as a twin) differences {diff3T} -> {'BITES' if mtka3 else 'DOES NOT BITE'}")
        # KA4: n = 100 vs n = inf, same set of hot layouts
        def hot_layouts(n):
            qv = [qD(p, n) for p in P]; S_ = set()
            for r in sc[("D", n)]:
                S_.add(tuple(bool(np.isfinite(q) and q > r["t"]) for q, p in zip(qv, P) if p["cls"] in HOT))
            return S_
        l100, linf = hot_layouts(100.0), hot_layouts("inf"); ka4 = l100 == linf
        sc[("D", 1e4)] = scan_q(P, [qD(p, 1e4) for p in P]); l1e4 = hot_layouts(1e4); del sc[("D", 1e4)]
        P_(f"KA4 report (D1, POST HOC): n = 1e4 vs n = inf hot layouts symmetric difference {len(l1e4 ^ linf)}")
        E["KA4_1e4_symdiff"] = len(l1e4 ^ linf)
        P_(f"KA3 g_N,b with g_c/(1+R): layout differences {diff3} -> {'PASS' if ka3 else 'FAIL'}; KA4 n = 100 vs n = inf hot layouts: {len(l100)} vs {len(linf)}, "
           f"identical {ka4}, symmetric difference {len(l100 ^ linf)} -> {'PASS' if ka4 else 'FAIL'}")
        E["KA3"] = dict(diff=diff3, ok=ka3); E["KA4"] = dict(n100=len(l100), ninf=len(linf), symdiff=len(l100 ^ linf), ok=bool(ka4))
        E["KA3"]["MT_KA3_bites"] = mtka3
        allka &= ka1 and ka2 and ka3 and mt1 and mt2 and mt3 and mtka3          # KA4 FAILS as frozen; reported apart (D1)
        E["KA4_word"] = "PASS" if ka4 else "FAIL (kept, D1)"
        # KA5 diagnostic: host V_f < v*(0)
        vs = dict(canonical=668.5, alt=807.9)[f]; gv = grade(P, [p["Vf"] < vs for p in P])
        P_(f"KA5 (diagnostic only; the framework's v* fails are graded elsewhere and NOT reached here): host V_f < v* through QX28's phases: "
           f"H3 {gv['G3_D']:+.3f} {gv['G3']} | X-COP {gv['X_mean']:+.3f}/{gv['X_rms']:.3f} {gv['G4']} | groups [{gv['G_fst1']:+.3f},{gv['G_fst0']:+.3f}] {gv['G5']}")
        E["KA5_diag"] = {k: gv[k] for k in ("G3_D", "X_mean", "X_rms", "G_fst0", "G_fst1", "G3", "G4", "G5")}
        # ---------------- P1 words
        cD = cells_of(sc, "D"); cDneg = [c for c in cD if c[0][1] != "inf" and c[0][1] < 0]; cDpos = [c for c in cD if not (c[0][1] != "inf" and c[0][1] < 0)]
        cA = cells_of(sc, "A"); cInf = [c for c in cD if c[0][1] == "inf"]
        words = {}
        for lab, cells in (("D", cD), ("D_n>=0", cDpos), ("D_n<0", cDneg), ("D_n=inf", cInf), ("A", cA)):
            w, allthree, pairs = family_word(cells)
            best = min(cells, key=lambda c: badness(c[1]))
            words[lab] = dict(word=w, n_cells_pass=len(allthree), pairs=sorted(pairs),
                              region=[dict(n=c[0][1], t_lo=c[1]["t_lo"], t_hi=c[1]["t_hi"]) for c in allthree],
                              best=dict(n=best[0][1], t=best[1]["t"], t_lo=best[1]["t_lo"], t_hi=best[1]["t_hi"], nfail=nfail(best[1]), vmax=vmax(best[1]),
                                        G3_D=best[1]["G3_D"], X=[best[1]["X_mean"], best[1]["X_rms"]], GR=[best[1]["G_fst1"], best[1]["G_fst0"]],
                                        pass_={k: best[1][k] for k in GATES}))
            b = words[lab]["best"]
            P_(f"P1 family {lab}: {w}; cells passing all three {len(allthree)}; best n {b['n']} t [{b['t_lo']:.3f},{b['t_hi']:.3f}): H3 {b['G3_D']:+.3f} {'P' if b['pass_']['G3'] else 'F'} | "
               f"X-COP {b['X'][0]:+.3f}/{b['X'][1]:.3f} {'P' if b['pass_']['G4'] else 'F'} | groups [{b['GR'][0]:+.3f},{b['GR'][1]:+.3f}] {'P' if b['pass_']['G5'] else 'F'} | largest violation {b['vmax']:.3f} dex")
        # pass-pair structure by n (compact)
        P_("   n : best cell (fails, largest violation) and which gates pass together anywhere at that n")
        for n in NGRID:
            rows = sc[("D", n)]; b = min(rows, key=badness)
            pr = sorted({"+".join(pp) for r in rows for pp in (("G3", "G4"), ("G3", "G5"), ("G4", "G5")) if r[pp[0]] and r[pp[1]]})
            if n == "inf" or (isinstance(n, float) and (n % 1 == 0)):
                P_(f"   n {n}: fails {nfail(b)} vmax {vmax(b):.3f} (H3 {b['G3_D']:+.3f}, X {b['X_mean']:+.3f}/{b['X_rms']:.3f}, GR [{b['G_fst1']:+.3f},{b['G_fst0']:+.3f}]); pairs {pr or 'none'}")
        nG35 = [n for n in NGRID if any(r["G3"] and r["G5"] for r in sc[("D", n)])]
        P_(f"   (D1 report) n values on the grid where H3 + H5 pass together: {nG35}")
        E["n_with_G3G5"] = nG35
        # best A in g_c units of a0
        bA = words["A"]["best"]; gc_lo = math.exp(-bA["t_hi"]) * Q.ACC / Q.Q8.FOOT[f]; gc_hi = math.exp(-bA["t_lo"]) * Q.ACC / Q.Q8.FOOT[f]
        P_(f"   family A best g_c in [{gc_lo:.3g}, {gc_hi:.3g}) a0 (g_N,all)")
        bA["gc_over_a0"] = [gc_lo, gc_hi]
        E["P1"] = words
        # every-gate-alone ranges for A
        for k in GATES:
            ok = [r for r in rowsA if r[k]]
            P_(f"   family A, {k} alone passes in {len(ok)} of {len(rowsA)} g_c intervals" + (f": g_c/a0 in [{min(math.exp(-r['t_hi']) for r in ok)*Q.ACC/Q.Q8.FOOT[f]:.3g}, {max(math.exp(-r['t_lo']) for r in ok)*Q.ACC/Q.Q8.FOOT[f]:.3g}]" if ok else ""))
        # ---------------- held-out
        anypass = any(words[l]["word"] == "PASSES ALL THREE" for l in ("D", "A"))
        ho = {}
        for lab, fam in (("D", "D"), ("A", "A")):
            scT = family_scan(P, "T") if lab == "D" else {("A", None): scan_q(P, [qA(p) for p in P], "T")}
            cT = cells_of(scT, fam)
            passT = [c for c in cT if all(c[1][k] for k in GATES)]
            def on_H(c):
                cond = layout_for(P, fam, c[0][1], c[1]["t"]); g = grade(P, cond, "H"); return g
            if passT:
                gs = [on_H(c) for c in passT]; frac = float(np.mean([all(g[k] for k in GATES) for g in gs]))
                ctr = passT[len(passT) // 2]
            else:
                frac = None; ctr = min(cT, key=lambda c: badness(c[1]))
            gH = on_H(ctr)
            ho[lab] = dict(train_cells_pass=len(passT), frac_pass_on_H=frac, chosen=dict(n=ctr[0][1], t=ctr[1]["t"]), train=dict(nfail=nfail(ctr[1]), vmax=vmax(ctr[1])),
                           H=dict(npass=sum(bool(gH[k]) for k in GATES), vmax=max(max(v, 0) for v in gH["viol"].values()), G3_D=gH["G3_D"], X=[gH["X_mean"], gH["X_rms"]],
                                  GR=[gH["G_fst1"], gH["G_fst0"]], pass_={k: bool(gH[k]) for k in GATES}))
            P_(f"held-out family {lab}: train-half cells passing all three {len(passT)}; frac passing on H {frac}; chosen n {ctr[0][1]} -> on H: passes {ho[lab]['H']['npass']}/3 "
               f"(H3 {gH['G3_D']:+.3f}, X {gH['X_mean']:+.3f}/{gH['X_rms']:.3f}, GR [{gH['G_fst1']:+.3f},{gH['G_fst0']:+.3f}]) largest violation {ho[lab]['H']['vmax']:.3f}")
        # H1 check and MT4 twin
        ctr = (("D", 3.0), sc[("D", 3.0)][len(sc[("D", 3.0)]) // 2]); cond = layout_for(P, "D", 3.0, ctr[1]["t"])
        gfull = L.gates(P, cond); gH = grade(P, cond, "H"); h1 = abs(gH["G3_D"] - gfull["G3_D"]) + abs(gH["X_mean"] - gfull["X_mean"]) > 1e-9
        TWIN_MT4 = True; gTw = grade(P, cond, "H"); TWIN_MT4 = False
        mt4 = abs(gTw["G3_D"] - gfull["G3_D"]) + abs(gTw["X_mean"] - gfull["X_mean"]) <= 1e-12
        P_(f"H1 half grader differs from full sample: {h1}; MT4 (mask ignored) equals full: {mt4} -> {'BITES' if (h1 and mt4) else 'DOES NOT BITE'}")
        allka &= h1 and mt4
        hoD, hoA = ho["D"], ho["A"]
        dpass = hoD["frac_pass_on_H"] is not None and hoD["frac_pass_on_H"] >= 0.5; apass = hoA["frac_pass_on_H"] is not None and hoA["frac_pass_on_H"] >= 0.5
        if not anypass: hw = "NOT EVALUABLE (no full-sample region)"
        else: hw = "HELD-OUT PASSES" if (dpass or apass) else "FITTED ONLY"
        keyA = (hoA["H"]["npass"], -hoA["H"]["vmax"]); keyD = (hoD["H"]["npass"], -hoD["H"]["vmax"])
        if hoA["H"]["npass"] == 3 or hoD["H"]["npass"] == 3:
            accw = "ACCELERATION KEY DOES AS WELL OR BETTER" if keyA >= keyD else "PHASE-SPACE KEY DOES BETTER"
        else:
            accw = "NEITHER PASSES"
        accrank = "acceleration key ahead on gate count / violation" if keyA > keyD else ("phase-space key ahead" if keyD > keyA else "tied")
        E["held_out"] = dict(word=hw, D=hoD, A=hoA, acc_vs_phase_word=accw, rank=accrank, H1=h1, MT4_bites=bool(h1 and mt4))
        P_(f"held-out word {hw}; acceleration vs phase-space key on H: {accw} ({accrank})")
        # ---------------- P2 (diagnostic unless a region passes)
        S = sparc_items(f)
        P2 = {}
        for lab in ("D", "A"):
            b = words[lab]["best"]; fam = lab; n = b["n"]; t = b["t"]
            cond = layout_for(P, fam, n, t); g = L.gates(P, cond)
            s1 = L.g1(S, f, lambda it: sparc_cond(it, fam, n, t))
            nsc = sum(int(sparc_cond(it, fam, n, t).sum()) for it in S); ntot = sum(len(it["R"]) for it in S)
            c2 = g["C2_raw"] - Q.BASE[f][0]
            P2[lab] = dict(label="DIAGNOSTIC" if not anypass else "REGION", n=n, t=t, SPARC_condensed=[nsc, ntot], G1=s1, C2=c2, C2_ok=bool(abs(c2) <= 0.05), G7=g["G7_median_shift"], G7_ok=bool(g["G7"]),
                           frac_cond_LE=g["frac_cond_LE"])
            P_(f"P2 {P2[lab]['label']} family {lab} at best constants: SPARC condensed {nsc}/{ntot}; G1 {s1['rms']:.4f}@{s1['U']:.2f} {'P' if s1['line'] else 'F'}; "
               f"KiDS C2 {c2:+.3f} {'P' if abs(c2) <= 0.05 else 'F'} (LE condensed frac {g['frac_cond_LE']:.2f}); dSph G7 {g['G7_median_shift']:+.4f} {'P' if g['G7'] else 'F'}")
            # slope report: massive spirals and low-mass ellipticals
            ms = [it for it in S if 250 <= it["Vflat"] <= 300]
            fr = [float(np.mean(sparc_cond(it, fam, n, t))) for it in ms]
            els = sorted({p["host"]: p["Mbt"] for p in P if p["cls"] == "EL"}.items(), key=lambda kv: kv[1])[:3]
            efr = [float(np.mean([c for p, c in zip(P, cond) if p["host"] == h])) for h, _ in els]
            P2[lab]["massive_spirals"] = dict(n=len(ms), condensed_frac_each=fr); P2[lab]["low_mass_ellipticals"] = dict(hosts=[h for h, _ in els], Mb=[m for _, m in els], condensed_frac=efr)
            same = (np.mean(fr) > 0.5) == (np.mean(efr) > 0.5) if fr else None
            P2[lab]["same_side"] = same
            P_(f"   slope report {lab}: n {n}; massive spirals (V_flat 250-300, {len(ms)}) condensed fraction mean {np.mean(fr) if fr else float('nan'):.2f}; "
               f"3 lowest-M_b ellipticals {[f'{m:.3g}' for _, m in els]} condensed frac {efr}; same side: {same}")
        E["P2"] = P2
        # ---------------- P3 early universe and causality
        hh = L.hh; RHOD0 = L.RHOD0; JL = L.JLINE; K = L.KMIN[f]
        P3 = {}
        b = words["D"]["best"]; n, t = b["n"], b["t"]
        cond = layout_for(P, "D", n, t)
        Qc = [p["rhoA"] / p["sigma"] ** 3 for p, c in zip(P, cond) if c]
        for it in S:
            cc = sparc_cond(it, "D", n, t); Qc += list((it["rA"] / it["sig"] ** 3)[cc])
        Qneed = max(Qc) if Qc else None
        s0max = (RHOD0 / Qneed) ** (1 / 3) if Qneed else 1e3
        okany = False; best_s0 = None; rowsz = []
        for s0 in np.geomspace(1e-8, s0max, 200):
            lj = []
            for z in (10, 100, 1089):
                rho = RHOD0 * (1 + z) ** 3; sg = s0 * (1 + z)
                qq = (-math.log(sg)) if n == "inf" else (math.log(rho) - n * math.log(sg))
                cnd = qq > t
                lj.append((z, bool(cnd), L.lamJ(z, L.cs_K(z, K)) if cnd else L.lamJ(z, sg)))
            ok = all(x[2] <= JL for x in lj); rowsz.append((float(s0), lj))
            if ok and not okany: okany = True; best_s0 = (float(s0), lj)
        P3["D"] = dict(n=n, t=t, Q_needed=Qneed, s0_max_kms=s0max, passes=okany, first_passing=best_s0, at_s0max=rowsz[-1], at_s0min=rowsz[0])
        P_(f"P3 early (family D best n {n}): Liouville s0 bound {s0max:.3g} km/s; at s0 = 1e-8: {rowsz[0][1]}; at the bound: {rowsz[-1][1]}; some s0 passes the 0.646 Mpc line at z 10/100/1089: {okany}"
           + (f" (first s0 {best_s0[0]:.3g}: {best_s0[1]})" if okany else ""))
        bA = words["A"]["best"]; gc_SI = math.exp(-bA["t"]) * Q.ACC
        G = 6.674e-11; z = 1089; rho_m = RHOD0 * (1 + z) ** 3 * (1 + 0.0224 / 0.1196) * L.RHO_U
        lam = 3.0857e22 / (1 + z); gpert = 4 * math.pi / 3 * G * rho_m * 1e-3 * lam
        P3["A"] = dict(g_c_SI=gc_SI, g_pert_SI=gpert, condensed_early=bool(gpert < gc_SI), lamJ_K=[L.lamJ(zz, L.cs_K(zz, K)) for zz in (10, 100, 1089)])
        P_(f"P3 early (family A best g_c {gc_SI:.3g} m/s^2): perturbation acceleration at z 1089 (delta 1e-3, 1 Mpc comoving) {gpert:.3g} m/s^2 -> condensed early {gpert < gc_SI}; "
           f"K_min lambda_J z 10/100/1089 {[f'{x:.3g}' for x in P3['A']['lamJ_K']]} Mpc vs {JL:.3f}")
        rmax = max([p["rhoA"] for p, c in zip(P, cond) if c] + [float(it["rA"].max()) for it in S]); csmax = math.sqrt(3 * K) * rmax
        P3["causality"] = dict(rho_max=rmax, cs_max_kms=csmax, below_c=bool(csmax < 299792.458))
        P_(f"P3 causality: densest condensed rho {rmax:.3g} Msun/kpc^3 -> c_s = sqrt(3 K) rho = {csmax:.3g} km/s vs c 299792 -> {'below c' if csmax < 299792.458 else 'ABOVE c'}")
        E["P3"] = P3
        E["P1_D_word"], E["P1_A_word"] = words["D"]["word"], words["A"]["word"]
        lane = ("SORTS THE SYSTEMS" if hw == "HELD-OUT PASSES" and any(P2[l]["G1"]["line"] and P2[l]["C2_ok"] and P2[l]["G7_ok"] for l in P2) else
                "FITTED ONLY" if hw == "FITTED ONLY" else
                "NO RULE IN THIS FAMILY SORTS THEM" if all(words[l]["word"] != "PASSES ALL THREE" for l in ("D", "A")) else "NOT DECIDED")
        E["lane_word"] = lane
        P_(f"[{f}] P1 D {words['D']['word']} | A {words['A']['word']} -> lane word {lane}")
    RES["known_answers_and_twins_all_ok"] = bool(allka)
    P_(f"\nknown answers and twins all ok: {allka}")
    json.dump(RES, open(os.path.join(HERE, "pa3.json"), "w"), indent=1, default=lambda o: o if not isinstance(o, (np.bool_, np.floating, np.integer)) else o.item())
    open(os.path.join(HERE, "pa3.out"), "w").write("\n".join(OUT) + "\n")
