# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA18 (CRITERIA.md in this folder): the law plus PA5's light Pauli-limited fermion, re-graded with the X-ray
ellipticals' measured stellar masses (EIM1 rows G and C, stars only). Row K = PA5's own Kroupa masses (control).
    nice python3 -I -B pa18.py <repo_root> stage1 [--mutate]   -> pa18_stage1.out / .json   (MUTATE: pa18_stage1_MUTATE.out)
    nice python3 -I -B pa18.py <repo_root> stage2              -> pa18_stage2.out / .json   (needs stage 1 READY)
PA5 (pa5.py, pa5_abund.py) and EIM1 (eim1.py) are used READ-ONLY: pa5.py / pa5_abund.py by importlib (their main blocks
are guarded by __name__); eim1.py runs its whole lane at module level, so only its definitions (source up to its first
print) are executed into a namespace. K3 executes PA5's own main blocks in memory, cut before their two file writes.
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing. Units kpc, Msun, km/s unless marked SI. 1 thread."""
import os, sys, json, math, io, contextlib, importlib.util, hashlib, re, copy
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np

BANNER = "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."
HERE = os.path.dirname(os.path.abspath(__file__))
FEET = ("canonical", "alt")
K2_TOL = 0.002                                   # CRITERIA section 4, K2 (dex)
COLD_RATIO = 5.41                                # FITTED; cold amount per baryon mass
OMEGA_D = 0.1196; G_F = 2.0                      # PA5's m_abund corner (omega 0.1196, g 2)
XI_N = 0.3 ** 0.25                               # warmest xi with Delta N_eff <= 0.3 for g_f = 2
NEFF_LINE = 0.3
DSPH_LINE = 0.05                                 # PA5's dwarf row (median shift <= 0.05 dex)
ROWS = ("K", "G", "C")                           # K control (PA5 Kroupa), G measured central value, C measured gradient
LCDM_INFO = ("information only, not used: Planck 2018 (TT,TE,EE+lowE+lensing+BAO, LCDM-processed) sum m_nu < 0.12 eV "
             "(95 %), i.e. omega_hot < about 0.0013 for species at the neutrino temperature")


# ====================================================================== paths and loaders
def paths(repo):
    d = dict(
        PA5=os.path.join(repo, "particle_path_a", "PA5_pauli_limited_fermion_medium"),
        PA3=os.path.join(repo, "particle_path_a", "PA3_two_phase_day_one_gates"),
        EIM1=os.path.join(repo, "closure_2026_12_07", "EIM1_elliptical_imf_and_hot_gas_regrade"),
        QX28=os.path.join(repo, "closure_2026_11_06", "QX28_superfluid_two_phase"),
        QX18=os.path.join(repo, "closure_2026_11_06", "QX18_elliptical_gate"),
        QX5=os.path.join(repo, "closure_2026_11_06", "QX5_cluster_terms"),
        QX12=os.path.join(repo, "closure_2026_11_06", "QX12_triangle", "iter_3_isothermal_sea"),
        QX10=os.path.join(repo, "closure_2026_11_06", "QX10_window_hardening", "iter_2_capture_dynamics"),
        QX8=os.path.join(repo, "closure_2026_11_06", "QX8_sparc_exact_field"))
    return d


def snapshot(dirs):
    """(mtime_ns, size) of every file under the watched folders: imports must not write there."""
    s = {}
    for d in dirs:
        for root, _, files in os.walk(d):
            for fn in files:
                p = os.path.join(root, fn); st = os.stat(p); s[p] = (st.st_mtime_ns, st.st_size)
    return s


def _import(path, name):
    argv0 = sys.argv; sys.argv = [path]
    try:
        spec = importlib.util.spec_from_file_location(name, path); M = importlib.util.module_from_spec(spec)
        with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(M)
    finally:
        sys.argv = argv0
    return M


def load_pa5(P):
    """pa5.py and pa5_abund.py by importlib: their main blocks are under `if __name__ == "__main__"` and do not run."""
    return _import(os.path.join(P["PA5"], "pa5.py"), "pa5_for_pa18"), _import(os.path.join(P["PA5"], "pa5_abund.py"), "pa5_abund_for_pa18")


def load_eim1(P):
    """eim1.py has no main guard (it grades and writes eim1.json / eim1.out at module level). Its definitions are executed
    from its source text up to its first print line (the same pattern EIM1 itself uses on qx18.py), sys.argv patched
    so its MUT flag reads False. Nothing after the cut (grading, json.dump, file writes, sys.exit) is executed."""
    p = os.path.join(P["EIM1"], "eim1.py"); src = open(p).read()
    marker = 'P(f"EIM1 {'
    assert src.count(marker) == 1, "EIM1 cut marker not unique"
    NS = {"__file__": p, "__name__": "eim1_defs_for_pa18"}
    argv0 = sys.argv; sys.argv = [p]
    try:
        with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:src.index(marker)], p, "exec"), NS)
    finally:
        sys.argv = argv0
    assert NS["MUT"] is False
    return NS


def exec_main_cut(path, cut_marker, name="__main__"):
    """Run a script's main block in memory, cut before its file writes; returns (namespace, captured stdout)."""
    src = open(path).read(); assert src.count(cut_marker) == 1, f"cut marker not unique in {os.path.basename(path)}"
    NS = {"__file__": path, "__name__": name}; buf = io.StringIO(); argv0 = sys.argv; sys.argv = [path]
    try:
        with contextlib.redirect_stdout(buf): exec(compile(src[:src.index(cut_marker)], path, "exec"), NS)
    finally:
        sys.argv = argv0
    return NS, buf.getvalue()


# ====================================================================== the one substitution
def el_mass_fns(P5, EIM, row, mutate=False):
    """name -> M_b(r) for the elliptical hosts. K: PA5's own Mbar (Kroupa). G / C: EIM1's Mstar_factory, stars only.
    MUTATE: rows G and C are fed EIM1's Kroupa masses (mode "K") while labelled measured."""
    gal = {g["name"]: g for g in EIM["GAL"]}
    out = {}
    for e in P5.Q.EL:
        if row == "K": out[e["name"]] = e["Mbar"]
        else: out[e["name"]] = EIM["Mstar_factory"](gal[e["name"]], "K" if mutate else row)
    return out


def hosts_for_row(P5, EIM, f, row, mutate=False, base=None):
    """PA5's hot_hosts with the elliptical hosts' M_b replaced (row G / C). The shell capacity C1 and sigma depend on
    r and M_obs only, so they are unchanged by the substitution."""
    H = copy.deepcopy(base if base is not None else P5.hot_hosts(f))
    if row == "K": return H
    fns = el_mass_fns(P5, EIM, row, mutate)
    for h in H["EL"]:
        h["Mb"] = np.array([float(fns[h["name"]](float(x))) for x in h["r"]])
    return H


def check_el_geometry(P5, EIM):
    """PA5's elliptical hosts and EIM1's (QX18's) galaxies: same names, same R_e, and Kroupa masses equal."""
    gal = {g["name"]: g for g in EIM["GAL"]}; worst = 0.0
    assert [e["name"] for e in P5.Q.EL] == [g["name"] for g in EIM["GAL"]], "elliptical order differs"
    for e in P5.Q.EL:
        g = gal[e["name"]]; assert abs(e["Re"] - g["Re"]) <= 1e-12 * g["Re"], "R_e differs"
        fK = EIM["Mstar_factory"](g, "K")
        for k in (2, 4, 8):
            x = k * e["Re"]; worst = max(worst, abs(fK(x) / e["Mbar"](x) - 1))
    return worst


# ====================================================================== PA5's grading, per row
def el_mean_no_fermion(P5, H, f, reading="i"):
    """the elliptical gate's mean with no fermion: capacity zero (m = 0 so C = C1 m^4 = 0, M_f = 0),
    d = log10(M_obs / M_base). Uses PA5's own hot_gates."""
    for h in H["EL"]:
        assert np.all(host_Mf(P5, h, f, 0.0, reading)[0] == 0.0)
    return P5.hot_gates(H, f, 0.0, reading)["G3_D"]


def host_Mf(P5, h, f, m, reading, inf=False):
    """PA5's host_d loop, returning the medium mass profile M_f; checked against PA5's host_d."""
    a0k = P5.Q.A0K[f]; r, Mo, Mb = h["r"], h["Mobs"], h["Mb"]
    Mbase = np.array([P5.Q.glaw(P5.GK * b / x ** 2, a0k) * x ** 2 / P5.GK for b, x in zip(Mb, r)]) if reading == "i" else Mb.copy()
    N = Mo - Mbase; C = h["C1"] * (m ** 4 if not inf else np.inf); Mf = []; prev = 0.0
    for i in range(len(r)):
        prev = min(max(N[i], prev), prev + C[i]); Mf.append(prev)
    Mf = np.array(Mf); d = np.log10(Mo / (Mbase + Mf))
    d5 = P5.host_d(h, f, m, reading, inf=inf)[0]
    assert np.allclose(d, d5, rtol=0, atol=1e-12), "host_Mf does not reproduce PA5's host_d"
    return Mf, Mbase, d


def galaxy_side(P5, f):
    """SPARC (profiles U and D) and dSph thresholds on PA5's graded grid, all and by half. Row-independent."""
    GRID = P5.GRID; S = P5.sparc_set(f); hA = {it["name"] for it in S if P5.half(it["name"]) == 0}
    out = {"P1": {}}
    for prof in ("U", "D"):
        rows = P5.sparc_scan(S, f, GRID, prof)
        allp = [P5.pool(r) for r in rows]
        Ap = [P5.pool([rr for rr, it in zip(r, S) if it["name"] in hA]) for r in rows]
        Bp = [P5.pool([rr for rr, it in zip(r, S) if it["name"] not in hA]) for r in rows]
        out["P1"][prof] = dict(m_high=P5.high_edge(GRID, [p["gate"] for p in allp]),
                               m_high_A=P5.high_edge(GRID, [p["gate"] for p in Ap]),
                               m_high_B=P5.high_edge(GRID, [p["gate"] for p in Bp]), B_gate=[bool(p["gate"]) for p in Bp])
    dA = {n for n, _, _ in P5.Q.DSPH if P5.half(n) == 0}; dB = {n for n, _, _ in P5.Q.DSPH if P5.half(n) == 1}
    out["dSph"] = dict(m_high=P5.high_edge(GRID, [P5.dsph_shift(f, m)[0] <= DSPH_LINE for m in GRID]),
                       A=dA, B=dB)
    out["nA_sparc"] = len(hA)
    return out


def pa5_word(mlow, mhigh, floor_ok, top_ok):
    """PA5's P4 word rule, copied verbatim from pa5.py's main block (nested there, so not importable)."""
    if not floor_ok: return "NOT DECIDED (a hot gate fails with no ceiling)", None
    if mhigh is None: return "GALAXIES AND CLUSTERS PULL APART (galaxies tolerate no m_f in the grid)", None
    if mlow is None: return f"GALAXIES AND CLUSTERS PULL APART (gap at least {30.0 / mhigh:.3g})", 30.0 / mhigh
    if mlow <= mhigh: return f"A WINDOW EXISTS [{mlow:.3g}, {mhigh:.3g}] eV", None
    return f"GALAXIES AND CLUSTERS PULL APART (gap {mlow / mhigh:.3g})", mlow / mhigh


def w1_row(P5, f, H, GS):
    """W1 for one row: PA5's P4 (four reading / profile combinations; primary i_U) and its held-out halves."""
    GRID = P5.GRID; out = {"hot": {}, "P4": {}}
    for reading in ("i", "ii"):
        gs = [P5.hot_gates(H, f, m, reading) for m in GRID]
        inf = P5.hot_gates(H, f, 1.0, reading, inf=True)
        out["hot"][reading] = dict(lows=[P5.low_edge(GRID, [g[k] for g in gs]) for k in ("G4", "G3", "G5")], unlimited=inf)
    for reading in ("i", "ii"):
        for prof in ("U", "D"):
            hr = out["hot"][reading]; inf = hr["unlimited"]; floor_ok = inf["G4"] and inf["G3"] and inf["G5"]
            lows = hr["lows"]; mlow = None if any(v is None for v in lows) else max(lows)
            highs = [GS["P1"][prof]["m_high"], GS["dSph"]["m_high"]]
            mhigh = None if any(v is None for v in highs) else min(highs)
            w, gap = pa5_word(mlow, mhigh, floor_ok, True)
            out["P4"][f"{reading}_{prof}"] = dict(m_low=mlow, m_high=mhigh, word=w, gap=gap, lows=lows, highs=highs)
    # held-out halves (primary: reading i, profile U), PA5's half_window logic
    half = P5.half
    xA = {h["name"] for h in H["X"] if half(h["name"]) == 0}; eA = {h["name"] for h in H["EL"] if half(h["name"]) == 0}
    gA = {h["name"] for h in H["GR"] if half(h["name"]) == 0}
    dA, dB = GS["dSph"]["A"], GS["dSph"]["B"]
    def half_window(sel_hot, sparc_key, ds_names):
        gs = [P5.hot_gates(H, f, m, "i", names=sel_hot) for m in GRID]
        lows = [P5.low_edge(GRID, [g[k] for g in gs]) for k in ("G4", "G3", "G5")]
        mlow = None if any(v is None for v in lows) else max(lows)
        highs = [GS["P1"]["U"][sparc_key], P5.high_edge(GRID, [P5.dsph_shift(f, m, ds_names)[0] <= DSPH_LINE for m in GRID])]
        mhigh = None if any(v is None for v in highs) else min(highs)
        return mlow, mhigh, gs
    allX = {h["name"] for h in H["X"]}; allE = {h["name"] for h in H["EL"]}; allG = {h["name"] for h in H["GR"]}
    selA = xA | eA | gA; selB = (allX - xA) | (allE - eA) | (allG - gA)
    lA, hA_, _ = half_window(selA, "m_high_A", dA); lB, hB_, gsB = half_window(selB, "m_high_B", dB)
    if lA is None or hA_ is None or lA > hA_:
        ho = "NOT EVALUABLE (half A has no window)"
    else:
        okB = []
        for k, m in enumerate(GRID):
            if lA <= m <= hA_:
                g = gsB[k]; sp = GS["P1"]["U"]["B_gate"][k]; ds = P5.dsph_shift(f, m, dB)[0] <= DSPH_LINE
                okB.append(g["G4"] and g["G3"] and g["G5"] and sp and ds)
        ho = "HELD-OUT HOLDS" if any(okB) else "HELD-OUT FAILS"
    out["heldout"] = dict(A=dict(m_low=lA, m_high=hA_), B=dict(m_low=lB, m_high=hB_), word=ho, halfA_X=sorted(xA), halfA_EL=sorted(eA))
    return out


def fmt(v): return "none" if v is None else f"{v:.3g}"


def p4_line(reading, prof, p):
    lows, highs = p["lows"], p["highs"]
    return (f"P4 reading ({reading}) profile {prof}: m_low {fmt(p['m_low'])} (X {fmt(lows[0])}, EL {fmt(lows[1])}, GR {fmt(lows[2])}); "
            f"m_high {fmt(p['m_high'])} (SPARC {fmt(highs[0])}, dSph {fmt(highs[1])}) -> {p['word']}")


def heldout_line(ho):
    return (f"P4 held-out: half A m_low {fmt(ho['A']['m_low'])} m_high {fmt(ho['A']['m_high'])}; half B m_low {fmt(ho['B']['m_low'])} "
            f"m_high {fmt(ho['B']['m_high'])} -> {ho['word']}")


# ====================================================================== W2-W4 (stage 2)
def S_supply(P5, m, xi):
    """supply per baryon mass of one thermal species of mass m at temperature ratio xi: 5.41 m / m_abund(xi)."""
    return COLD_RATIO * m / P5.m_abund(omega=OMEGA_D, g=G_F, xi=xi)


def budget(P5, H, f, m):
    """R = M_f / M_b at each X-COP cluster's outermost data point, in PA5's P2 best profile (reading i) at m."""
    R = {}
    for h in H["X"]:
        Mf, _, _ = host_Mf(P5, h, f, m, "i")
        R[h["name"]] = float(Mf[-1] / h["Mb"][-1])
    return R


def cold_early(P5, m, xi):
    """PA5's P6 at (m, xi): thermal sigma, PA2's Jeans length at z 10 and 1089 against PA2's line."""
    rows = {}
    for z in (10, 1089):
        s = P5.sig_thermal_kms(m, z, xi); rows[z] = dict(sigma_kms=s, lamJ=P5.L.lamJ(z, s), lam_fs=P5.lam_fs(m, z, xi))
    ratio = max(rows[z]["lamJ"] for z in rows) / P5.L.JLINE
    return dict(rows=rows, ratio=ratio, pa5_word="PASSES" if ratio <= 1 else f"FAILS BY {ratio:.3g}")


def radiation(xi):
    dN = (G_F / 2) * xi ** 4
    met = dN <= NEFF_LINE * (1 + 1e-12)                  # xi_N^4 = 0.3 up to rounding
    return dict(dNeff=dN, met=bool(met), word="RADIATION LIMIT MET" if met else f"RADIATION LIMIT EXCEEDED BY {dN / NEFF_LINE:.3g}")


def abundance_word(P5, lo, hi, xi):
    mab = P5.m_abund(omega=OMEGA_D, g=G_F, xi=xi)
    w = "ABUNDANCE MASS INSIDE THE WINDOW" if lo <= mab <= hi else f"OUTSIDE (factor {max(lo / mab, mab / hi):.3g})"
    return dict(m_abund=mab, word=w)


def w2_w4(P5, f, H, w1):
    """W2, W3, W4 at the primary window's edges; NOT EVALUATED unless W1 (primary) reads A WINDOW EXISTS."""
    p = w1["P4"]["i_U"]
    if not p["word"].startswith("A WINDOW EXISTS"):
        return dict(evaluated=False, reason=f"W1 reads {p['word']}")
    lo, hi = p["m_low"], p["m_high"]; out = dict(evaluated=True, m_low=lo, m_high=hi, edges={}, abundance={}, radiation={})
    for xi_lab, xi in (("xi=1", 1.0), ("xi_N", XI_N)):
        out["abundance"][xi_lab] = abundance_word(P5, lo, hi, xi); out["radiation"][xi_lab] = radiation(xi)
    for e_lab, m in (("m_high", hi), ("m_low", lo)):
        R = budget(P5, H, f, m); vals = np.array(list(R.values())); med = float(np.median(vals))
        ent = dict(m=m, R=R, R_median=med, R_min=float(vals.min()), R_max=float(vals.max()), xi={})
        ds = P5.dsph_shift(f, m)[0]; b_ok = bool(ds <= DSPH_LINE)
        for xi_lab, xi in (("xi=1", 1.0), ("xi_N", XI_N)):
            S = S_supply(P5, m, xi)
            w2 = "BUDGET SUPPLIES" if med <= S else f"BUDGET SHORT (factor {med / S:.3g})"
            frac = S / COLD_RATIO; ce = cold_early(P5, m, xi)
            if frac < 1:
                ce_word = (f"NOT EVALUABLE (the fermion is {frac:.3g} of the cold amount; the rest is form B's cold field; "
                           f"no grader for a mixed early universe; PA5's number as if whole: {ce['pa5_word']})")
            else:
                ce_word = ce["pa5_word"]
            rad = out["radiation"][xi_lab]
            a_ok = rad["met"]
            if a_ok and b_ok: w4 = "REASON STATED; (a) AND (b) CLEAR"
            elif not a_ok and not b_ok: w4 = "FAILS AT (a) AND (b)"
            elif not a_ok: w4 = "FAILS AT (a)"
            else: w4 = "FAILS AT (b)"
            cand = bool(med <= S and rad["met"] and ce_word == "PASSES")
            stops = [k for k, bad in (("W2 budget", med > S), ("W3 radiation", not rad["met"]),
                                      ("W3 cold enough early", ce_word != "PASSES")) if bad]
            ent["xi"][xi_lab] = dict(xi=xi, S=S, fraction_of_cold=frac, W2=w2, cold_early=ce, W3_cold=ce_word,
                                     W4=dict(word=w4, a=rad["word"], b=f"dSph median shift {ds:.3g} vs {DSPH_LINE} -> {'CLEAR' if b_ok else 'FAILS'}",
                                             c="at zero mixing with neutrinos no laboratory search applies (stated reason, not a computed number)",
                                             d="NOT EVALUABLE (no framework-native grader for a hot share of the matter in structure); " + LCDM_INFO),
                                     candidate=cand, stops=stops)
        out["edges"][e_lab] = ent
    return out


# ====================================================================== stage 1
def parse_targets(P):
    """printed numbers: EIM1 stars-only no-gas D (rows K, G, C) and PA5's elliptical no-fermion mean (reading i, m 0.3)."""
    eim = open(os.path.join(P["EIM1"], "eim1.out")).read(); t = {}
    for f in FEET:
        t[f] = {}
        for row in ("K", "G", "C"):
            mm = re.search(rf"^\[{f}\] {row}\s+([+-]\d+\.\d+)\s", eim, re.M); t[f]["EIM1_" + row] = float(mm.group(1))
    pa5 = open(os.path.join(P["PA5"], "pa5.out")).read()
    secs = pa5.split("=====")[1:]
    for f, sec in zip(FEET, secs):
        assert f"[{f}]" in sec
        blk = sec[sec.index("P2/P3 reading (i)"):]
        mm = re.search(r"m\s+0\.3 \|.*?G3 ([+-]\d+\.\d+)", blk); t[f]["PA5_K"] = float(mm.group(1))
    return t, pa5


def stage1(repo, mutate):
    P = paths(repo); OUT = []
    def P_(s=""): print(s, flush=True); OUT.append(str(s))
    rel = lambda p: os.path.relpath(p, repo)
    P_(BANNER)
    P_(f"PA18 stage 1{' MUTATE (rows G and C fed Kroupa masses while labelled measured; K2 must FAIL)' if mutate else ''}: controls K1, K2, K3 of CRITERIA.md section 4. "
       "No threshold, window, budget or word for rows G or C with a fermion is computed. kappa = 1/2 and 5.41 FITTED; footings never pooled.")
    crit = os.path.join(HERE, "CRITERIA.md"); P_(f"CRITERIA.md sha256 {hashlib.sha256(open(crit, 'rb').read()).hexdigest()}")
    watch = [P[k] for k in ("PA5", "PA3", "EIM1", "QX28", "QX18", "QX5", "QX12", "QX10", "QX8")]
    snap0 = snapshot(watch)
    P5, P5A = load_pa5(P); EIM = load_eim1(P)
    worst = check_el_geometry(P5, EIM)
    P_(f"imports: {rel(os.path.join(P['PA5'], 'pa5.py'))} and pa5_abund.py by importlib (main guarded, not run); "
       f"{rel(os.path.join(P['EIM1'], 'eim1.py'))} definitions only (source up to its first print). Ellipticals: same 7 names, order and R_e in PA5 and EIM1; "
       f"EIM1 mode K vs PA5 Mbar at 2/4/8 R_e: max |ratio - 1| {worst:.1e}")
    R = dict(banner=BANNER, lane="PA18", stage="stage1", mutate=mutate, note="kappa = 1/2 and 5.41 FITTED; Path A; adopts nothing",
             criteria_sha256=hashlib.sha256(open(crit, "rb").read()).hexdigest(), per_foot={})
    tg, pa5_out = parse_targets(P)
    pa5j = json.load(open(os.path.join(P["PA5"], "pa5.json"))); pa5aj = json.load(open(os.path.join(P["PA5"], "pa5_abund.json")))
    ok = {}
    # ---------------- K3: PA5's own main blocks, in memory (cut before their file writes)
    NS5, out5 = exec_main_cut(os.path.join(P["PA5"], "pa5.py"), '    json.dump(RES, open(os.path.join(HERE, "pa5.json")')
    NSA, outA = exec_main_cut(os.path.join(P["PA5"], "pa5_abund.py"), '    json.dump(R, open(os.path.join(HERE, "pa5_abund.json")')
    ck5 = NS5["RES"]["checks"]; ckA = NSA["R"]["checks"]
    same5 = ("\n".join(NS5["OUT"]) + "\n") == pa5_out
    sameA = ("\n".join(NSA["OUT"]) + "\n") == open(os.path.join(P["PA5"], "pa5_abund.out")).read()
    k3 = bool(all(ck5.values()) and all(ckA.values()) and ck5 == pa5j["checks"] and ckA == pa5aj["checks"])
    ok["K3"] = k3
    P_(f"K3 PA5's checks through this lane's import (pa5.py main, in memory): {ck5}")
    P_(f"K3 PA5's P5 checks (pa5_abund.py main, in memory): {ckA}")
    P_(f"K3 (information) in-memory output byte-identical to the committed pa5.out: {same5}; to pa5_abund.out: {sameA}")
    P_(f"K3 C1, C2 (both footings), C3 pass and every twin (T0, MT1, MT2, MT3, T3, identity twin) bites, as recorded in pa5.json / pa5_abund.json -> {'PASS' if k3 else 'FAIL'}")
    R["K3"] = dict(pa5_checks=ck5, pa5_abund_checks=ckA, output_identical=dict(pa5=same5, pa5_abund=sameA), ok=k3)
    # abundance mass
    mab = P5.m_abund(); mab_ok = abs(mab - pa5aj["m_abund"]) <= 1e-12 * mab and f"{mab:.3f}" in open(os.path.join(P["PA5"], "pa5_abund.out")).read()
    P_(f"K1 abundance mass m_abund(omega 0.1196, g 2, xi 1) = {mab:.4f} eV vs pa5_abund.json {pa5aj['m_abund']:.4f} (printed in pa5_abund.out as {mab:.3f}: {'YES' if mab_ok else 'NO'}) -> {'PASS' if mab_ok else 'FAIL'}")
    k1_all = bool(mab_ok); k2_all = True
    for f in FEET:
        E = R["per_foot"][f] = {}
        P_(f"\n===== [{f}] a0 {P5.Q8.FOOT[f]:.5g} m/s^2")
        base = P5.hot_hosts(f)
        HK = hosts_for_row(P5, EIM, f, "K", base=base)
        # ---------------- K1: row K through this lane's machinery
        GS = galaxy_side(P5, f); wK = w1_row(P5, f, HK, GS)
        E5 = pa5j["per_foot"][f]; k1 = True; diffs = []
        for key, p in wK["P4"].items():
            q = E5["P4"][key]
            for nm in ("m_low", "m_high", "gap"):
                a, b = p[nm], q[nm]
                same = (a is None and b is None) or (a is not None and b is not None and abs(a - b) <= 1e-12 * abs(b))
                if not same: diffs.append(f"{key}.{nm} {a} vs {b}")
                k1 &= same
            for i in range(3):
                a, b = p["lows"][i], q["lows"][i]; same = (a is None and b is None) or (a is not None and b is not None and abs(a - b) <= 1e-12 * abs(b)); k1 &= same
            k1 &= p["word"] == q["word"]
            line = p4_line(key[0:key.index("_")], key[-1], p); inprint = line in pa5_out; k1 &= inprint
            P_(f"K1 row K {line}   [printed line in pa5.out: {'YES' if inprint else 'NO'}; pa5.json: {'SAME' if p['word'] == q['word'] else 'DIFFERS'}]")
        ho = wK["heldout"]; hl = heldout_line(ho); k1 &= ho["word"] == E5["heldout"]["word"] and hl in pa5_out
        P_(f"K1 row K {hl}   [printed line in pa5.out: {'YES' if hl in pa5_out else 'NO'}]")
        for nm, a, b in (("SPARC U m_high", GS["P1"]["U"]["m_high"], E5["P1"]["U_graded"]["m_high"]),
                         ("SPARC D m_high", GS["P1"]["D"]["m_high"], E5["P1"]["D_graded"]["m_high"]),
                         ("dSph m_high", GS["dSph"]["m_high"], E5["dSph"]["m_high"])):
            same = abs(a - b) <= 1e-12 * b; k1 &= same
            P_(f"K1 row K {nm} {a:.6g} vs pa5.json {b:.6g} -> {'SAME' if same else 'DIFFERS'}")
        if diffs: P_("K1 differences: " + "; ".join(diffs))
        P_(f"K1 [{f}] -> {'PASS' if k1 else 'FAIL'}")
        k1_all &= bool(k1)
        E["K1"] = dict(P4={k: dict(m_low=v["m_low"], m_high=v["m_high"], word=v["word"], lows=v["lows"], highs=v["highs"]) for k, v in wK["P4"].items()},
                       heldout=ho["word"], ok=bool(k1))
        # ---------------- K2: no fermion, elliptical gate mean, rows K, G, C
        dK = el_mean_no_fermion(P5, HK, f)
        rowsK2 = {"K": dK}
        for row in ("G", "C"):
            H = hosts_for_row(P5, EIM, f, row, mutate=mutate, base=base)
            rowsK2[row] = el_mean_no_fermion(P5, H, f)
        t = tg[f]
        cK = abs(dK - t["PA5_K"]) <= K2_TOL; cG = abs(rowsK2["G"] - t["EIM1_G"]) <= K2_TOL; cC = abs(rowsK2["C"] - t["EIM1_C"]) <= K2_TOL
        k2 = bool(cK and cG and cC); k2_all &= k2
        lab = " (MUTATE: fed Kroupa, labelled measured)" if mutate else ""
        P_(f"K2 no fermion (capacity zero), reading (i), mean of d over 7 ellipticals x (2, 4, 8 R_e):")
        P_(f"   row K {dK:+.4f} vs PA5 printed {t['PA5_K']:+.3f} (|diff| {abs(dK - t['PA5_K']):.4f}) -> {'PASS' if cK else 'FAIL'}; "
           f"vs EIM1 row K {t['EIM1_K']:+.4f} (information, |diff| {abs(dK - t['EIM1_K']):.5f})")
        P_(f"   row G{lab} {rowsK2['G']:+.4f} vs EIM1 printed {t['EIM1_G']:+.4f} (|diff| {abs(rowsK2['G'] - t['EIM1_G']):.4f}) -> {'PASS' if cG else 'FAIL'}")
        P_(f"   row C{lab} {rowsK2['C']:+.4f} vs EIM1 printed {t['EIM1_C']:+.4f} (|diff| {abs(rowsK2['C'] - t['EIM1_C']):.4f}) -> {'PASS' if cC else 'FAIL'}")
        P_(f"K2 [{f}] tolerance {K2_TOL} dex -> {'PASS' if k2 else 'FAIL'}")
        E["K2"] = dict(values=rowsK2, targets=t, ok=k2)
    ok["K1"] = bool(k1_all); ok["K2"] = bool(k2_all)
    snap1 = snapshot(watch)
    changed = sorted(rel(p) for p in set(snap0) | set(snap1) if snap0.get(p) != snap1.get(p))
    P_(f"\nimport hygiene: files changed under the imported lanes' folders during this run: {changed if changed else 'none'}")
    ok["no_writes_outside"] = not changed
    R["controls"] = ok
    ready = all(ok.values())
    if mutate:
        bites = not ok["K2"]
        P_(f"MUTATE: K2 {'FAILS as required -> BITES' if bites else 'PASSES -> DOES NOT BITE'}")
        R["mutate_bites"] = bool(bites)
    P_(f"controls {ok}")
    P_("Controls: READY" if ready else "Controls: NOT READY")
    if mutate:
        open(os.path.join(HERE, "pa18_stage1_MUTATE.out"), "w").write("\n".join(OUT) + "\n")
    else:
        json.dump(R, open(os.path.join(HERE, "pa18_stage1.json"), "w"), indent=1, default=_conv)
        open(os.path.join(HERE, "pa18_stage1.out"), "w").write("\n".join(OUT) + "\n")
    return ready


def _conv(o):
    if isinstance(o, (np.floating, np.bool_, np.integer)): return o.item()
    if isinstance(o, set): return sorted(o)
    raise TypeError(type(o))


# ====================================================================== stage 2
def stage2(repo):
    P = paths(repo); OUT = []
    def P_(s=""): print(s, flush=True); OUT.append(str(s))
    P_(BANNER)
    s1p = os.path.join(HERE, "pa18_stage1.json")
    s1 = json.load(open(s1p)) if os.path.exists(s1p) else None
    if s1 is None or s1.get("mutate") or not all(s1["controls"].values()):
        P_("PA18 stage 2: stage 1 is not READY (pa18_stage1.json missing, a MUTATE run, or a control failed). No word.")
        P_("Controls: NOT READY"); return False
    P_("PA18 stage 2: W1-W4 of CRITERIA.md section 3, per footing and row (K control, G measured central value, C measured gradient). "
       "kappa = 1/2 and 5.41 FITTED; footings never pooled. A pass would not be an adoption. Adopts nothing.")
    P_(f"stage 1 controls: {s1['controls']}; CRITERIA.md sha256 {s1['criteria_sha256']}")
    P5, P5A = load_pa5(P); EIM = load_eim1(P); check_el_geometry(P5, EIM)
    R = dict(banner=BANNER, lane="PA18", stage="stage2", note="kappa = 1/2 and 5.41 FITTED; Path A; adopts nothing", per_foot={},
             xi_N=XI_N, m_abund={"xi=1": P5.m_abund(omega=OMEGA_D, g=G_F, xi=1.0), "xi_N": P5.m_abund(omega=OMEGA_D, g=G_F, xi=XI_N)})
    P_(f"m_abund (omega {OMEGA_D}, g {G_F:g}): xi = 1 {R['m_abund']['xi=1']:.4g} eV; xi_N = 0.3^(1/4) = {XI_N:.4f}: {R['m_abund']['xi_N']:.4g} eV. "
       "W2 assumption: a cluster holds at most the cosmic share of a species that does not cool.")
    lane = {}
    for f in FEET:
        E = R["per_foot"][f] = {}
        P_(f"\n===== [{f}] a0 {P5.Q8.FOOT[f]:.5g} m/s^2")
        base = P5.hot_hosts(f); GS = galaxy_side(P5, f)
        P_(f"galaxies (row-independent): SPARC U m_high {fmt(GS['P1']['U']['m_high'])}, D {fmt(GS['P1']['D']['m_high'])}; dSph m_high {fmt(GS['dSph']['m_high'])}")
        for row in ROWS:
            H = hosts_for_row(P5, EIM, f, row, base=base)
            d0 = el_mean_no_fermion(P5, H, f)
            w1 = w1_row(P5, f, H, GS)
            P_(f"--- row {row} ({ {'K': 'PA5 Kroupa, control', 'G': 'measured central value galaxy-wide', 'C': 'measured gradient'}[row] }); elliptical mean with no fermion {d0:+.4f}")
            inf = w1["hot"]["i"]["unlimited"]
            P_(f"   reading (i) unlimited ceiling: X-COP {inf['X_mean']:+.3f}/{inf['X_rms']:.3f} {'P' if inf['G4'] else 'F'}, G3 {inf['G3_D']:+.3f} {'P' if inf['G3'] else 'F'}, "
               f"groups [{inf['G_fst1']:+.3f},{inf['G_fst0']:+.3f}] {'P' if inf['G5'] else 'F'}")
            for key, p in w1["P4"].items():
                P_(f"   W1 {'(primary) ' if key == 'i_U' else '(reported) '}" + p4_line(key[0:key.index('_')], key[-1], p))
            P_("   W1 " + heldout_line(w1["heldout"]))
            if row == "K":
                same = w1["P4"]["i_U"]["word"] == json.load(open(os.path.join(P["PA5"], "pa5.json")))["per_foot"][f]["P4"]["i_U"]["word"]
                P_(f"   row K returns PA5's word: {'YES' if same else 'NO'}")
            rest = w2_w4(P5, f, H, w1)
            if not rest["evaluated"]:
                P_(f"   W2, W3, W4: NOT EVALUATED ({rest['reason']})")
            else:
                for xl in ("xi=1", "xi_N"):
                    P_(f"   W3 [{xl}] abundance mass {rest['abundance'][xl]['m_abund']:.4g} eV -> {rest['abundance'][xl]['word']}; "
                       f"Delta N_eff {rest['radiation'][xl]['dNeff']:.4g} -> {rest['radiation'][xl]['word']}")
                for el in ("m_high", "m_low"):
                    ent = rest["edges"][el]
                    P_(f"   at {el} = {ent['m']:.4g} eV: X-COP R = M_f/M_b at the outermost point: median {ent['R_median']:.4g}, range [{ent['R_min']:.4g}, {ent['R_max']:.4g}] "
                       "(" + ", ".join(f"{k} {v:.3g}" for k, v in ent["R"].items()) + ")")
                    for xl in ("xi=1", "xi_N"):
                        x = ent["xi"][xl]; ce = x["cold_early"]
                        P_(f"      [{xl}] S = {x['S']:.4g} per baryon ({x['fraction_of_cold']:.3g} of the cold amount) -> W2 {x['W2']}")
                        P_(f"      [{xl}] W3 cold enough early: z 10 lambda_J {ce['rows'][10]['lamJ']:.3g} Mpc, z 1089 {ce['rows'][1089]['lamJ']:.3g} Mpc vs {P5.L.JLINE:.3f} -> {x['W3_cold']}")
                        P_(f"      [{xl}] W4 {x['W4']['word']}: (a) {x['W4']['a']}; (b) {x['W4']['b']}; (c) {x['W4']['c']}; (d) {x['W4']['d']}")
                        P_(f"      [{xl}] -> " + ("A CANDIDATE ON THE ROWS GRADED HERE" if x["candidate"] else "not a candidate; stopped by " + ", ".join(x["stops"])))
            E[row] = dict(no_fermion_mean=d0, W1=w1, rest=rest)
            if not rest["evaluated"]:
                lane[(f, row)] = dict(W1=w1["P4"]["i_U"]["word"], candidate=None, stop="W1 (" + w1["P4"]["i_U"]["word"] + ")")
            else:
                cands = [(el, xl) for el in ("m_high", "m_low") for xl in ("xi=1", "xi_N") if rest["edges"][el]["xi"][xl]["candidate"]]
                stops = sorted({s for el in ("m_high", "m_low") for xl in ("xi=1", "xi_N") for s in rest["edges"][el]["xi"][xl]["stops"]})
                lane[(f, row)] = dict(W1=w1["P4"]["i_U"]["word"], candidate=cands or None,
                                      stop=None if cands else "; ".join(f"{el} {xl}: " + ", ".join(rest["edges"][el]["xi"][xl]["stops"])
                                                                        for el in ("m_high", "m_low") for xl in ("xi=1", "xi_N")),
                                      W2={f"{el} {xl}": rest["edges"][el]["xi"][xl]["W2"] for el in ("m_high", "m_low") for xl in ("xi=1", "xi_N")},
                                      W3={f"{el} {xl}": (rest["radiation"][xl]["word"], rest["edges"][el]["xi"][xl]["W3_cold"]) for el in ("m_high", "m_low") for xl in ("xi=1", "xi_N")},
                                      W4={f"{el} {xl}": rest["edges"][el]["xi"][xl]["W4"]["word"] for el in ("m_high", "m_low") for xl in ("xi=1", "xi_N")},
                                      stops_union=stops)
    P_("\n===== LANE LINE")
    P_("W1 (canonical / alt): " + "; ".join(f"row {row}: {lane[('canonical', row)]['W1']} / {lane[('alt', row)]['W1']}" for row in ROWS))
    for row in [r_ for r_ in ROWS if r_ != "K"]:
        for f in FEET:
            L_ = lane[(f, row)]
            if L_["candidate"]:
                P_(f"row {row} [{f}]: A CANDIDATE ON THE ROWS GRADED HERE at " + ", ".join(f"{el} {xl}" for el, xl in L_["candidate"]))
            else:
                P_(f"row {row} [{f}]: no candidate; stopped by {L_['stop']}")
            if "W2" in L_:
                P_(f"   W2 {L_['W2']}")
                P_(f"   W3 {L_['W3']}")
                P_(f"   W4 {L_['W4']}")
    R["lane"] = {f"{f}|{row}": v for (f, row), v in lane.items()}
    P_("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Changes no gate word. Adopts nothing.")
    json.dump(R, open(os.path.join(HERE, "pa18_stage2.json"), "w"), indent=1, default=_conv)
    open(os.path.join(HERE, "pa18_stage2.out"), "w").write("\n".join(OUT) + "\n")
    return True


if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) < 2 or a[1] not in ("stage1", "stage2") or any(x not in ("--mutate",) for x in a[2:]) or (a[1] == "stage2" and "--mutate" in a):
        sys.exit("usage: python3 -I -B pa18.py <repo_root> stage1 [--mutate] | stage2")
    repo = os.path.abspath(a[0])
    if a[1] == "stage1":
        ok = stage1(repo, "--mutate" in a[2:])
        sys.exit(0)
    else:
        sys.exit(0 if stage2(repo) else 1)
