#!/usr/bin/env python3
"""MWK2: G12 on MWH1's halo-free census corners with form B's own law in place of CFG553's nu_mono.

Criteria: FROZEN_CRITERIA.md (committed alone, fdb3a8d607; sha256 pinned below).

  python3 -B mwk2.py build <tag> <kernel>   kernel in mono, law: MWH1's tab route (MWC1's hook, MWH1's shape E, MWS1's
                                            mws1_tab.py read-only); law = one substitution in cfg514's nu_mono as read.
                                            Writes <kernel>/tab_<tag>.json inside this lane only.
  python3 -B mwk2.py run                    every build (3 at a time, nice 10), then grade
  python3 -B mwk2.py grade                  controls K0-K5, twins, words, information -> mwk2.out / mwk2.json
  MWK2_MUTATE=1 python3 -B mwk2.py mutate   law builds of H1-H3 with the substitution silently skipped; K4 must FAIL
                                            (bite) -> mwk2_MUTATE.out; exit 0 on bite, 1 otherwise

kappa = 1/2 and 5.41 FITTED; footings never pooled; rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import contextlib, hashlib, importlib.util, io, json, math, os, subprocess, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "2")
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CRIT = os.path.join(HERE, "FROZEN_CRITERIA.md")
CRIT_SHA = "bc3425a5f637a5d2a4aa95f1deb23964cf0876afad9719a0caece23bbadcae7c"
MWH1R = os.path.join(ROOT, "closure_2026_12_07/MWH1_halo_free_mw_census/run")
MWC1R = os.path.join(ROOT, "closure_2026_12_07/MWC1_milky_way_census_bracket/run")
MWS1R = os.path.join(ROOT, "closure_2026_12_07/MWS1_milky_way_stellar_mass_census/run")
MWB1_PY = os.path.join(ROOT, "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py")
LFL1_PY = os.path.join(ROOT, "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py")
SB1 = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json")
MWD1 = os.path.join(ROOT, "closure_2026_12_03/MWD1_milky_way_decision_design/run/mwd1_dr4_mwb1.json")
MWK1_SIMPLE = os.path.join(ROOT, "closure_2026_12_04/MWK1_kernel_census_and_milky_way_regrade/mwk1_rows_simple.json")
MWK1_CORE = os.path.join(ROOT, "closure_2026_12_04/MWK1_kernel_census_and_milky_way_regrade/mwk1_core.py")

CORNERS = ("H1", "H2", "H3")
POINTS = ("QH1", "QH2", "QH3")
FLIPTAGS = ("P_mcm_3.65", "P_mcm_3.70", "P_mcm_4.15", "P_mcm_4.20", "P_lian_4.00", "P_lian_4.05", "P_lian_4.60", "P_lian_4.65")
TAGS = CORNERS + POINTS + ("mcm",) + FLIPTAGS
FLIP_PAIRS = (("mcm", "canonical", "4.15", "4.20"), ("mcm", "alt", "3.65", "3.70"),
              ("lian", "canonical", "4.60", "4.65"), ("lian", "alt", "4.00", "4.05"))
MWC1_FLIPS = {"mcm|canonical": 4.165e10, "mcm|alt": 3.692e10, "lian|canonical": 4.604e10, "lian|alt": 4.033e10}
FOOTS = ("canonical", "alt")
GAP = -9.0
OLD = "return 1.0 / (-np.expm1(-np.sqrt(y)))"
NEW = "return 0.5 + np.sqrt(0.25 + 1.0 / y)"
MUT = os.environ.get("MWK2_MUTATE") == "1"


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def tabpath(tag, kernel):
    return os.path.join(HERE, kernel, f"tab_{tag}.json")


# ------------------------------------------------------------------ build (one tag, one kernel, fresh interpreter)
def build(tag, kernel):
    assert kernel in ("mono", "law", "law_MUTATE"), kernel
    sys.path.insert(0, MWC1R)
    import mwc1_common as M                                     # read-only import (MWC1's hook)
    sys.path.insert(0, MWH1R)
    import mwh1_shapes                                          # noqa: F401  (MWH1's shape E, in memory)
    IN = json.load(open(os.path.join(MWH1R, "mwh1_inputs.json")))["census"]
    M.CENSUS = {k: (v["M"], v["err"]) for k, v in IN.items()}
    M.SPEC = {k: v["spec"] for k, v in IN.items()}
    od = os.path.join(HERE, kernel)
    os.makedirs(od, exist_ok=True)
    M.HERE = M.HERE_RUN = od
    M.set_tag(tag)
    sys.modules["mws1_common"] = M
    for k in ("MWS1_MUTATE", "CFG553_MUTATE", "CFG532_MUTATE", "KAP1_MUTATE", "MWB1_MUTATE", "LFL1_MUTATE"):
        os.environ.pop(k, None)
    if kernel == "law":
        M.PATCHES["cfg514_directional.py"] = (OLD, NEW)        # criteria section 2: the one extra substitution
    # kernel "law_MUTATE": the substitution is silently skipped (criteria section 4, MUTATE)
    M.install()
    src = M._open(os.path.join(MWS1R, "mws1_tab.py")).read()
    fake = os.path.join(od, "mws1_tab.py")                      # three levels below the root, as MWH1's run/ is
    assert os.path.abspath(os.path.join(os.path.dirname(fake), "..", "..", "..")) == ROOT
    sys.argv = [os.path.basename(fake), tag]
    code = 0
    with contextlib.redirect_stdout(io.StringIO()) as buf:
        try:
            exec(compile(src, f"mws1_tab.py[MWK2 {kernel}]", "exec"), {"__file__": fake, "__name__": "__main__"})
        except SystemExit as e:
            code = e.code or 0
    log = M.PATCH_LOG
    want = "cfg514_directional.py" in log
    print(f"MWK2 build {tag} {kernel}: census {M.CENSUS[tag][0]:.4e} +- {M.CENSUS[tag][1]:.4e}; patched reads {log}; "
          f"kernel substituted {want}; exit {code}", flush=True)
    if kernel == "law" and not want:
        raise SystemExit("law build without the kernel substitution")
    return 0


# ------------------------------------------------------------------ grading helpers
def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); mod = importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()):
        spec.loader.exec_module(mod)
    return mod


def g12(MW, LF, d, A):
    """MWS1's G12 block (mws1_rows.py:51-71) as a function: MWB1 rows + LFL1 vector on one table and one curve."""
    S = MW.Sealed(d); H = LF.Halo(S)
    mwb = MW.score_analysis(S, A)
    with contextlib.redirect_stdout(io.StringIO()):
        lfl = LF.score(S, H, A)
    out = {}
    for f in FOOTS:
        labs = mwb[f]["labels"]; dt = lfl[f]["detail"]
        excl = [q for q, l in labs.items() if "EXCLUDED" in l]
        out[f] = dict(delta=float(dt["delta"]), chi2_F=float(dt["chi2_F"]), s_F=float(dt["s_F"]), chi2_L=[float(c) for c in dt["chi2_L"]],
                      chi2_L_best=float(dt["chi2_L_best"]), best_mass=float(dt["best_mass"]), excl=excl, mwb1=labs,
                      lfl1_vector=lfl[f]["labels"]["vector"])
        out[f]["word"] = word(out[f])
    return out, S, H


def word(g):
    """MWH1 criteria 3.1 (mwh1_grade.py:38-44), unchanged."""
    if g["excl"]:
        return "FAILS"
    d = g["delta"]
    if abs(d - GAP) < 1.0:
        return "ON THE KNIFE EDGE"
    return "PASSES" if d >= -8.0 else "FAILS"


def census_word(ws):
    vals = [ws[c] for c in CORNERS]
    if len(set(vals)) == 1:
        return f"G12 ON THE HALO-FREE CENSUS {vals[0]}"
    return "BRACKETS THE FLIP (" + ", ".join(f"{c} {ws[c]}" for c in CORNERS) + ")"


def flat(x, pre=""):
    """every number in a nested dict / list, keyed by path"""
    out = {}
    if isinstance(x, dict):
        for k, v in x.items():
            out.update(flat(v, f"{pre}/{k}"))
    elif isinstance(x, list):
        for i, v in enumerate(x):
            out.update(flat(v, f"{pre}[{i}]"))
    elif isinstance(x, (int, float)) and not isinstance(x, bool):
        out[pre] = float(x)
    return out


def maxrel(a, b):
    fa, fb = flat(a), flat(b)
    if set(fa) != set(fb):
        return float("inf"), sorted(set(fa) ^ set(fb))[:5]
    m = 0.0
    for k in fa:
        x, y = fa[k], fb[k]
        if math.isnan(x) and math.isnan(y):
            continue
        den = max(abs(x), abs(y), 1e-300)
        m = max(m, abs(x - y) / den if (x != y) else 0.0)
    return m, []


def nu_mono_ref(y):
    y = np.maximum(y, 1e-30)
    return 1.0 / (-np.expm1(-np.sqrt(y)))


def nu_law_sub(y):
    """the substituted line, executed as text"""
    ns = {"np": np}
    exec("def f(y):\n    y = np.maximum(y, 1e-30)\n    " + NEW + "\n", ns)
    return ns["f"](y)


# ------------------------------------------------------------------ grade
def grade():
    LOG = []

    def P(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

    ok_c = sha(CRIT) == CRIT_SHA
    P("MWK2: G12 on MWH1's halo-free census corners with form B's own law nu = 1/2 + sqrt(1/4 + 1/y) in place of CFG553's nu_mono")
    P(f"criteria FROZEN_CRITERIA.md sha256 {sha(CRIT)[:16]} ({'matches' if ok_c else 'MISMATCH'}); mwk2.py sha256 {sha(os.path.abspath(__file__))[:16]}")
    P("kappa = 1/2 and 5.41 FITTED; footings never pooled; rule 6 and P9 stay ADOPTED. Self-built curve. Adopts nothing;"
      " GTL1's G12 word and MWH1's census word change only by the owner's dated decision.")
    if not ok_c:
        raise SystemExit("criteria sha mismatch")
    for k in ("MWB1_MUTATE", "LFL1_MUTATE"):
        os.environ.pop(k, None)
    MW = load("mwb1_score", MWB1_PY); LF = load("lfl1_score", LFL1_PY)
    A = json.load(open(SB1)); AD = json.load(open(MWD1))
    P(f"curve SB1 sha256 {sha(SB1)[:16]}; MWD1 curve sha256 {sha(MWD1)[:16]} (beside, information)")
    tabs = {k: {t: json.load(open(tabpath(t, k))) for t in TAGS} for k in ("mono", "law")}
    for k in ("mono", "law"):
        P(f"{k} tables: " + ", ".join(f"{t} {sha(tabpath(t, k))[:10]}" for t in TAGS))
    C = {}

    # K0 the law as substituted
    y = np.geomspace(1e-4, 1e4, 300)
    nl, nm = nu_law_sub(y), nu_mono_ref(y)
    src = open(MWK1_CORE).read(); i = src.index("def nu_simple(y):"); j = src.index("\n\n\n", i)
    ns = {"np": np}; exec(src[i:j], ns); simple = ns["nu_simple"](y); k0c = float(np.max(np.abs(nl - simple)))   # MWK1's text, not its heavy core
    phi = (1 + math.sqrt(5)) / 2
    k0a = abs(float(nu_law_sub(np.array([1.0]))[0]) - phi)
    C["K0"] = k0a < 1e-12 and bool(np.all(nl >= nm)) and k0c <= 1e-15
    P(f"K0 law as substituted: |nu(1) - golden| {k0a:.1e}; nu_law >= nu_mono at all 300 y: {bool(np.all(nl >= nm))} "
      f"(min nu_law - nu_mono {float(np.min(nl - nm)):.3e}); vs MWK1 nu_simple max |dev| {k0c:.1e} -> {'PASS' if C['K0'] else 'FAIL'}")

    # K1 mono builds equal MWH1's committed tables
    k1 = {}
    for t in TAGS:
        ref = json.load(open(os.path.join(MWH1R, f"tab_{t}.json")))
        m1, d1 = maxrel(tabs["mono"][t]["predictions"], ref["predictions"]); m2, d2 = maxrel(tabs["mono"][t]["bands"], ref["bands"])
        k1[t] = max(m1, m2)
    C["K1"] = all(v <= 1e-12 for v in k1.values())
    P(f"K1 mono builds = MWH1's committed tab_<tag>.json (predictions + bands): max rel dev {max(k1.values()):.1e} over {len(k1)} tags -> {'PASS' if C['K1'] else 'FAIL'}")

    # score everything on SB1
    R = {k: {} for k in ("mono", "law")}; SH = {}
    for k in ("mono", "law"):
        for t in TAGS:
            R[k][t], S_, H_ = g12(MW, LF, tabs[k][t], A)
            SH[(k, t)] = (S_, H_)

    # K2 mono Deltas and words = MWH1's
    G = json.load(open(os.path.join(MWH1R, "mwh1_grade.json")))
    k2d, k2w = 0.0, True
    for t in CORNERS + POINTS:
        rows = json.load(open(os.path.join(MWH1R, "out", t, "rows.json")))["G12"]
        for f in FOOTS:
            k2d = max(k2d, abs(R["mono"][t][f]["delta"] - rows[f]["delta"]))
    for c in CORNERS:
        for f in FOOTS:
            g = G["corners"][c]["g12"][f]
            k2w &= R["mono"][c][f]["word"] == g["word"] and R["mono"]["Q" + c][f]["word"] == g["point_word"]
    C["K2"] = k2d <= 1e-9 and k2w
    P(f"K2 mono Deltas vs MWH1 rows.json (H1-H3, QH1-QH3): max |dev| {k2d:.1e}; corner and point words equal MWH1's grade: {k2w} -> {'PASS' if C['K2'] else 'FAIL'}")

    # K3 the kernel touches form B only
    k3 = 0.0
    for t in TAGS:
        k3 = max(k3, maxrel(tabs["law"][t]["predictions"]["footing_independent"], tabs["mono"][t]["predictions"]["footing_independent"])[0])
        k3 = max(k3, maxrel(tabs["law"][t]["baryon_variants"], tabs["mono"][t]["baryon_variants"])[0])
        Hl, Hm = SH[("law", t)][1], SH[("mono", t)][1]
        for i in Hm.tab:
            k3 = max(k3, float(np.max(np.abs(Hl.tab[i] - Hm.tab[i]) / np.maximum(np.abs(Hm.tab[i]), 1e-300))))
    has_nfw = all("NFW" in tabs["mono"][t]["predictions"]["footing_independent"] for t in TAGS)
    C["K3"] = k3 <= 1e-12 and has_nfw
    P(f"K3 NFW predictions, baryon_variants and LFL1's predicted-halo table: law vs mono max rel dev {k3:.1e} (NFW present: {has_nfw}) -> {'PASS' if C['K3'] else 'FAIL'}")

    # K4 the kernel really changed
    k4min, k4 = k4_check(tabs["law"], tabs["mono"], TAGS)
    C["K4"] = k4
    P(f"K4 law RM-v P2 Vc_R0 minus mono, every variant and footing of every tag: min {k4min:+.3f} km/s (line > 0.5) -> {'PASS' if k4 else 'FAIL'}")

    # K5 mcm law build on SB1 = MWK1's nu_simple numbers
    mk = json.load(open(MWK1_SIMPLE))["LFL1"]
    k5 = 0.0
    for f in FOOTS:
        for a, b in (("chi2_F", "chi2_F"), ("s_F", "s_F"), ("delta", "delta")):
            x, yv = R["law"]["mcm"][f][a], float(mk[f][b])
            k5 = max(k5, abs(x - yv) / max(abs(yv), 1e-12))
    C["K5"] = k5 <= 1e-6
    P(f"K5 mcm law build on SB1 vs MWK1 nu_simple (chi2_F, s_F, Delta per footing): max rel dev {k5:.1e} -> {'PASS' if C['K5'] else 'FAIL'}"
      f"  [canonical {R['law']['mcm']['canonical']['delta']:+.4f} vs {mk['canonical']['delta']:+.4f}; alt {R['law']['mcm']['alt']['delta']:+.4f} vs {mk['alt']['delta']:+.4f}]")
    controls_ok = all(C.values())
    P("controls: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in C.items()) + f" -> {'ALL PASS' if controls_ok else 'NOT ALL PASS'}")

    # twins on H2 law
    S2, H2_ = SH[("law", "H2")]
    mid = len(S2.sg) // 2
    c = A["curve"]; Rm = np.array(c["R"], float); R0 = float(A["R0_kpc"]); Reff = Rm * 8.122 / R0
    keep = (Reff >= S2.Rc[0]) & (Reff <= S2.Rc[-1])
    iM = [round(m / 1e10) for m in LF.MASSES].index(101)       # M200 1.01e12 (criteria section 5)
    tw = {}
    for name in ("T-F", "T-L"):
        res = {}
        for f in FOOTS:
            truth = (S2.curve("RMv", f, Reff[keep]) if name == "T-F" else H2_.curve(str(iM), f, Reff[keep]))[mid]
            Asyn = {"R0_kpc": R0, "curve": {"R": list(Rm[keep]), "V": list(truth), "sigma_stat": list(np.array(c["sigma_stat"], float)[keep]),
                                            "norm_frac": float(c.get("norm_frac", 0.0)), "R_stretch_frac": float(c.get("R_stretch_frac", 0.0))}}
            g, _, _ = g12(MW, LF, tabs["law"]["H2"], Asyn)
            ok = (g[f]["delta"] > 0 and not g[f]["excl"]) if name == "T-F" else (g[f]["delta"] < 0)
            res[f] = dict(delta=g[f]["delta"], excl=g[f]["excl"], ok=bool(ok))
        tw[name] = res
        P(f"twin {name} (H2 law, truth = {'form B RM-v at s1' if name == 'T-F' else f'predicted halo M200 {LF.MASSES[iM] / 1e12:.2f}e12 at s1'}): "
          + "; ".join(f"[{f}] Delta {res[f]['delta']:+.2f}, excluded {res[f]['excl']}" for f in FOOTS)
          + f" -> {'PASS' if all(r['ok'] for r in res.values()) else 'FAIL'}")
    twins_ok = all(r["ok"] for t in tw.values() for r in t.values())

    # words
    P("")
    P("== G12 per corner (SB1, band convention = headline; point convention beside). Delta = chi2_halo_best - chi2_formB")
    out = dict(controls=C, controls_ok=controls_ok, twins=tw, twins_ok=twins_ok, k1=k1, scores=R, words={}, mwh1_words={})
    for f in FOOTS:
        wl = {c: R["law"][c][f]["word"] for c in CORNERS}; wm = {c: R["mono"][c][f]["word"] for c in CORNERS}
        for c in CORNERS:
            gl, gm = R["law"][c][f], R["mono"][c][f]
            ql, qm = R["law"]["Q" + c][f], R["mono"]["Q" + c][f]
            P(f"  [{f}] {c}: law Delta {gl['delta']:+.2f} (chi2 F {gl['chi2_F']:.2f} s {gl['s_F']:.4f}; halo best {gl['chi2_L_best']:.2f} at {gl['best_mass'] / 1e12:.2f}e12;"
              f" excluded {gl['excl']}) -> {gl['word']}   | nu_mono {gm['delta']:+.2f} {gm['excl']} -> {gm['word']}   => {'HOLDS' if gl['word'] == gm['word'] else 'MOVES'}"
              f"   [point: law {ql['delta']:+.2f} {ql['word']}; mono {qm['delta']:+.2f} {qm['word']}]")
        cw_l, cw_m = census_word(wl), census_word(wm)
        lane = f"G12 ON THE HALO-FREE CENSUS WITH FORM B'S LAW: {cw_l}"
        if not controls_ok:
            lane = f"NO VERDICT (CONTROL); as computed: {lane}"
        elif not twins_ok:
            lane = f"NO VERDICT (TWIN); as computed: {lane}"
        out["words"][f] = lane; out["mwh1_words"][f] = cw_m
        P(f"[{f}] LANE WORD: {lane}")
        P(f"[{f}]   beside, MWH1 on nu_mono (rebuilt here): {cw_m}; corners " + ", ".join(f"{c} {'HOLDS' if wl[c] == wm[c] else 'MOVES'}" for c in CORNERS))

    # information: kernel size
    P("")
    P("== information: kernel size, RM-v at B1_s1, law minus nu_mono (km/s)")
    ks = {}
    for c in CORNERS:
        for f in FOOTS:
            pl = tabs["law"][c]["predictions"][f]["RMv"]["B1_s1"]["P2"]; pm = tabs["mono"][c]["predictions"][f]["RMv"]["B1_s1"]["P2"]
            ks[f"{c}|{f}"] = dict(R0=pl["Vc_R0"] - pm["Vc_R0"], V20=pl["V20"] - pm["V20"])
            P(f"  [{f}] {c}: Vc(R0) {pm['Vc_R0']:.2f} -> {pl['Vc_R0']:.2f} ({pl['Vc_R0'] - pm['Vc_R0']:+.2f}); V20 {pm['V20']:.2f} -> {pl['V20']:.2f} ({pl['V20'] - pm['V20']:+.2f})")
    out["kernel_size"] = ks

    # information: flip masses
    P("")
    P("== information: G12 flip masses on the point census (Delta = -9 crossing, MWC1's definition)")
    fl = {}
    for shape, f, lo, hi in FLIP_PAIRS:
        m = [float(lo) * 1e10, float(hi) * 1e10]
        dd = {k: [R[k][f"P_{shape}_{x}"][f]["delta"] for x in (lo, hi)] for k in ("mono", "law")}
        row = {}
        for k in ("mono", "law"):
            d0, d1 = dd[k]; sl = (d1 - d0) / (m[1] - m[0])
            mf = m[0] + (GAP - d0) / sl
            ext = not (min(d0, d1) <= GAP <= max(d0, d1))
            row[k] = dict(M_flip=mf, deltas=dd[k], extrapolated=ext)
        fl[f"{shape}|{f}"] = row
        P(f"  {shape} shape [{f}]: Delta at {lo} / {hi}e10: mono {dd['mono'][0]:+.2f} / {dd['mono'][1]:+.2f} -> M_flip {row['mono']['M_flip'] / 1e10:.3f}e10"
          f" (MWC1 {MWC1_FLIPS[shape + '|' + f] / 1e10:.3f}); law {dd['law'][0]:+.2f} / {dd['law'][1]:+.2f} -> M_flip {row['law']['M_flip'] / 1e10:.3f}e10"
          + (" EXTRAPOLATED" if row["law"]["extrapolated"] else "") + f"; shift {(row['law']['M_flip'] - row['mono']['M_flip']) / 1e10:+.3f}e10")
    out["flips"] = fl

    # information: MWD1's curve beside
    P("")
    P("== information: MWD1's design-B curve on the corners (MWD1's distance gates failed: no word)")
    md = {}
    for k in ("mono", "law"):
        md[k] = {}
        for c in CORNERS:
            g, _, _ = g12(MW, LF, tabs[k][c], AD)
            md[k][c] = {f: dict(delta=g[f]["delta"], excl=g[f]["excl"], word=g[f]["word"]) for f in FOOTS}
    for f in FOOTS:
        P(f"  [{f}] " + "; ".join(f"{c}: law {md['law'][c][f]['delta']:+.2f} {md['law'][c][f]['word']} (mono {md['mono'][c][f]['delta']:+.2f} {md['mono'][c][f]['word']})" for c in CORNERS))
    out["mwd1"] = md
    P("")
    P("Stated: the census lanes' (MWS1, MWS2, MWC1, MWH1) G12 numbers were built on CFG553's nu_mono; this lane rebuilds them on"
      " the law only. GTL1's G12 word and MWH1's census word are not changed here. Adopts nothing.")
    json.dump(out, open(os.path.join(HERE, "mwk2.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "mwk2.out"), "w").write("\n".join(LOG) + "\n")
    return 0 if (controls_ok and twins_ok) else 2


def k4_check(law, mono, tags):
    mn = float("inf")
    for t in tags:
        for f in FOOTS:
            for v, pl in law[t]["predictions"][f]["RMv"].items():
                mn = min(mn, pl["P2"]["Vc_R0"] - mono[t]["predictions"][f]["RMv"][v]["P2"]["Vc_R0"])
    return mn, mn > 0.5


def mutate():
    LOG = []
    tags = CORNERS
    procs = [subprocess.run([sys.executable, "-B", os.path.abspath(__file__), "build", t, "law_MUTATE"], capture_output=True, text=True) for t in tags]
    for p in procs:
        LOG.append(p.stdout.strip())
    law = {t: json.load(open(tabpath(t, "law_MUTATE"))) for t in tags}
    mono = {t: json.load(open(tabpath(t, "mono"))) for t in tags}
    mn, ok = k4_check(law, mono, tags)
    bite = not ok
    LOG.append(f"MUTATE (kernel substitution silently skipped in the law build of H1-H3): K4 min law - mono Vc_R0 {mn:+.3f} km/s -> K4 {'PASS' if ok else 'FAIL'}"
               f" -> MUTATE {'BITES' if bite else 'DOES NOT BITE'}")
    print("\n".join(LOG))
    open(os.path.join(HERE, "mwk2_MUTATE.out"), "w").write("\n".join(LOG) + "\n")
    return 0 if bite else 1


def run_all():
    jobs = [(t, k) for k in ("mono", "law") for t in TAGS]
    cmd = lambda t, k: ["nice", "-n", "10", sys.executable, "-B", os.path.abspath(__file__), "build", t, k]
    running, logs = [], []
    while jobs or running:
        while jobs and len(running) < 3:
            t, k = jobs.pop(0); running.append((t, k, subprocess.Popen(cmd(t, k), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)))
        t, k, p = running.pop(0); o, _ = p.communicate()
        last = [l for l in o.splitlines() if l.startswith("MWK2 build")]
        print(last[-1] if last else f"MWK2 build {t} {k}: NO STATUS LINE (rc {p.returncode})\n{o[-2000:]}", flush=True)
        logs.append(o)
        if p.returncode != 0:
            raise SystemExit(f"build {t} {k} failed")
    return grade()


if __name__ == "__main__":
    step = sys.argv[1]
    if step == "build":
        sys.exit(build(sys.argv[2], sys.argv[3]))
    if step == "run":
        sys.exit(run_all())
    if step == "grade":
        sys.exit(grade())
    if step == "mutate":
        assert MUT, "set MWK2_MUTATE=1"
        sys.exit(mutate())
    raise SystemExit(f"unknown step {step}")
