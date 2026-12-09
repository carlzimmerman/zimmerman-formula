"""
HLD1 core: the frozen independent hold-out for speed-free correction formulas F (SRF2 survivors, MUT1 keys).

Builds the hold-out rows with SRF2's exact feature recipe (srf2_core.feats_of, imported, never copied), the form-B
residual D on each footing, the row's own (nu, y) for the three entries, and the frozen per-set grade.
Criteria: FROZEN_CRITERIA.md (committed alone, before any SRF2 / MUT1 survivor was opened).  No network.
Footings never pooled.  Adopts nothing.  kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, math, csv, io, contextlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data")
SRF2 = os.path.join(REPO, "closure_2026_12_09", "SRF2_speed_free_symbolic_regression")
HIW1 = os.path.join(REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team")
sys.path.insert(0, SRF2)
sys.path.insert(0, HIW1)
_argv = sys.argv
sys.argv = [sys.argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import srf2_core as C       # noqa: E402  (feature recipe, entries, law)
    import hiw1 as H            # noqa: E402  (FRIDA rows, the HUD route-M conversion)
sys.argv = _argv
K = C.K
FEATS = C.FEATS_ALL                       # lmb lms fg lrh lsig lsigs lgk lq
FOOTS = C.FOOTS
LN10 = math.log(10.0)
S_SYS = 0.10                              # the record's systematic rotation floor, every set

# galaxies in McQuinn+2022 that are SPARC galaxies (fitted in SRF2) -> removed from the hold-out
MCQ_IN_SPARC = {"NGC3109", "NGC3741", "UGC04483", "DDO154", "DDO125", "DDO126", "HoII"}
MCQ_ALIAS = {"DDO125": "UGC07577", "DDO126": "UGC07559", "HoII": "UGC04305"}


def nu_law(y):
    return C.nu_law(np.asarray(y, float))


def feats_row(Ms, Mg, rh, MHI):
    """SRF2's recipe.  Missing inputs -> NaN in exactly the features that need them (never a proxy)."""
    out = {f: np.nan for f in FEATS}
    if rh is not None and rh > 0 and MHI is not None and MHI > 0:
        return C.feats_of(Ms, Mg, rh, MHI)
    Mb = Ms + Mg
    out["lmb"] = math.log10(Mb / 1e8)
    out["lms"] = math.log10(max(Ms, 1.0) / 1e8)
    out["fg"] = Mg / Mb
    if rh is not None and rh > 0:          # gas-free sets: everything but lq
        out["lrh"] = math.log10(rh)
        out["lsig"] = math.log10(Mb / (2 * math.pi * rh ** 2) / 1e7)
        out["lsigs"] = math.log10(max(Ms, 1.0) / (2 * math.pi * rh ** 2) / 1e7)
        out["lgk"] = math.log10(K.G * Mb * K.MSUN / (3 * rh * K.KPC) ** 2 / 1e-10)
    return out


def _row(set_, name, ft, D, sig, gN, a0, note="", r_kpc=float("nan"), Mb=float("nan")):
    y = gN / a0
    return dict(set=set_, name=name, x=[ft[f] for f in FEATS], D=float(D), sig=float(sig),
                y=float(y), nu=float(nu_law(y)), note=note, r_kpc=float(r_kpc), Mb=float(Mb))


def a0_of(foot, mut):
    return C.A0[foot] * (10.0 if mut else 1.0)


# ------------------------------------------------------------------ FRIDA (9 rows, disjoint from the 105)
def _leisman():
    out = {}
    for r in H.vtab(os.path.join(DATA, "alfalfa_huds_leisman2017.tsv")):
        if r["AGC"].isdigit():
            out["AGC " + r["AGC"]] = r
    return out


def frida_rows(foot, mut=False, variant="lfl"):
    """variant 'lfl': the HUD rows' own conversion (route M, central chain, point mass at 3 r_h, Leisman masses)
    with FRIDA's measured HI inclination in place of the statistical one.  variant 'rec': HIW1's FRIDA rows
    (R_last, FRD1-scaled law), the record."""
    L = _leisman()
    a0 = a0_of(foot, mut)
    Pm = dict(H.CENTRAL)
    rows = []
    for nm in H.FRN:
        r = L[nm]
        W, lhi, rh, Mg_, Ag = (float(r[k]) for k in ("W50", "logMHI", "rh", "gMAG", "Ag"))
        Lr = 10 ** (-0.4 * (Mg_ - Ag - H.GR_DEF - H.MSUN_R))
        Ms, Mgas, MHI = K.MLR * Lr, 1.33 * 10 ** lhi, 10 ** lhi
        ft = feats_row(Ms, Mgas, rh, MHI)
        sig = H.frida_s(nm)
        if variant == "lfl":
            inc = H.T2[nm][4]
            Vf = H.solve_vf_fixed(W, math.sin(math.radians(inc)), Pm["sig"], Pm["rt"], Pm["adc"])
            h = dict(MHI=MHI, Lr=Lr, rh=rh)
            x = 3 * rh / H.hud_R50HI(h, Pm)
            V = Vf * (1 - math.exp(-x / Pm["rt"]))
            R = 3 * rh * K.KPC
            gN = K.G * (Ms + Mgas) * K.MSUN / R ** 2
            gp = float(nu_law(gN / a0)) * gN
            D = math.log10((V * 1e3) ** 2 / R / gp)
            rows.append(_row("FRIDA", nm, ft, D, sig, gN, a0, r_kpc=3 * rh, Mb=Ms + Mgas))
        else:
            V = H.frida_vc(nm, Pm)
            g, Rl = H.frida_pred(nm, "N", foot, Pm)            # Newtonian at R_last (FRD1 mass factor)
            gp, _ = H.frida_pred(nm, "B", foot, Pm)            # the record's law value (FRD1-scaled), a0 unmutated
            D = math.log10((V * 1e3) ** 2 / Rl / gp)
            nu_eff = gp / g
            ye = float(C.y_of_nu(np.array([nu_eff]))[0])
            rows.append(dict(set="FRIDA_REC", name=nm, x=[ft[f] for f in FEATS], D=D, sig=sig, y=ye, nu=nu_eff,
                             note="record (R_last)"))
    return rows


# ------------------------------------------------------------------ Coma UDGs (11, gas-free, stellar dispersions)
def coma_rows(foot, mut=False):
    a0 = a0_of(foot, mut)
    rows = []
    for ln in open(os.path.join(DATA, "freundlich2022_coma_udgs.tsv")):
        if ln.startswith("#") or ln.startswith("name") or not ln.strip():
            continue
        p = ln.rstrip("\n").split("\t")
        nm = p[0]
        L, Re, ML = float(p[3]), float(p[4]), float(p[6])
        lgbar, elgbar, lgobs, elgobs = (float(v) for v in p[9:13])
        Ms = L * 1e8 * ML
        ft = feats_row(Ms, 0.0, Re, None)
        gN = 10 ** lgbar
        y = gN / a0
        nu = float(nu_law(y))
        D = lgobs - math.log10(nu * gN)
        # d log g_pred / d log gN at this y (central difference)
        e = 1e-4
        s = (math.log10(float(nu_law(y * 10 ** e)) * 10 ** e) - math.log10(nu)) / e
        sig = math.sqrt(elgobs ** 2 + (s * elgbar) ** 2 + S_SYS ** 2)
        rows.append(_row("COMA", nm, ft, D, sig, gN, a0, note="cluster; at R_e", r_kpc=Re, Mb=Ms))
    return rows


# ------------------------------------------------------------------ tidal dwarfs (Lelli+2015, 6)
def tdg_rows(foot, mut=False):
    a0 = a0_of(foot, mut)
    rows = []
    for r in csv.DictReader(open(os.path.join(DATA, "tidal_dwarfs", "lelli2015_tdg.csv"))):
        MHI = float(r["M_atom_1e8"]) * 1e8 / 1.37            # atomic mass carries x1.37 in the paper
        Ms = float(r["M_star_1e8"]) * 1e8
        Mgas = 1.33 * MHI
        ft = feats_row(Ms, Mgas, None, MHI)                  # no stellar r_h on disk -> r_h features NaN
        R = float(r["R_out_kpc"]) * K.KPC
        V, eV = float(r["V_circ_kms"]), float(r["e_V_circ_kms"])
        gN = K.G * (Ms + Mgas) * K.MSUN / R ** 2
        gp = float(nu_law(gN / a0)) * gN
        D = math.log10((V * 1e3) ** 2 / R / gp)
        sig = math.sqrt((2 / LN10 * eV / V) ** 2 + S_SYS ** 2)
        rows.append(_row("TDG", r["object"], ft, D, sig, gN, a0, note="young, host field", r_kpc=R / K.KPC, Mb=Ms + Mgas))
    return rows


# ------------------------------------------------------------------ McQuinn+2022 faint rotators (not in SPARC)
def _mrt(fn, start_tok):
    out = []
    for ln in open(fn):
        if ln.startswith(start_tok) or (ln[:3] in ("AGC", "DDO", "NGC", "Sex", "UGC", "F56", "HoI", "WLM")):
            if ln[:3] in ("AGC", "DDO", "NGC", "Sex", "UGC", "F56", "HoI", "WLM"):
                out.append(ln.rstrip("\n"))
    return out


def mcq_rows(foot, mut=False):
    a0 = a0_of(foot, mut)
    d = os.path.join(DATA, "faint_rotators_mcquinn2022")
    t1 = {}
    for ln in _mrt(os.path.join(d, "apjac9285t1_mrt.txt"), "AGC"):
        nm = ln[0:9].strip()
        t1[nm] = dict(lms=float(ln[46:50]), lhi=float(ln[73:77]))
    rows = []
    for ln in _mrt(os.path.join(d, "apjac9285t2_mrt.txt"), "AGC"):
        nm = ln[0:9].strip()
        if nm in MCQ_IN_SPARC:
            continue
        Rmax = float(ln[33:36]); Vc = float(ln[52:54]); eVc = float(ln[55:56])
        Ms, MHI = 10 ** t1[nm]["lms"], 10 ** t1[nm]["lhi"]
        Mgas = 1.33 * MHI
        ft = feats_row(Ms, Mgas, None, MHI)
        R = Rmax * K.KPC
        gN = K.G * (Ms + Mgas) * K.MSUN / R ** 2
        gp = float(nu_law(gN / a0)) * gN
        D = math.log10((Vc * 1e3) ** 2 / R / gp)
        sig = math.sqrt((2 / LN10 * eVc / Vc) ** 2 + S_SYS ** 2)
        rows.append(_row("MCQ", nm, ft, D, sig, gN, a0, note="R_max of PV", r_kpc=Rmax, Mb=Ms + Mgas))
    return rows


SETS_WORD = ("FRIDA", "COMA", "TDG", "MCQ")


def build(foot, mut=False):
    S = {"FRIDA": frida_rows(foot, mut), "COMA": coma_rows(foot, mut), "TDG": tdg_rows(foot, mut),
         "MCQ": mcq_rows(foot, mut)}
    S["FRIDA_REC"] = frida_rows(foot, mut, variant="rec")
    return S


# ------------------------------------------------------------------ grade (frozen; FROZEN_CRITERIA.md section 4)
def boot_med(D, s, nb=4000, seed=7):
    rng = np.random.default_rng(seed)
    n = len(D)
    m = np.empty(nb)
    for b in range(nb):
        ix = rng.integers(0, n, n)
        m[b] = np.median(D[ix] + rng.normal(0, 1, n) * s[ix])
    return float(np.median(D)), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


P1SIG = 0.15865525393145707                 # one-sided tail beyond +1 sigma


def h2_allow(n):
    """DEPARTURES D1: wrong-way rows a CORRECT formula exceeds only 5 % of the time (binomial, p = 1-sigma tail)"""
    from scipy.stats import binom
    m = 0
    while binom.sf(m, n, P1SIG) > 0.05:
        m += 1
    return m


def grade_set(rows, Ffn, entry, used=None):
    """Ffn: X (n x 8, NaN allowed) -> F (n,) or None.  used: feature indices the formula reads."""
    X = np.array([r["x"] for r in rows], float)
    D = np.array([r["D"] for r in rows]); s = np.array([r["sig"] for r in rows])
    nu = np.array([r["nu"] for r in rows]); y = np.array([r["y"] for r in rows])
    n_all = len(rows)
    if used is None:
        used = list(range(len(FEATS)))
    ok = np.all(np.isfinite(X[:, used]), axis=1) if len(used) else np.ones(n_all, bool)
    out = dict(n_all=n_all)
    if ok.sum() < max(5, math.ceil(0.7 * n_all)):
        out.update(testable=False, why="features not buildable (n %d of %d)" % (ok.sum(), n_all))
        return out
    Xo = np.where(np.isfinite(X), X, 0.0)[ok]
    with np.errstate(all="ignore"):
        F = Ffn(Xo)
    if F is None:
        out.update(testable=False, why="F not finite")
        return out
    F = np.broadcast_to(np.asarray(F, float), (int(ok.sum()),)).copy()
    fin = np.isfinite(F)
    if fin.sum() < max(5, math.ceil(0.7 * n_all)):
        out.update(testable=False, why="F not finite on enough rows")
        return out
    D, s, nu, y, F = D[ok][fin], s[ok][fin], nu[ok][fin], y[ok][fin], F[fin]
    sh = C.dshift(nu, y, F, entry)
    Dp = D + sh
    n = len(D)
    m0, lo0, hi0 = boot_med(D, s)
    need = hi0 < 0.0                                     # the set's own data ask for a lift
    mad0, mad1 = float(np.median(np.abs(D))), float(np.median(np.abs(Dp)))
    H1 = mad1 <= mad0 + 0.05
    wrong = (sh >= 0.05) & (Dp > s)
    nwrong = int(wrong.sum())
    H2 = nwrong <= h2_allow(n)
    m1 = float(np.median(Dp))
    _, lo1, hi1 = boot_med(Dp, s)
    H3 = (m1 >= 0.5 * m0 or hi1 >= 0.0) if need else True
    out.update(testable=True, n=n, need=bool(need), med0=m0, ci0=(lo0, hi0), med1=m1, ci1=(lo1, hi1),
               mad0=mad0, mad1=mad1, nwrong=nwrong, H1=bool(H1), H2=bool(H2), H3=bool(H3),
               shift_med=float(np.median(sh)), PASS=bool(H1 and H2 and H3))
    return out


def grade_formula(S, Ffn, entry, used=None, sets=SETS_WORD):
    res = {k: grade_set(S[k], Ffn, entry, used) for k in sets}
    tested = [k for k in sets if res[k]["testable"]]
    need_tested = [k for k in tested if res[k]["need"]]
    if not need_tested:
        word = "NOT TESTABLE"
    elif all(res[k]["PASS"] for k in tested):
        word = "HOLD-OUT SURVIVOR"
    else:
        word = "FAILS HOLD-OUT"
    score = float(np.mean([res[k]["mad1"] for k in tested])) if tested else float("nan")
    return dict(sets=res, word=word, score=score, tested=tested)
