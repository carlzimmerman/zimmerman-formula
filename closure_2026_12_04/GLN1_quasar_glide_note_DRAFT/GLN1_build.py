#!/usr/bin/env python3
"""GLN1 deposit kit (DRAFT, NOT PUBLISHED), step 1: build.

Reads every number, lane word, short text and reference through GLN1_sources.facts() (each file's blob at the public
commit PIN, which must equal the disk bytes; sha256 recorded), computes the arithmetic of FROZEN_CRITERIA.md section 4
(differences, per cents, quadrature errors, sigma distances, the unit conversion), writes GLN1_facts.json with every
printed needle, fills the note (TeX -> PDF with tectonic, cached resources only, network denied), writes the Lean
certificate and its mutant (every theorem negated; must fail on every theorem) and compiles both from
fable_independent_2026/lean_2026 (not edited) in a no-network sandbox, with compile.txt / compile_MUTATE.txt tied to the
sha256 of the file compiled; writes the Zenodo metadata (creators and licence copied from WBD1's) and the archive (the
lanes' files read and their analysis code, the look-up files and the kit; record-wide files and files that quote the
owner's chat words are cited by path and public commit, not archived) with a sha256 manifest. Ends "BUILD: FINAL" only if
the PDF has 4 to 6 pages, the certificate compiles with no error and no sorry, and the mutant fails on every theorem.
Nothing is deposited; Zenodo is never contacted; no token is read.

  caffeinate -i nice -n 15 python3 -I -B closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_build.py

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib, importlib.util, json, math, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]; NICE = ["nice", "-n", "15"]
TEX = "GLN1_quasar_glide_2026.tex"; PDF = TEX.replace(".tex", ".pdf"); ZIP = "GLN1_archive_2026.zip"
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
def finish(last, code):
    P(last); open(os.path.join(HERE, "GLN1_build.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)
def run(cmd, cwd, out, tie=None):
    r = subprocess.run(NICE + cmd, cwd=cwd, capture_output=True, text=True)
    txt = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
    head = f"sha256 {os.path.basename(tie)} {hashlib.sha256(open(tie, 'rb').read()).hexdigest()}\n" if tie else ""
    open(out, "w").write(head + txt + f"exit {r.returncode}\n"); return r.returncode, txt

# ------------------------------------------------------------------ facts
spec = importlib.util.spec_from_file_location("gln1src", os.path.join(HERE, "GLN1_sources.py"))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
F = S.facts(ROOT)
V = F["values"]
R0K = ("8122", "8178", "8275")
ROWS = ("r1", "r2", "r3", "r4")


def derived(V):
    """FROZEN_CRITERIA.md section 4: differences, per cents, quadrature errors and sigma distances (the audit recomputes
    every one with its own code)."""
    D = {}
    g, st, lm, mg, fl = V["q1.g"], V["q1.s_stat"], V["q1.s_lmax"], V["q1.s_mag"], V["q1.s_floor"]
    fp = V["q1.floor_pct"] / 100.0
    D["meas"] = math.sqrt(st ** 2 + lm ** 2 + mg ** 2)
    K = V["c3.K11"] / 10.0
    D["exp_g"], D["exp_s"] = V["c4.exp"] * K, V["c4.s_exp"] * K
    D["col_g"], D["col_s"] = V["c3.aX"] * K, V["c3.s_aX"] * K
    for k in R0K:
        e, es, ey = V[f"mw.{k}.g"], V[f"mw.{k}.g_stat"], V[f"mw.{k}.g_syst"]
        d = g - e
        D[f"r1.{k}.d"], D[f"r1.{k}.pct"] = d, 100.0 * d / e
        D[f"r1.{k}.sM"] = math.sqrt(st ** 2 + lm ** 2 + mg ** 2 + es ** 2 + ey ** 2); D[f"r1.{k}.zM"] = d / D[f"r1.{k}.sM"]
    e, es, ey = V["mw.8178.g"], V["mw.8178.g_stat"], V["mw.8178.g_syst"]
    D["r1.d"], D["r1.pct"] = D["r1.8178.d"], D["r1.8178.pct"]
    D["r1.sS"] = math.sqrt(st ** 2 + es ** 2)
    D["r1.sM"] = D["r1.8178.sM"]
    D["r1.sF"] = math.sqrt(st ** 2 + lm ** 2 + mg ** 2 + fl ** 2 + es ** 2 + ey ** 2)
    d = g - D["exp_g"]
    D["r2.d"], D["r2.pct"] = d, 100.0 * d / D["exp_g"]
    D["r2.sM"] = math.sqrt(st ** 2 + lm ** 2 + mg ** 2 + D["exp_s"] ** 2)
    D["r2.sF"] = math.sqrt(st ** 2 + lm ** 2 + mg ** 2 + fl ** 2 + D["exp_s"] ** 2)
    a, sa, x, sx = V["c3.aX"], V["c3.s_aX"], V["c4.exp"], V["c4.s_exp"]
    D["r3.d"], D["r3.pct"] = a - x, 100.0 * (a - x) / x
    D["r3.sM"] = math.sqrt(sa ** 2 + sx ** 2)
    D["r3.sF"] = math.sqrt(sa ** 2 + (fp * a) ** 2 + sx ** 2)
    d = D["col_g"] - e
    D["r4.d"], D["r4.pct"] = d, 100.0 * d / e
    D["r4.sM"] = math.sqrt(D["col_s"] ** 2 + es ** 2 + ey ** 2)
    D["r4.sF"] = math.sqrt(D["col_s"] ** 2 + (fp * D["col_g"]) ** 2 + es ** 2 + ey ** 2)
    for r_ in ROWS:
        for t_ in ("S", "M", "F"):
            if f"{r_}.s{t_}" in D:
                D[f"{r_}.z{t_}"] = D[f"{r_}.d"] / D[f"{r_}.s{t_}"]
    # the record's earlier error for the same self-built V_c(R0) (DR4MWV1 / MWB1 detail): V_c^2/R0 scaled from MWD1's
    rat = V["old.Vc"] / V["mw.8178.Vc"]
    D["old.g"] = e * rat ** 2; D["old.s"] = 2.0 * D["old.g"] * V["old.sVc"] / V["old.Vc"]
    D["old.d"] = g - D["old.g"]; D["old.pct"] = 100.0 * D["old.d"] / D["old.g"]
    D["old.sM"] = math.sqrt(st ** 2 + lm ** 2 + mg ** 2 + D["old.s"] ** 2); D["old.sF"] = math.sqrt(st ** 2 + lm ** 2 + mg ** 2 + fl ** 2 + D["old.s"] ** 2)
    D["old.zM"], D["old.zF"] = D["old.d"] / D["old.sM"], D["old.d"] / D["old.sF"]
    MF = [D[f"{r_}.pct"] for r_ in ROWS] + [D["old.pct"]]
    D["pct_min"], D["pct_max"] = min(MF), max(MF)
    zs = [D[f"{r_}.z{t_}"] for r_ in ROWS for t_ in ("M", "F")] + [D["old.zM"], D["old.zF"]]
    D["z_min"], D["z_max"] = min(zs), max(zs)
    # the printed expected X range (EDR3, every term), Y and Z ranges, in 1e-10 m/s^2 where needed
    D["w_X.rec_lo"] = 100.0 * (g / (V["c4.X_hi"] * K) - 1.0); D["w_X.rec_hi"] = 100.0 * (g / (V["c4.X_lo"] * K) - 1.0)
    D["w_X.col_lo"] = 100.0 * (a / V["c4.X_hi"] - 1.0); D["w_X.col_hi"] = 100.0 * (a / V["c4.X_lo"] - 1.0)
    for k_, x_ in (("Ya", "c4.Y_a"), ("Yb", "c4.Y_b"), ("Za", "c4.Z_a"), ("Zb", "c4.Z_b"), ("colY", "c3.aY"), ("colZ", "c3.aZ")):
        D[f"w_yz.{k_}"] = V[x_] * K
    D["w_akh.rec"] = 100.0 * (V["c4.akh"] / e - 1.0)
    # release-to-release shifts, the only sizes the sources give for a large-scale systematic of the glide
    D["w_sys.edr3"] = V["c3.edr3.diff"] * V["c4.uas_si"] / 10.0
    D["w_sys.edr3_r2"] = 100.0 * D["w_sys.edr3"] / D["r2.d"]; D["w_sys.edr3_r1"] = 100.0 * D["w_sys.edr3"] / D["r1.d"]
    # solar frames of the two expectations
    D["w_fr.vprint"] = V["c4.k474"] * abs(V["c4.sgra"]) * V["c4.exp_R0"]
    D["w_fr.dframe"] = D["w_fr.vprint"] - V["mw.8178.vy"]
    D["w_fr.dpec"] = V["mw.8178.vyd"] - V["c4.vsun"]
    D["w_fr.dtot"] = V["c4.exp_V"] - V["mw.8178.Vc"]
    # fit degree, same-source shares, DR3 alone
    D["lm.d1"] = V["q1.lmax.1"] - V["q1.lmax.3"]
    D["lm.dmax"] = max(abs(V[f"q1.lmax.{L}"] - V["q1.lmax.3"]) for L in range(2, 9))
    D["dr4.share_rec"] = 100.0 * V["q2.pair.g"] / (V["q2.dr4.g"] - e)
    D["w_dr4.share_print"] = 100.0 * V["q2.pair.g"] / (V["q2.dr4.g"] - D["exp_g"])
    D["w_dr3.pct"] = 100.0 * (V["q2.dr3.g"] / D["exp_g"] - 1.0)
    D["w_dr3.z"] = (V["q2.dr3.g"] - D["exp_g"]) / math.sqrt(V["q2.dr3.s"] ** 2 + D["exp_s"] ** 2)
    D["colrec"] = D["col_g"] - g
    D["colrecA"] = V["c3.A"] - V["q1.A"]
    D["pair.share"] = 100.0 * V["q2.pair.g"] / D["r1.d"]
    lm_ = [V[f"q1.lmax.{L}"] for L in range(1, 9)]
    D["lmax_lo"], D["lmax_hi"] = min(lm_), max(lm_); D["lmax_rng"] = D["lmax_hi"] - D["lmax_lo"]
    D["vd1"] = V["mw.vglide"] - V["mw.8178.Vc"]
    D["vd2"] = V["mw.vglide"] - V["c4.exp_V"]
    D["vratio"] = D["vd1"] / V["mw.8178.Vc_syst"]
    return D


D = derived(V)
def G(k): return float(D[k[2:]]) if k.startswith("d.") else float(V[k])

# ------------------------------------------------------------------ formatting; every printed needle recorded
NEED = []
def _rec(expr, needle): NEED.append([expr, needle]); return needle
def v(k, nd=3): return _rec(f"v({k!r},{nd})", f"{G(k):+.{nd}f}")
def n(k, nd=3): return _rec(f"n({k!r},{nd})", f"{G(k):.{nd}f}")
def i(k): return _rec(f"i({k!r})", f"{int(round(G(k))):,}")
def tex_plain(t):
    t = t.replace("\\", "\\textbackslash{}").replace("&", "\\&").replace("%", "\\%").replace("#", "\\#").replace("_", "\\_")
    t = t.replace("–", "--").replace("<=", "$\\le$").replace(">=", "$\\ge$").replace("+-", "$\\pm$").replace("^", "\\^{}")
    t = re.sub(r"(?<![\\$])([<>|])", r"$\1$", t)
    t = t.replace("~", "\\textasciitilde{}")
    t = re.sub(r'"([^"]*)"', r"``\1''", t)
    t = t.replace("\u0144", "\\'{n}").replace("\u0161", "\\v{s}")
    return t.replace("†", "$^{\\dagger}$").replace("≈", "$\\approx$")
def t(k): _rec(f"t({k!r})", None); return tex_plain(F["text"][k])
def r(k): _rec(f"r({k!r})", None); return F["text"][k]
def w(k): word = F["words"][k]; _rec(f"w({k!r})", word); return tex_plain(word)
def tm(k): _rec(f"t({k!r})", None); return F["text"][k]      # plain text for the metadata (no TeX escaping)
def c(k): return "\\texttt{" + _rec(f"c({k!r})", F["commits"][k]) + "}"
RN = {ref[0]: str(j + 1) for j, ref in enumerate(F["refs"])}
def rn(eid): return _rec(f"rn({eid!r})", RN[eid])

# ------------------------------------------------------------------ Lean certificate: the arithmetic the note states
def L(k): return f"(/- fact {k} -/ ({float(V[k])!r} : ℝ))"
def PR(fmtname, k, nd):
    val = {"n": lambda: f"{G(k):.{nd}f}", "v": lambda: f"{G(k):+.{nd}f}"}[fmtname]()
    return f"(/- printed {fmtname} {k} {nd} -/ ({val.lstrip('+')} : ℝ))"
def HALF(nd): return f"(5 / 10 ^ {nd + 1} : ℝ)"
K_ = f"({L('c3.K11')} / 10)"
SQ = lambda xs: " + ".join(f"{x} ^ 2" for x in xs)
G_ = L("q1.g"); ST, LM, MG, FL = L("q1.s_stat"), L("q1.s_lmax"), L("q1.s_mag"), L("q1.s_floor")
FP = f"({L('q1.floor_pct')} / 100)"
EXPG, EXPS = f"({L('c4.exp')} * {K_})", f"({L('c4.s_exp')} * {K_})"
COLG, COLS = f"({L('c3.aX')} * {K_})", f"({L('c3.s_aX')} * {K_})"
def mw(k, x): return L(f"mw.{k}.{x}")
ROWX = {   # row -> (difference, expected, {treatment: [error terms]})
    "r1": (f"({G_} - {mw('8178', 'g')})", mw("8178", "g"),
           {"S": [ST, mw("8178", "g_stat")], "M": [ST, LM, MG, mw("8178", "g_stat"), mw("8178", "g_syst")],
            "F": [ST, LM, MG, FL, mw("8178", "g_stat"), mw("8178", "g_syst")]}),
    "r2": (f"({G_} - {EXPG})", EXPG, {"M": [ST, LM, MG, EXPS], "F": [ST, LM, MG, FL, EXPS]}),
    "r3": (f"({L('c3.aX')} - {L('c4.exp')})", L("c4.exp"),
           {"M": [L("c3.s_aX"), L("c4.s_exp")], "F": [L("c3.s_aX"), f"({FP} * {L('c3.aX')})", L("c4.s_exp")]}),
    "r4": (f"({COLG} - {mw('8178', 'g')})", mw("8178", "g"),
           {"M": [COLS, mw("8178", "g_stat"), mw("8178", "g_syst")], "F": [COLS, f"({FP} * {COLG})", mw("8178", "g_stat"), mw("8178", "g_syst")]}),
}
DIFF_ND = {"r1": 3, "r2": 3, "r3": 2, "r4": 3}
def zband(dx, terms, zkey):
    z = round(G(zkey), 1); lo, hi = z - 0.05, z + 0.05
    var = SQ(terms)
    return f"0 < {dx} ∧ ({lo:.2f} : ℝ) ^ 2 * ({var}) < {dx} ^ 2 ∧ {dx} ^ 2 < ({hi:.2f} : ℝ) ^ 2 * ({var})"
def sband(terms, skey, nd=3):
    p = PR("n", skey, nd); return f"({p} - {HALF(nd)}) ^ 2 < {SQ(terms)} ∧ {SQ(terms)} < ({p} + {HALF(nd)}) ^ 2"
TH = []
TH.append(("floor_is_four_percent_of_the_glide", f"|{FL} - {FP} * {G_}| < (1 / 10 ^ 9 : ℝ) ∧ {FP} = (4 / 100 : ℝ)"))
TH.append(("glide_measurement_error_as_printed", sband([ST, LM, MG], "d.meas") + f" ∧ ({PR('n', 'q1.s_total', 3)} - {HALF(3)}) ^ 2 < {SQ([ST, LM, MG, FL])} ∧ {SQ([ST, LM, MG, FL])} < ({PR('n', 'q1.s_total', 3)} + {HALF(3)}) ^ 2"))
TH.append(("conversions_as_printed_and_equal_to_qac3", f"|{COLG} - {L('c3.aX_si')}| < (1 / 10 ^ 4 : ℝ) ∧ |{COLS} - {L('c3.s_aX_si')}| < (1 / 10 ^ 4 : ℝ) ∧ "
           + " ∧ ".join(f"|{ex} - {PR('n', k, 3)}| < {HALF(3)}" for ex, k in ((EXPG, "d.exp_g"), (EXPS, "d.exp_s"), (COLG, "d.col_g"), (COLS, "d.col_s")))))
for r_ in ROWS:
    dx, ex, tr = ROWX[r_]
    TH.append((f"{r_}_difference_and_per_cent_as_printed", f"|{dx} - {PR('v', f'd.{r_}.d', DIFF_ND[r_])}| < {HALF(DIFF_ND[r_])} ∧ |{dx} / {ex} * 100 - {PR('v', f'd.{r_}.pct', 1)}| < {HALF(1)}"))
    for t_, terms in tr.items():
        TH.append((f"{r_}_treatment_{t_}_error_and_sigma_as_printed", sband(terms, f"d.{r_}.s{t_}") + " ∧ " + zband(dx, terms, f"d.{r_}.z{t_}")))
for k in ("8122", "8275"):
    dx = f"({G_} - {mw(k, 'g')})"
    terms = [ST, LM, MG, mw(k, "g_stat"), mw(k, "g_syst")]
    TH.append((f"r1_at_R0_{k}_per_cent_and_sigma_as_printed", f"|{dx} / {mw(k, 'g')} * 100 - {PR('v', f'd.r1.{k}.pct', 1)}| < {HALF(1)} ∧ " + zband(dx, terms, f"d.r1.{k}.zM")))
TH.append(("qac4_lane_arithmetic_equals_row_three", f"|({L('c3.aX')} - {L('c4.exp')}) / {L('c4.exp')} * 100 - {L('c4.la_pct')}| < {HALF(1)} ∧ "
           + zband(f"({L('c3.aX')} - {L('c4.exp')})", [L("c3.s_aX"), L("c4.s_exp")], "c4.la_z")))
TH.append(("extremes_as_printed", " ∧ ".join(f"{PR('n', 'd.pct_min', 1)} - {HALF(1)} ≤ {ROWX[r_][0]} / {ROWX[r_][1]} * 100 ∧ {ROWX[r_][0]} / {ROWX[r_][1]} * 100 < {PR('n', 'd.pct_max', 1)} + {HALF(1)}" for r_ in ROWS)
           + f" ∧ {PR('n', 'd.z_min', 1)} = {PR('n', 'd.old.zF', 1)} ∧ {PR('n', 'd.z_max', 1)} = {PR('n', 'd.r1.zM', 1)}"))
TH.append(("collaboration_minus_record_as_printed", f"|{COLG} - {G_} - {PR('v', 'd.colrec', 3)}| < {HALF(3)} ∧ |{L('c3.A')} - {L('q1.A')} - {PR('v', 'd.colrecA', 3)}| < {HALF(3)}"))
TH.append(("same_source_release_shift_share_as_printed", f"|{L('q2.pair.g')} / ({G_} - {mw('8178', 'g')}) * 100 - {PR('n', 'd.pair.share', 0)}| < {HALF(0)}"))
lm_keys = [f"q1.lmax.{L_}" for L_ in range(1, 9)]
TH.append(("fit_degree_range_as_printed", " ∧ ".join(f"{PR('n', 'd.lmax_lo', 3)} - {HALF(3)} < {L(k)} ∧ {L(k)} < {PR('n', 'd.lmax_hi', 3)} + {HALF(3)}" for k in lm_keys)
           + f" ∧ |{L(min(lm_keys, key=lambda k: V[k]))} - {PR('n', 'd.lmax_lo', 3)}| < {HALF(3)} ∧ |{L(max(lm_keys, key=lambda k: V[k]))} - {PR('n', 'd.lmax_hi', 3)}| < {HALF(3)}"
           + f" ∧ |{L(max(lm_keys, key=lambda k: V[k]))} - {L(min(lm_keys, key=lambda k: V[k]))} - {PR('n', 'd.lmax_rng', 2)}| < {HALF(2)}"))
pw = [f"q2.t.{j}" for j in range(int(V["q2.nsplit"]))]
TH.append(("splits_power_count_and_largest_z", " ∧ ".join((f"{L(k + '.power')} ≥ {L('q2.powline')} ∧ |{L(k + '.z')}| < {PR('n', 'q2.zmax_pow', 2)} + {HALF(2)}" if V[k + ".power"] >= V["q2.powline"]
                                                          else f"{L(k + '.power')} < {L('q2.powline')}") + f" ∧ |{L(k + '.z')}| < {PR('n', 'q2.zmax', 2)} + {HALF(2)}" for k in pw)
           + f" ∧ {L('q2.npow')} = ({sum(1 for k in pw if V[k + '.power'] >= V['q2.powline'])} : ℝ) ∧ |{L('q2.zmax')}| < {L('q2.zK')}"))
TH.append(("speeds_as_printed", f"|{L('mw.vglide')} - {L('mw.8178.Vc')} - {PR('n', 'd.vd1', 1)}| < {HALF(1)} ∧ |{L('mw.vglide')} - {L('c4.exp_V')} - {PR('n', 'd.vd2', 1)}| < {HALF(1)} ∧ |({L('mw.vglide')} - {L('mw.8178.Vc')}) / {L('mw.8178.Vc_syst')} - {PR('n', 'd.vratio', 1)}| < {HALF(1)}"))
OLDG = f"({mw('8178', 'g')} * ({L('old.Vc')} / {L('mw.8178.Vc')}) ^ 2)"
OLDS = f"(2 * {OLDG} * {L('old.sVc')} / {L('old.Vc')})"
TH.append(("earlier_circular_speed_error_row_as_printed", f"|{OLDG} - {PR('n', 'd.old.g', 3)}| < {HALF(3)} ∧ |{OLDS} - {PR('n', 'd.old.s', 3)}| < {HALF(3)} ∧ |{OLDG} - {L('rt.g')}| < {HALF(3)} ∧ |{OLDS} - {L('rt.s')}| < {HALF(3)} ∧ "
           f"|({G_} - {OLDG}) / {OLDG} * 100 - {PR('v', 'd.old.pct', 1)}| < {HALF(1)} ∧ |{G_} - {OLDG} - {PR('v', 'd.old.d', 3)}| < {HALF(3)} ∧ "
           + zband(f"({G_} - {OLDG})", [ST, LM, MG, OLDS], "d.old.zM") + " ∧ " + zband(f"({G_} - {OLDG})", [ST, LM, MG, FL, OLDS], "d.old.zF")
           + f" ∧ |{PR('n', 'd.old.zM', 1)} - {L('rt.zM')}| < (1 / 10 : ℝ) ∧ |{PR('n', 'd.old.zF', 1)} - {L('rt.zF')}| < (1 / 10 : ℝ)"))
XHI, XLO = f"({L('c4.X_hi')} * {K_})", f"({L('c4.X_lo')} * {K_})"
TH.append(("printed_X_range_per_cents_as_printed", f"|({G_} / {XHI} - 1) * 100 - {PR('v', 'd.w_X.rec_lo', 1)}| < {HALF(1)} ∧ |({G_} / {XLO} - 1) * 100 - {PR('v', 'd.w_X.rec_hi', 1)}| < {HALF(1)} ∧ "
           f"|({L('c3.aX')} / {L('c4.X_hi')} - 1) * 100 - {PR('v', 'd.w_X.col_lo', 1)}| < {HALF(1)} ∧ |({L('c3.aX')} / {L('c4.X_lo')} - 1) * 100 - {PR('v', 'd.w_X.col_hi', 1)}| < {HALF(1)} ∧ {L('c4.X_lo')} < {L('c4.exp')} ∧ {L('c4.exp')} < {L('c4.X_hi')}"))
TH.append(("non_radial_ranges_converted_as_printed", " ∧ ".join(f"|{L(x_)} * {K_} - {PR('v', 'd.w_yz.' + k_, 3)}| < {HALF(3)}" for k_, x_ in (("Ya", "c4.Y_a"), ("Yb", "c4.Y_b"), ("Za", "c4.Z_a"), ("Zb", "c4.Z_b"), ("colY", "c3.aY"), ("colZ", "c3.aZ")))))
TH.append(("amplitude_of_akhmetov_against_record_as_printed", f"|({L('c4.akh')} / {mw('8178', 'g')} - 1) * 100 - {PR('v', 'd.w_akh.rec', 1)}| < {HALF(1)}"))
TH.append(("release_shifts_as_shares_of_the_differences", f"|{L('c3.edr3.diff')} * {L('c4.uas_si')} / 10 - {PR('n', 'd.w_sys.edr3', 3)}| < {HALF(3)} ∧ |{L('c3.edr3.diff')} * {L('c4.uas_si')} / 10 / ({G_} - {EXPG}) * 100 - {PR('n', 'd.w_sys.edr3_r2', 0)}| < {HALF(0)} ∧ "
           f"|{L('c3.edr3.diff')} * {L('c4.uas_si')} / 10 / ({G_} - {mw('8178', 'g')}) * 100 - {PR('n', 'd.w_sys.edr3_r1', 0)}| < {HALF(0)}"))
TH.append(("solar_frames_split_the_gap_between_expectations", f"|{L('c4.k474')} * (-{L('c4.sgra')}) * {L('c4.exp_R0')} - {PR('n', 'd.w_fr.vprint', 2)}| < {HALF(2)} ∧ |{L('c4.k474')} * (-{L('c4.sgra')}) * {L('c4.exp_R0')} - {L('mw.8178.vy')} - {PR('n', 'd.w_fr.dframe', 2)}| < {HALF(2)} ∧ "
           f"|{L('mw.8178.vyd')} - {L('c4.vsun')} - {PR('n', 'd.w_fr.dpec', 2)}| < {HALF(2)} ∧ |{L('c4.exp_V')} - {L('mw.8178.Vc')} - {PR('n', 'd.w_fr.dtot', 2)}| < {HALF(2)} ∧ "
           f"|({L('c4.k474')} * (-{L('c4.sgra')}) * {L('c4.exp_R0')} - {L('mw.8178.vy')}) + ({L('mw.8178.vyd')} - {L('c4.vsun')}) - ({L('c4.exp_V')} - {L('mw.8178.Vc')})| < (1 / 10 : ℝ)"))
TH.append(("fit_degree_split_as_printed", f"|{L('q1.lmax.1')} - {L('q1.lmax.3')} - {PR('n', 'd.lm.d1', 2)}| < {HALF(2)} ∧ " + " ∧ ".join(f"|{L(f'q1.lmax.{L_}')} - {L('q1.lmax.3')}| < {PR('n', 'd.lm.dmax', 3)} + {HALF(3)}" for L_ in range(2, 9))))
TH.append(("same_source_shares_and_dr3_alone_as_printed", f"|{L('q2.pair.g')} / ({L('q2.dr4.g')} - {mw('8178', 'g')}) * 100 - {PR('n', 'd.dr4.share_rec', 0)}| < {HALF(0)} ∧ |{L('q2.pair.g')} / ({L('q2.dr4.g')} - {EXPG}) * 100 - {PR('n', 'd.w_dr4.share_print', 0)}| < {HALF(0)} ∧ "
           f"|({L('q2.dr3.g')} / {EXPG} - 1) * 100 - {PR('v', 'd.w_dr3.pct', 1)}| < {HALF(1)} ∧ " + zband(f"({L('q2.dr3.g')} - {EXPG})", [L("q2.dr3.s"), EXPS], "d.w_dr3.z")))
TH.append(("disclosed_odds_as_quoted_in_order", f"{L('mj.j4c')} < 1 ∧ 1 < {L('mj.j4a')} ∧ 1 < {L('mj.j3c')} ∧ {L('mj.j3c')} < {L('mj.j3a')}"))
TH.append(("contamination_shifts_negative", f"{L('q2.contam.min')} ≤ {L('q2.contam.max')} ∧ {L('q2.contam.max')} < 0"))
HEADER = ("/-\nGLN1 (DRAFT, NOT PUBLISHED): Lean certificate for the arithmetic the GLN1 note states, and nothing else.\n"
          "Every number is a fact read from the source lanes' committed files by GLN1_build.py (marked /- fact ID -/) or a\n"
          "rounding the note prints (marked /- printed ... -/); decimal literals are exact rationals. GLN1_audit.py checks each\n"
          "against GLN1_facts.json. It certifies differences, per cents, quadrature errors, sigma distances, the unit conversion\n"
          "and threshold comparisons; nothing about the physics or the code.\n"
          "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.\n-/\nimport Mathlib\n\nnamespace GLN1\n\n")
def lean(mut):
    out = HEADER
    for nm, st in TH:
        out += f"theorem {nm} :\n    {('¬ (' + st + ')') if mut else st} := by norm_num [abs_lt, abs_le]\n\n"
    return out + "end GLN1\n"
open(os.path.join(HERE, "GLN1.lean"), "w").write(lean(False)); open(os.path.join(HERE, "GLN1_MUTATE.lean"), "w").write(lean(True))
P(f"Lean: {len(TH)} theorems; mutant negates every one")

# ------------------------------------------------------------------ references: QAC4's per-entry table (its labels) and WBD1's two Gaia lines
def ref_item(key, src, fields, label):
    _rec(f"ref({key!r})", None)
    if src.startswith("WBD1 TeX"):
        return fields[0] + " [" + tex_plain(label) + "]"
    return "\\item " + "; ".join(tex_plain(f_) for f_ in fields) + ". [" + tex_plain(label) + "]"
def refs_tex():
    return ("\\section*{References}\nOne PROVISIONAL web look-up (QAC4), each entry with its own label; the two Gaia lines as the record's WBD1 note prints them. Check each against its source.\n"
            "\\begin{enumerate}\\setlength{\\itemsep}{0pt}\n" + "\n".join(ref_item(*ref) for ref in F["refs"]) + "\n\\end{enumerate}")
env = {"v": v, "n": n, "i": i, "t": t, "r": r, "w": w, "c": c, "rn": rn, "NTH": len(TH)}
body = open(os.path.join(HERE, "GLN1_note_body.tex")).read()
env["REFS"] = refs_tex()
TEXT = re.sub(r"<<(.+?)>>", lambda m: str(eval(m.group(1), env)), body)
if "<<" in TEXT or ">>" in TEXT: finish("BUILD: FAILED (unfilled placeholder in the note)", 1)
open(os.path.join(HERE, TEX), "w").write(TEXT)

# ------------------------------------------------------------------ metadata (creators and licence copied from WBD1's)
NEED_META_START = len(NEED)
title = "The Gaia DR4 Quasar Glide and the Circular-Orbit Acceleration at the Sun: a Quantified Excess"
desc = ("<p><b>AI-assisted research programme; not peer reviewed. Information only. A re-statement of numbers already computed "
        "and seen in the record's analyses; no new measurement; not blind. Frozen words first: QAC2 (where the excess lives, POST HOC) "
        f"{w('q2.word')}. The record's circular speed at the Sun comes from a rotation curve self-built by this project. Statements "
        "read from web pages are PROVISIONAL. The note decides between no theories of gravity; its section 1 discloses the authors' "
        f"interest: the record's frozen labels for this measurement, taken as V_c^2/R0, read {w('q1.label.canonical')} on both of "
        "the record's calibrations (form B is the authors' own adopted law); the record's post hoc red-team reading against the "
        f"directly measured circular speed, information only, says: \"{tm('q1.rt.read')}\".</b></p>"
        "<p>The Gaia DR4 quasar proper motions carry a glide, the aberration drift from the Solar System barycentre's acceleration "
        f"relative to the quasars. The record's DR4 fit gives the component towards the Galactic centre {n('q1.g')} +- {n('q1.s_stat')} "
        f"(statistical) x 1e-10 m/s^2; the Gaia Collaboration's paper gives {n('d.col_g')} +- {n('d.col_s')} (PROVISIONAL). A circular "
        f"orbit at the Sun has radial acceleration V_c^2/R0, whatever law of gravity sets the potential: {n('mw.8178.g')} from the record's "
        f"own DR4 circular speed at R0 = {n('mw.8178.R0')} kpc, and {n('d.exp_g')} as printed in the Gaia EDR3 paper (PROVISIONAL). The "
        f"measured values are larger by {n('d.pct_min', 1)} to {n('d.pct_max', 1)} per cent, {n('d.z_min', 1)} to {n('d.z_max', 1)} sigma "
        "under two stated error treatments (every stated measurement error; the same plus a 4 per cent model floor) and the "
        f"record's two errors for its own circular speed. On the same sources DR4 sits {v('q2.pair.g')} +- {n('q2.pair.sd')} above "
        f"DR3, {n('d.pair.share', 0)} per cent of the first difference, and no treatment contains a large-scale astrometric "
        f"systematic of that kind. The search for where the excess lives (QAC2, POST HOC) reads {w('q2.word')}: {n('q2.npow', 0)} "
        f"of {n('q2.nsplit', 0)} comparisons had power, none of them a latitude band or hemisphere, and no split differs by more "
        f"than |z| = {n('q2.zmax', 2)}. The excess has been stated in words before, by the Gaia Collaboration "
        "itself and for VLBI values; this note adds the quantification on DR4 values with the record's own circular speed and the "
        "splits. Three readings (more than the axisymmetric radial acceleration in the glide; a circular speed or R0 that is off; "
        "differing distance or frame conventions) are set out at equal strength, and none is chosen.</p>"
        "<p>Files: the note (PDF) and an archive of the analyses' files and code read, the two look-up files and the kit, with a Lean 4 "
        "certificate of the stated arithmetic (its every-theorem-negated mutant fails on every theorem), a map of pre-push commit "
        "hashes to their public twins, and sha256 of every file; record-wide files and files that quote the owner's chat words are "
        "cited by path and public commit, not archived.</p>"
        "<p>kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.</p>")
related = json.loads(F["text"]["wbd1.related"])
META = {"metadata": {"upload_type": "publication", "publication_type": "workingpaper", "language": "eng", "title": title,
                     "version": "1.0", "creators": json.loads(F["text"]["wbd1.creators"]), "description": desc,
                     "keywords": ["Gaia DR4", "quasar proper motions", "secular aberration drift", "solar system acceleration",
                                  "Galactic circular speed", "reference frames"],
                     "license": F["text"]["wbd1.license"],
                     "related_identifiers": [{"identifier": x, "relation": "references", "resource_type": "publication-workingpaper"} for x in related]},
        "built_from": {"creators_license": S.WBM, "lane": REL, "pin": F["pin"],
                       "record": "NEW standalone record (not a new version of any other record)",
                       "status": "DRAFT, NOT PUBLISHED"}}
json.dump(META, open(os.path.join(HERE, "GLN1.zenodo.json"), "w"), indent=1, ensure_ascii=False)

# ------------------------------------------------------------------ facts file
F["derived"] = D
F["printed"] = NEED[:NEED_META_START]
F["printed_meta"] = NEED[NEED_META_START:]
json.dump(F, open(os.path.join(HERE, "GLN1_facts.json"), "w"), indent=1, sort_keys=True, ensure_ascii=False)
P(f"facts: {len(V)} values, {len(F['words'])} words, {len(F['text'])} texts, {len(D)} derived, {len(F['refs'])} references, "
  f"{len(F['sources'])} source files (sha256 of each blob at {F['pin']}, equal to the disk bytes); {len(F['printed'])} needles printed in the note")

# ------------------------------------------------------------------ archive
CODE = [S.Q1 + f for f in ("qac1_fit.py", "qac1_redteam.py", "qac1_redteam_vc.py")] + \
       [S.Q2 + f for f in ("qac2_common.py", "qac2_forecast.py", "qac2_run.py")] + [S.MW + "run/mwd1_vc_r0_info.py"]
ARCH_SRC = [rel for rel in F["sources"] if rel in S.LANE_FILES]
_USER = re.escape(os.path.basename(os.path.expanduser("~"))).encode()
SCAN = re.compile(rb"/Use" rb"rs/|/ho" rb"me/[a-z]|[A-Za-z]:\\\\Use" rb"rs|" + _USER + rb"|[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+\.[A-Za-z0-9.-]*[a-z]{2,}")
OWNER_PAT = re.compile(r"(?:owner's words:?|owner:|owner typed|owner's typed words in its chat:|relaying the owner's|[Oo]wner's words, \d{4}-\d\d-\d\d[^:]*:)\s*(?:\*\*)?\s*(?:>\s*)?\"([^\"]{2,120})\"|\"([Yy]es[ ,][^\"]{0,80})\"|on the owner's words \"")
def blob(rel): return subprocess.run(["git", "-C", ROOT, "show", f"{F['pin']}:{rel}"], capture_output=True).stdout
def quotes_owner(b): return bool(OWNER_PAT.search(" ".join(b.decode("utf-8", "replace").split())))
KITF = ("FROZEN_CRITERIA.md", "DEPARTURES.md", "REVIEW_INDEPENDENT.md", "REVIEW_RESPONSE.md", "GLN1_sources.py", "GLN1_note_body.tex", "GLN1_build.py", "GLN1.lean", "GLN1_MUTATE.lean",
        "GLN1_facts.json", "GLN1.zenodo.json", "README.md", "GLN1_audit.py", "GLN1_publish.py",
        "GLN1_publish_refusal_test.py", "compile.txt", "compile_MUTATE.txt", "GLN1_commit_map.json")
def last_origin_commit(rel):
    return subprocess.run(["git", "-C", ROOT, "log", "-1", "--format=%h", "--abbrev=10", F["pin"], "--", rel], capture_output=True, text=True).stdout.strip()
CITED, ARCHB, SCAN_FAIL = {}, {}, []
for rel in ARCH_SRC + CODE:
    if "_external_data/" in rel or "/data/" in rel: finish(f"BUILD: FAILED ({rel} is a data path)", 1)
    b = blob(rel)
    if not b: finish(f"BUILD: FAILED ({rel} not at the pin)", 1)
    if quotes_owner(b) or SCAN.search(b): CITED[rel] = last_origin_commit(rel); SCAN_FAIL.append(rel)
    else: ARCHB[rel] = b
for rel in F["sources"]:
    if rel not in ARCH_SRC: CITED[rel] = last_origin_commit(rel)
P(f"archive scan: {len(ARCH_SRC) + len(CODE)} files scanned (home path, username, e-mail, owner chat quote); cited instead: {SCAN_FAIL or 'none'}")

# ------------------------------------------------------------------ compile (TeX, Lean) before the archive, so compile outputs are archived
rt, _ = run(SANDBOX + ["tectonic", "--only-cached", TEX], HERE, os.path.join(HERE, "GLN1_tex_build.txt"))
if rt != 0 or not os.path.isfile(os.path.join(HERE, PDF)): finish("BUILD: FAILED (tectonic; see GLN1_tex_build.txt)", 1)
import fitz
npages = len(fitz.open(os.path.join(HERE, PDF)))
P(f"PDF: {PDF} ({npages} pages), tectonic offline, exit 0")
rel = os.path.relpath(HERE, LEAN_DIR)
rl, tl = run(SANDBOX + ["lake", "env", "lean", f"{rel}/GLN1.lean"], LEAN_DIR, os.path.join(HERE, "compile.txt"), os.path.join(HERE, "GLN1.lean"))
rm, tm = run(SANDBOX + ["lake", "env", "lean", f"{rel}/GLN1_MUTATE.lean"], LEAN_DIR, os.path.join(HERE, "compile_MUTATE.txt"), os.path.join(HERE, "GLN1_MUTATE.lean"))
lines = open(os.path.join(HERE, "GLN1_MUTATE.lean")).read().splitlines()
starts = [k + 1 for k, l in enumerate(lines) if l.startswith("theorem ")] + [len(lines) + 1]
errl = {int(m.group(1)) for m in re.finditer(r"GLN1_MUTATE\.lean:(\d+):\d+: error", tm)}
nerr = sum(any(starts[j] <= q < starts[j + 1] for q in errl) for j in range(len(starts) - 1))
P(f"Lean: GLN1.lean exit {rl} (must be 0, no error, no sorry); mutant exit {rm}, theorems with an error {nerr} of {len(TH)} (must be all)")

# ------------------------------------------------------------------ commit map: hashes inside archived files -> public twins
HEXC = re.compile(rb"(?<![0-9a-fA-F])([0-9a-f]{10})(?![0-9a-fA-F])")
def _isc(h): return subprocess.run(["git", "-C", ROOT, "cat-file", "-e", h + "^{commit}"], capture_output=True).returncode == 0
def _pub(h): return subprocess.run(["git", "-C", ROOT, "merge-base", "--is-ancestor", h, "origin/main"], capture_output=True).returncode == 0
ORIGIN_SUBJ = {}
for ln in subprocess.run(["git", "-C", ROOT, "log", "origin/main", "--format=%h%x09%s", "--abbrev=10"], capture_output=True, text=True).stdout.splitlines():
    h_, _, sj = ln.partition("\t"); ORIGIN_SUBJ.setdefault(sj, h_)
KITB = {f"{REL}/{fn}": open(os.path.join(HERE, fn), "rb").read() for fn in KITF if os.path.isfile(os.path.join(HERE, fn)) and fn != "GLN1_commit_map.json"}
CMAP = {}
for rel_, b in list(ARCHB.items()) + list(KITB.items()):
    for h in sorted(set(x.decode() for x in HEXC.findall(b))):
        if h in CMAP or not _isc(h) or _pub(h): continue
        sj = subprocess.run(["git", "-C", ROOT, "log", "-1", "--format=%s", h], capture_output=True, text=True).stdout.strip()
        CMAP[h] = {"public": ORIGIN_SUBJ.get(sj), "first_seen_in": rel_}     # matched by subject; subjects not stored (they can quote the owner)
cmap_txt = ("Commit hashes that appear inside archived files and are not on the public branch (pre-push local hashes), each with its\n"
            "public twin (the origin/main commit with the same subject), or 'none' (this kit's own unpushed commits and others).\n" +
            "".join(f"{h} -> {v_['public'] or 'none'}\n" for h, v_ in sorted(CMAP.items())))
json.dump(CMAP, open(os.path.join(HERE, "GLN1_commit_map.json"), "w"), indent=1, sort_keys=True)
P(f"commit map: {len(CMAP)} non-public hashes inside archived files; {sum(1 for v_ in CMAP.values() if v_['public'])} with a public twin")

MANI = {}
def _zput(z, name, b):
    zi = zipfile.ZipInfo(f"GLN1/{name}", date_time=(2026, 12, 4, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
    z.writestr(zi, b); MANI[name] = hashlib.sha256(b).hexdigest()
with zipfile.ZipFile(os.path.join(HERE, ZIP), "w", zipfile.ZIP_DEFLATED) as z:
    for rel_, b in sorted(ARCHB.items()):
        _zput(z, rel_, b)
    for fn in KITF:
        p_ = os.path.join(HERE, fn)
        if os.path.isfile(p_): _zput(z, f"{REL}/{fn}", open(p_, "rb").read())
    _zput(z, "COMMIT_MAP.txt", cmap_txt.encode())
    cited_txt = ("Cited by repository path and public commit, not archived (record-wide files, and any file that quotes the owner's "
                 "chat words; the owner can reverse this):\n" + "".join(f"{r_} @ {h}\n" for r_, h in sorted(CITED.items())))
    _zput(z, "CITED_NOT_ARCHIVED.txt", cited_txt.encode())
json.dump({"archived": MANI, "cited_not_archived": CITED, "kit_files": [f"{REL}/{fn}" for fn in KITF if os.path.isfile(os.path.join(HERE, fn))]},
          open(os.path.join(HERE, "GLN1_archive_manifest.json"), "w"), indent=1, sort_keys=True)
P(f"archive: {len(MANI)} files in {ZIP}; {len(CITED)} files cited by path and public commit, not archived")
for b in [open(os.path.join(HERE, fn), "rb").read() for fn in (TEX, "GLN1.zenodo.json", "GLN1_facts.json")]:
    if SCAN.search(b): finish("BUILD: FAILED (home path, username or e-mail address in an output)", 1)
if rl != 0 or "error" in tl or "sorry" in tl or rm == 0 or nerr < len(TH): finish("BUILD: FAILED (Lean)", 1)
if not 4 <= npages <= 6: finish(f"BUILD: FAILED (PDF has {npages} pages; 4 to 6 required)", 1)
for fn in (PDF, ZIP):
    P(f"md5 {fn} {hashlib.md5(open(os.path.join(HERE, fn), 'rb').read()).hexdigest()}")
finish("BUILD: FINAL", 0)
