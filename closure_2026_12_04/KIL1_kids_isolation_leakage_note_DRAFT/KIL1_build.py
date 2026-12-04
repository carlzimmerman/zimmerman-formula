#!/usr/bin/env python3
"""KIL1 deposit kit (DRAFT, NOT PUBLISHED), step 1: build.

Reads every number and lane word through KIL1_sources.facts() (each file's sha256 recorded), computes the derived
arithmetic listed in FROZEN_CRITERIA.md section 3, writes KIL1_facts.json (with every printed needle), fills the note
(TeX -> PDF with tectonic, cached resources only, network denied), writes the Lean certificate and its mutant (every
theorem negated; must fail on every theorem), the Zenodo metadata (creators and licence copied from FBL1's), and the
archive of every source file read plus each source lane's FROZEN_CRITERIA / RESULT / DEPARTURES (only files tracked at
HEAD) and the kit, with a sha256 manifest. Ends "BUILD: FINAL" only if the PDF compiles, the certificate compiles and
the mutant fails on every theorem. Nothing is deposited; Zenodo is never contacted.

  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_build.py

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import glob, hashlib, importlib.util, json, math, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]; NICE = ["nice", "-n", "17"]
TEX = "KIL1_kids_isolation_leakage_2026.tex"; PDF = TEX.replace(".tex", ".pdf"); ZIP = "KIL1_archive_2026.zip"
FBL1_META = "closure_2026_12_03/FBL1_form_b_lensing_note/FBL1.zenodo.json"
FT = ("canonical", "alt")
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
def finish(last, code):
    P(last); open(os.path.join(HERE, "KIL1_build.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)
def run(cmd, cwd, out):
    r = subprocess.run(NICE + cmd, cwd=cwd, capture_output=True, text=True)
    txt = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
    open(out, "w").write(txt + f"exit {r.returncode}\n"); return r.returncode, txt
def tracked(rel): return subprocess.run(["git", "-C", ROOT, "cat-file", "-e", f"HEAD:{rel}"], capture_output=True).returncode == 0

# ------------------------------------------------------------------ facts
spec = importlib.util.spec_from_file_location("kil1src", os.path.join(HERE, "KIL1_sources.py"))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
F = S.facts(ROOT)
V = F["values"]


def derived(V):
    """The derived arithmetic of FROZEN_CRITERIA.md section 3 (the audit recomputes it with this same function)."""
    D = {}
    D["pct_vetoed"] = 100.0 * V["ksi1.n.C_vetoed"] / V["ksi1.n.C"]
    D["pct_matched_any"] = 100.0 * V["ksi1.n.matched_any"] / V["ksi1.n.W10"]
    D["pct_M"] = 100.0 * V["ksi1.n.M"] / V["ksi1.n.W10"]
    D["pct_sat_in_M"] = 100.0 * V["ksi1.n.S_sat"] / V["ksi1.n.M"]
    D["w10_outside_bins"] = V["ksy1.n.W10"] - sum(V[f"ksy1.bin{b}.HF.nW10"] for b in (1, 2, 3, 4))
    D["hf_outside_bins"] = V["ksy1.n.HF"] - sum(V[f"ksy1.bin{b}.HF.n"] for b in (1, 2, 3, 4))
    for b in (1, 2, 3, 4):
        D[f"bin{b}.keep"] = 100.0 * V[f"ksy1.bin{b}.HF.n"] / V[f"ksy1.bin{b}.HF.nW10"]
    D["bite_z"] = (V["ksi1.bite.ratio"] - 1.0) / V["ksi1.bite.sigma"]
    for ft in FT:
        D[f"{ft}.w10_minus_M"] = V[f"ksy1.{ft}.W10.g1m"] - V[f"ksi1.{ft}.M.g1m"]
        D[f"{ft}.DCz"] = V[f"ksi1.{ft}.DC"] / V[f"ksi1.{ft}.DC_sig"]
        D[f"{ft}.DIz"] = V[f"ksi1.{ft}.DI"] / V[f"ksi1.{ft}.DI_sig"]
        D[f"{ft}.twoDI"] = 2.0 * V[f"ksi1.{ft}.DI_sig"]
        D[f"{ft}.ksi1null_z"] = V[f"ksi1.{ft}.null.delta"] / V[f"ksi1.{ft}.null.sigma"]
        D[f"{ft}.ksy1null_z"] = V[f"ksy1.{ft}.null.D"] / V[f"ksy1.{ft}.null.sigma"]
        D[f"{ft}.ksi2null_z"] = V[f"ksi2.null.{ft}.D"] / V[f"ksi2.null.{ft}.sigma"]
        for r in ("f20", "f30", "HF"):
            D[f"{ft}.{r}.Dz"] = V[f"ksy1.{ft}.{r}.D"] / V[f"ksy1.{ft}.{r}.D_sig"]
        D[f"{ft}.model_pct"] = 100.0 * V[f"hfg1.{ft}.split.model"] / V[f"hfg1.{ft}.split.D"]
        D[f"{ft}.split_model_abs"] = -V[f"hfg1.{ft}.split.model"]
        for g in ("G1M", "G3M"):
            for st in ("HF", "W10"):
                D[f"{ft}.a1.{g}.{st}"] = -V[f"hfg1.{ft}.a1.{g}.{st}"]
        D[f"{ft}.t2bound"] = 2.0 * V[f"ksy1.t2.{ft}.sigma"] / V[f"ksy1.t2.{ft}.gap"]
        for sp in ("SKY", "BRIGHT", "ZED"):
            D[f"{ft}.{sp}.Dz"] = V[f"ksi2.{sp}.{ft}.D"] / V[f"ksi2.{sp}.{ft}.D_sig"]
            D[f"{ft}.{sp}.twoD"] = 2.0 * V[f"ksi2.{sp}.{ft}.D_sig"]
    D["max_split_z"] = max(abs(D[f"{ft}.{sp}.Dz"]) for ft in FT for sp in ("SKY", "BRIGHT", "ZED"))
    hs = [V[f"ksi2.{sp}.{ft}.{h}.g1m_sig"] for sp in ("SKY", "BRIGHT", "ZED") for ft in FT for h in ("half1", "half2")]
    D["min_half_sig"], D["max_half_sig"] = min(hs), max(hs)
    for sp in ("SKY", "BRIGHT", "ZED"):
        D[f"{sp}.nsum"] = V[f"ksi2.{sp}.n1"] + V[f"ksi2.{sp}.n2"]
    D["MminusCS"] = V["ksi1.n.M"] - V["ksi1.n.C"] - V["ksi1.n.S_sat"]
    D["CminusVI"] = V["ksi1.n.C"] - V["ksi1.n.C_vetoed"] - V["ksi1.n.I"]
    return D


D = derived(V)
def G(k): return float(D[k[2:]]) if k.startswith("d.") else float(V[k])

# ------------------------------------------------------------------ formatting; every printed needle recorded
NEED = []
def _rec(expr, needle): NEED.append([expr, needle]); return needle
def v(k, nd=3): return _rec(f"v({k!r},{nd})", f"{G(k):+.{nd}f}")
def n(k, nd=3): return _rec(f"n({k!r},{nd})", f"{G(k):.{nd}f}")
def s(k): return _rec(f"s({k!r})", f"{G(k):+.1f}")
def a(k): return _rec(f"a({k!r})", f"{abs(G(k)):.1f}")
def i(k): return _rec(f"i({k!r})", f"{int(round(G(k))):,}")
def pe(k):
    m_, e_ = f"{G(k):.1e}".split("e"); _rec(f"pe({k!r})", m_); return f"{m_}\\times10^{{{int(e_)}}}"
def e(k, nd=4):
    m_, e_ = f"{G(k):.{nd}e}".split("e"); _rec(f"e({k!r},{nd})", m_); return f"{m_}\\times10^{{{int(e_)}}}"
def x(k):
    ex = int(round(math.log10(G(k)))); assert abs(10.0 ** ex - G(k)) < 1e-30; return f"10^{{{ex}}}"
def tex_text(t):
    for raw, tx in (("r_sat(f_M⋆ > 0.1) > 3 h70^-1 Mpc", "$r_{\\rm sat}(f_{M_\\star} > 0.1) > 3\\,h_{70}^{-1}$\\,Mpc"),
                    ("log M* > log M*_lens - 1", "$\\log M_\\star > \\log M_{\\star,\\rm lens} - 1$"),
                    ("|dchi| < W", "$|\\Delta\\chi| < W$"),
                    ("R<0.3 h70−1 Mpc", "$R<0.3\\,h_{70}^{-1}$\\,Mpc"), ("∼80%", "$\\sim$80\\%"),
                    ("log Lsun/h^2", "$\\log L_\\odot/h^2$"), ("\\log L_\\odot / h^2", "$\\log L_\\odot/h^2$")):
        t = t.replace(raw, "\x00" + tx + "\x01")
    parts = re.split(r"(\x00[^\x01]*\x01)", t)
    return "".join(p_[1:-1] if p_.startswith("\x00") else _tex_plain(p_) for p_ in parts)
def _tex_plain(t):
    t = t.replace("\\", "").replace("–", "--").replace("&", "\\&").replace("%", "\\%").replace("#", "\\#").replace("_", "\\_").replace("<=", "$\\le$").replace(">=", "$\\ge$").replace("⋆", "$_\\star$").replace("^-1", "$^{-1}$")
    return re.sub(r"(?<![\\$])([<>])", r"$\1$", t)
def t(k): _rec(f"t({k!r})", None); return tex_text(F["text"][k])
def w(k): return _rec(f"w({k!r})", F["words"][k])
def c(k): return "\\texttt{" + _rec(f"c({k!r})", F["commits"][k]) + "}"

# ------------------------------------------------------------------ Lean certificate: the arithmetic the note states
def L(k): return f"(/- fact {k} -/ ({V[k]!r} : ℝ))"
def PR(fmtname, k, nd=None):
    """A printed rounding as a Lean literal, tagged so the audit can recompute it."""
    val = {"n": lambda: f"{G(k):.{nd}f}", "a": lambda: f"{abs(G(k)):.1f}", "s": lambda: f"{G(k):+.1f}"}[fmtname]()
    return f"(/- printed {fmtname} {k} {nd} -/ ({val} : ℝ))"
TH = []
TH.append(("ksi1_set_sizes_add_up", f"{L('ksi1.n.M')} = {L('ksi1.n.C')} + {L('ksi1.n.S_sat')} ∧ {L('ksi1.n.C')} = {L('ksi1.n.C_vetoed')} + {L('ksi1.n.I')} ∧ {L('ksi1.n.M')} ≤ {L('ksi1.n.matched_any')}"))
TH.append(("ksi1_vetoed_fraction_as_printed", f"|{L('ksi1.n.C_vetoed')} / {L('ksi1.n.C')} * 100 - {PR('n', 'd.pct_vetoed', 0)}| < 0.5 ∧ |{L('ksi1.n.C_vetoed')} / {L('ksi1.n.C')} * 100 - {PR('n', 'd.pct_vetoed', 1)}| < 0.05"))
TH.append(("ksi1_below_power_floor", f"{L('ksi1.n.I')} < {L('ksi1.rule.floor')}"))
TH.append(("ksi1_bite_below_bar_as_printed", f"({L('ksi1.bite.ratio')} - 1) / {L('ksi1.bite.sigma')} < {L('ksi1.rule.bite_z')} ∧ |({L('ksi1.bite.ratio')} - 1) / {L('ksi1.bite.sigma')} - {PR('a', 'd.bite_z')}| < 0.05"))
TH.append(("ksi1_k2_per_cell_above_tolerance", f"{L('ksi1.k2.per_cell')} * 100 > {L('ksy1.rule.k2_tol_pct')} ∧ {L('ksy1.k2.stacked')} * 100 < {L('ksy1.rule.k2_tol_pct')}"))
TH.append(("hf_not_nested_in_f30", f"{L('ksy1add.HF_not_f30')} = {L('count.HF_not_f30')} ∧ {L('ksy1add.HF_not_f20')} = {L('count.HF_not_f20')} ∧ {L('ksy1add.n_HF')} = {L('count.n_HF')} ∧ {L('count.HF_and_f30')} + {L('count.HF_not_f30')} = {L('count.n_HF')} ∧ {L('count.n_HF')} = {L('ksy1.n.HF')} ∧ {L('count.n_f30')} = {L('ksy1.n.f30')} ∧ {L('ksy1.bin4.f30.n')} < {L('ksy1.bin4.HF.n')} ∧ {L('ksy1add.f20.all')} = {L('ksy1.n.f20')} ∧ {L('ksy1add.f20.bin1')} + {L('ksy1add.f20.bin2')} + {L('ksy1add.f20.bin3')} + {L('ksy1add.f20.bin4')} ≤ {L('ksy1.n.f20')}"))
TH.append(("hfg1_footings_agree_on_split", f"|{L('hfg1.canonical.split.data')} - {L('hfg1.alt.split.data')}| < 0.001 ∧ |{L('hfg1.canonical.split.model')} - {L('hfg1.alt.split.model')}| < 0.001"))
TH.append(("ksy1_addendum_sigma_as_computed", f"|{L('ksy1.canonical.HF.D')} / {L('ksy1.canonical.HF.D_sig')} - {L('ksy1add.drop_sig.canonical')}| < 0.005 ∧ |{L('ksy1.alt.HF.D')} / {L('ksy1.alt.HF.D_sig')} - {L('ksy1add.drop_sig.alt')}| < 0.005"))
TH.append(("hfg1_sets_as_ksy1", f"{L('hfg1.n.HF230')} = {L('ksy1.n.HF')} ∧ {L('hfg1.n.W10')} = {L('ksy1.n.W10')} ∧ {L('hfg1.n.HF460')} < {L('hfg1.n.HF345')} ∧ {L('hfg1.n.HF345')} < {L('hfg1.n.HF230')}"))
TH.append(("hf_kept_per_bin_as_printed", " ∧ ".join(f"|{L(f'ksy1.bin{b}.HF.n')} / {L(f'ksy1.bin{b}.HF.nW10')} * 100 - {PR('n', f'd.bin{b}.keep', 1)}| < 0.05" for b in (1, 2, 3, 4)) + f" ∧ {L('ksy1.n.W10')} - ({L('ksy1.bin1.HF.nW10')} + {L('ksy1.bin2.HF.nW10')} + {L('ksy1.bin3.HF.nW10')} + {L('ksy1.bin4.HF.nW10')}) = {PR('n', 'd.w10_outside_bins', 0)} ∧ {L('ksy1.n.HF')} - ({L('ksy1.bin1.HF.n')} + {L('ksy1.bin2.HF.n')} + {L('ksy1.bin3.HF.n')} + {L('ksy1.bin4.HF.n')}) = {PR('n', 'd.hf_outside_bins', 0)}"))
TH.append(("ksi1_matched_fractions_as_printed", f"|{L('ksi1.n.matched_any')} / {L('ksi1.n.W10')} * 100 - {PR('n', 'd.pct_matched_any', 1)}| < 0.05 ∧ |{L('ksi1.n.M')} / {L('ksi1.n.W10')} * 100 - {PR('n', 'd.pct_M', 1)}| < 0.05 ∧ |{L('ksi1.n.S_sat')} / {L('ksi1.n.M')} * 100 - {PR('n', 'd.pct_sat_in_M', 1)}| < 0.05"))
TH.append(("hf_lines_of_sight_underdense", f"{L('iso1.excess_mb.HF')} < 0 ∧ 0 < {L('iso1.excess_mb.W10')}"))
TH.append(("ksi1_inner_groups_pass", " ∧ ".join(f"|{L(f'ksi1.{ft}.{st}.{g}_sig')}| ≤ 2" for ft in FT for st in ("M", "C", "I") for g in ("G100", "G200", "G300"))))
TH.append(("ksi2_largest_split_and_half_range_as_printed", " ∧ ".join(f"|{L(f'ksi2.{sp}.{ft}.D')} / {L(f'ksi2.{sp}.{ft}.D_sig')}| < {PR('a', 'd.max_split_z')} + 0.05" for sp in ("SKY", "BRIGHT", "ZED") for ft in FT) + " ∧ " + " ∧ ".join(f"{PR('a', 'd.min_half_sig')} - 0.05 ≤ {L(f'ksi2.{sp}.{ft}.{h}.g1m_sig')} ∧ {L(f'ksi2.{sp}.{ft}.{h}.g1m_sig')} < {PR('a', 'd.max_half_sig')} + 0.05" for sp in ("SKY", "BRIGHT", "ZED") for ft in FT for h in ("half1", "half2"))))
for ft in FT:
    TH.append((f"ksi1_no_power_gap_unseeable_{ft}", f"{L('ksi1.rule.gap')} ≤ 2 * {L(f'ksi1.{ft}.DI_sig')} ∧ |2 * {L(f'ksi1.{ft}.DI_sig')} - {PR('n', f'd.{ft}.twoDI', 2)}| < 0.005"))
    TH.append((f"ksi1_delta_C_as_printed_{ft}", f"{L(f'ksi1.{ft}.DC')} < 0 ∧ |{L(f'ksi1.{ft}.DC')} / {L(f'ksi1.{ft}.DC_sig')} - (-{PR('a', f'd.{ft}.DCz')})| < 0.05 ∧ {L(f'ksi1.{ft}.DC')} / {L(f'ksi1.{ft}.DC_sig')} > -3"))
    TH.append((f"ksi1_matched_within_two_sigma_{ft}", f"|{L(f'ksi1.{ft}.M.g1m_sig')}| ≤ 2 ∧ {L(f'ksy1.{ft}.W10.g1m_sig')} > 2"))
    TH.append((f"ksi1_w10_minus_matched_as_printed_{ft}", f"|({L(f'ksy1.{ft}.W10.g1m')} - {L(f'ksi1.{ft}.M.g1m')}) - {PR('n', f'd.{ft}.w10_minus_M', 2)}| < 0.005"))
    TH.append((f"nested_selections_fall_{ft}", f"{L(f'ksy1.{ft}.f30.g1m')} < {L(f'ksy1.{ft}.f20.g1m')} ∧ {L(f'ksy1.{ft}.f20.g1m')} < {L(f'ksy1.{ft}.W10.g1m')} ∧ {L(f'ksy1.{ft}.HF.g1m')} < {L(f'ksy1.{ft}.f30.g1m')}"))
    TH.append((f"hfg1_split_adds_up_{ft}", f"|{L(f'hfg1.{ft}.split.data')} + {L(f'hfg1.{ft}.split.model')} - {L(f'hfg1.{ft}.split.D')}| < 0.0005 ∧ |{L(f'hfg1.{ft}.split.D')} - {L(f'ksy1.{ft}.HF.D')}| < 0.0005 ∧ {L(f'hfg1.{ft}.split.model')} < 0 ∧ |{L(f'hfg1.{ft}.split.model')} / {L(f'hfg1.{ft}.split.D')} * 100 - {PR('n', f'd.{ft}.model_pct', 0)}| < 0.5"))
    TH.append((f"hfg1_neighbour_term_larger_for_HF_{ft}", f"{L(f'hfg1.{ft}.a1.G1M.HF')} < {L(f'hfg1.{ft}.a1.G1M.W10')} ∧ {L(f'hfg1.{ft}.a1.G3M.HF')} < {L(f'hfg1.{ft}.a1.G3M.W10')} ∧ {L(f'hfg1.{ft}.a1.G3M.HF')} < {L(f'hfg1.{ft}.a1.G1M.HF')} ∧ {L(f'hfg1.{ft}.a1.G1M.W10')} < 0"))
    TH.append((f"hfg1_outer_pass_and_fails_{ft}", f"|{L(f'hfg1.{ft}.G1M_sig')}| ≤ 2 ∧ |{L(f'hfg1.{ft}.G3M_sig')}| ≤ 2 ∧ |{L(f'hfg1.{ft}.G200_sig')}| ≤ 2 ∧ |{L(f'hfg1.{ft}.G300_sig')}| ≤ 2 ∧ {L(f'hfg1.{ft}.p')} < 0.01"))
    TH.append((f"hfg1_depth_converged_{ft}", f"|{L(f'hfg1.{ft}.HF345.D')}| ≤ 2 * {L(f'hfg1.{ft}.HF345.D_sig')} ∧ |{L(f'hfg1.{ft}.HF460.D')}| ≤ 2 * {L(f'hfg1.{ft}.HF460.D_sig')} ∧ {L(f'hfg1.{ft}.HF345.chi2')} < {L(f'hfg1.{ft}.chi2')} ∧ {L(f'hfg1.{ft}.HF460.chi2')} < {L(f'hfg1.{ft}.chi2')}"))
    TH.append((f"ksi2_smallest_visible_difference_as_printed_{ft}", " ∧ ".join(f"|2 * {L(f'ksi2.{sp}.{ft}.D_sig')} - {PR('n', f'd.{ft}.{sp}.twoD', 2)}| < 0.005" for sp in ("SKY", "BRIGHT", "ZED"))))
    TH.append((f"ladder_HF_passes_and_drops_{ft}", f"|{L(f'ksy1.{ft}.HF.g1m_sig')}| ≤ 2 ∧ {L(f'ksy1.{ft}.HF.D')} < -{L('ksy1.rule.nsig_line')} * {L(f'ksy1.{ft}.HF.D_sig')}"))
    for r in ("f20", "f30", "HF"):
        TH.append((f"ladder_{r}_sigma_distance_as_printed_{ft}", f"|{L(f'ksy1.{ft}.{r}.D')} / {L(f'ksy1.{ft}.{r}.D_sig')} - {PR('s', f'd.{ft}.{r}.Dz')}| < 0.05"))
    TH.append((f"nulls_within_three_sigma_{ft}", f"|{L(f'ksy1.{ft}.null.D')}| < 3 * {L(f'ksy1.{ft}.null.sigma')} ∧ |{L(f'ksi1.{ft}.null.delta')}| < 3 * {L(f'ksi1.{ft}.null.sigma')} ∧ |{L(f'ksi2.null.{ft}.D')}| < 3 * {L(f'ksi2.null.{ft}.sigma')}"))
    TH.append((f"t2_random_bound_as_printed_{ft}", f"|{L(f'ksy1.t2.{ft}.amp')}| < 2 * {L(f'ksy1.t2.{ft}.sigma')} ∧ |2 * {L(f'ksy1.t2.{ft}.sigma')} / {L(f'ksy1.t2.{ft}.gap')} - {PR('n', f'd.{ft}.t2bound', 2)}| < 0.005"))
    TH.append((f"hf_gate_still_fails_{ft}", f"{L(f'ksy1.{ft}.HFadd.p')} < 0.01 ∧ |{L(f'ksy1.{ft}.HFadd.G1M_sig')}| ≤ 2 ∧ |{L(f'ksy1.{ft}.HFadd.G3M_sig')}| ≤ 2"))
    for sp in ("SKY", "BRIGHT", "ZED"):
        TH.append((f"ksi2_{sp.lower()}_same_in_both_halves_{ft}", f"|{L(f'ksi2.{sp}.{ft}.D')}| ≤ 2 * {L(f'ksi2.{sp}.{ft}.D_sig')} ∧ 2 < {L(f'ksi2.{sp}.{ft}.half1.g1m_sig')} ∧ 2 < {L(f'ksi2.{sp}.{ft}.half2.g1m_sig')}"))
TH.append(("hf_canonical_inner_group_fails", f"2 < {L('ksy1.canonical.HFadd.G100_sig')} ∧ {L('ksy1.alt.HFadd.G100_sig')} < 2"))
for sp in ("SKY", "BRIGHT", "ZED"):
    TH.append((f"ksi2_{sp.lower()}_halves_add_to_w10", f"{L(f'ksi2.{sp}.n1')} + {L(f'ksi2.{sp}.n2')} = {L('ksy1.n.W10')}"))
HEADER = ("/-\nKIL1 (DRAFT, NOT PUBLISHED): Lean certificate for the arithmetic the KIL1 note states, and nothing else.\n"
          "Every number is a fact read from the source lanes' committed files by KIL1_build.py (marked /- fact ID -/) or a\n"
          "rounding the note prints (marked /- printed ... -/); KIL1_audit.py checks each against KIL1_facts.json.\n"
          "It certifies set sizes, fractions, differences, ratios and sigma distances; nothing about the physics or the code.\n"
          "kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.\n-/\nimport Mathlib\n\nnamespace KIL1\n\n")
def lean(mut):
    out = HEADER
    for nm, st in TH:
        out += f"theorem {nm} :\n    {('¬ (' + st + ')') if mut else st} := by norm_num [abs_lt, abs_le]\n\n"
    return out + "end KIL1\n"
open(os.path.join(HERE, "KIL1.lean"), "w").write(lean(False)); open(os.path.join(HERE, "KIL1_MUTATE.lean"), "w").write(lean(True))
P(f"Lean: {len(TH)} theorems; mutant negates every one")

# ------------------------------------------------------------------ the note
body = open(os.path.join(HERE, "KIL1_note_body.tex")).read()
# ------------------------------------------------------------------ references: only from KIL1C CITATIONS.md (D8)
REF_ORDER = ("E1", "E2", "E3", "E4", "E5", "E7", "E9", "E10", "E11", "E13", "E14", "E12")
def _clean(fld):
    """Drop the look-up's own trailing commentary in parentheses; never add to a field."""
    return re.sub(r"\s*\((?:[^()]*(?:per the|authors|arXiv-issued|published|v1 |arXiv title|arXiv lists|contacts named|listed on|single table|the latter)[^()]*)\)\s*$", "", fld).strip()
def _first_author(a_):
    a_ = _clean(a_); parts = [p_.strip() for p_ in a_.split(",")]
    return a_ if len(parts) <= 3 or a_.endswith("et al.") else parts[0] + " et al."
REF_USED = []
def refs_tex():
    T_ = F["text"]; items = []
    for eid in REF_ORDER:
        st = T_.get(f"cite.{eid}.status")
        if st not in ("READ ON THE PAGE", "PARTLY READ"): raise SystemExit(f"reference {eid} has status {st}")
        if eid == "E13":
            fields = [_clean(T_[f"cite.{eid}.official"]).strip('"'), T_[f"cite.{eid}.version"].split(" (")[0], "made by " + _clean(T_[f"cite.{eid}.made"])]
            url = T_[f"cite.{eid}.page"]
        else:
            fields = [_first_author(T_[f"cite.{eid}.authors"]), _clean(T_[f"cite.{eid}.title"]), _clean(T_[f"cite.{eid}.journal"]),
                      "doi:" + _clean(T_[f"cite.{eid}.doi"]), "arXiv:" + _clean(T_[f"cite.{eid}.arxiv"])]
            url = None
            if st == "PARTLY READ" and eid != "E12": raise SystemExit(f"PARTLY READ reference {eid} not allowed")
        num = str(REF_ORDER.index(eid) + 1)
        two = T_["refchk.two_pages"].split(",")
        if eid == "E4" and num == T_["refchk.differs"]:
            fields[1] = T_["refchk.E4.title_doi"]                  # the DOI record's form; the arXiv form stays in the facts file
            label = "read on two pages; title as in the DOI record"
        elif num in two:
            label = "read on two pages"
        elif num == T_["refchk.doi_one_page"]:
            label = "read on two pages, DOI on one page"
        elif num == T_["refchk.one_page"]:
            label = "read on one page"
        else:
            raise SystemExit(f"reference {num} has no second-check verdict")
        if eid == "E12": fields[2] = fields[2] + ", article " + T_["refchk.E12.article"]
        if eid == "E11": fields[2] = fields[2] + " (" + T_["refchk.E11.year"] + ")"
        REF_USED.append([eid, st, fields, label])
        body_ = ", ".join(tex_text(f_.replace("`", "")) for f_ in fields) + (f", \\url{{{url}}}" if url else "")
        items.append(f"\\item {body_}. [{label}]")
    return ("\\section*{References (two PROVISIONAL look-ups; check each against its source)}\n\\begin{enumerate}\\setlength{\\itemsep}{0pt}\n"
            + "\n".join(items) + "\n\\end{enumerate}")
env = {"v": v, "n": n, "s": s, "a": a, "i": i, "pe": pe, "e": e, "x": x, "t": t, "w": w, "c": c, "NTH": len(TH), "REFS": None}
env["REFS"] = refs_tex()
T = re.sub(r"<<(.+?)>>", lambda m: str(eval(m.group(1), env)), body)
if "<<" in T or ">>" in T: finish("BUILD: FAILED (unfilled placeholder in the note)", 1)
open(os.path.join(HERE, TEX), "w").write(T)

# ------------------------------------------------------------------ metadata (creators and licence copied from FBL1's)
fb = json.load(open(os.path.join(ROOT, FBL1_META)))["metadata"]
NEED_META_START = len(NEED)
title = "How Isolated Are Photometrically Isolated Lenses? The KiDS Galaxy-Galaxy Lensing Signal at 0.5-1.1 Mpc Under Stricter Photometric Selections and a DESI Spectroscopic Check"
desc = ("<p><b>AI-assisted research programme; not peer reviewed. Information only. Not blind: each analysis began after "
        "the 0.5-1.1 Mpc excess was known; KSI1's readings are POST HOC information; KSI2 and HFG1 are POST HOC by their own "
        f"statements. Frozen words first: KSI1 {w('ksi1.word.canonical')} / {w('ksi1.word.alt')} (would-be {w('ksi1.would.canonical')}); KSY1's frozen code "
        f"{w('ksy1.word.frozen')} and frozen random-point word {w('ksy1.word.T2frozen.canonical')}, its other words read under recorded "
        f"departures; HFG1 {w('hfg1.word.canonical')} / {w('hfg1.word.alt')}; {w('hfg1.recommendation')}. No registered word and no gate "
        "count changes. kappa = 1/2 and 5.41 FITTED; the canonical and alt footings are never pooled; rule 6 and P9 stay ADOPTED; "
        "cold dark energy is a gravitating field component, never a particle; this note adopts nothing.</b></p>"
        "<p>B21 (Brouwer et al. 2021, A&amp;A 650, A113) measured the excess surface density around KiDS bright galaxies chosen "
        "as isolated with photometric redshifts, and limit their own use of it to small radii (arXiv version, Appendix A). "
        "This note measures how the signal beyond that, at 0.5-1.1 Mpc, depends on the lens selection, against one fixed "
        f"reference model, which on the record's rebuild of B21's sample ({i('iso1.n_iso')} lenses) lies below the data by "
        f"{v('ksy1.canonical.W10.g1m')} / {v('ksy1.alt.W10.g1m')} dex. (i) DESI DR1 (leads only): {i('ksi1.n.C_vetoed')} of {i('ksi1.n.C')} "
        f"matched centrals ({n('d.pct_vetoed', 0)} %) have a neighbour in a spectroscopic cylinder about {n('ksi1.d10.x_b21', 1)} times the "
        f"volume of B21's sphere; matched satellites carry {n('ksi1.bite.ratio', 2)} +- {n('ksi1.bite.sigma', 2)} times the matched sample's "
        "0.5-1.1 Mpc signal, yet the matched sample shows no excess. (ii) Widening the photometric window lowers the excess to "
        f"{v('ksy1.canonical.f30.g1m')} / {v('ksy1.alt.f30.g1m')} dex; a separate host-free selection (no more massive galaxy in "
        f"projection) reads {v('ksy1.canonical.HF.g1m')} / {v('ksy1.alt.HF.g1m')} dex, a fall of which {v('hfg1.canonical.split.data')} dex is "
        f"the data and {v('hfg1.canonical.split.model')} dex the model. (iii) Sky, brightness and redshift splits: {w('ksi2.word.SKY.canonical')}. "
        "(iv) Around host-free lenses, with the measurement's own errors, the reference model still fails, and the reading does "
        "not move as the projection depth deepens. Three readings stay open: leaked satellites and hosted lenses; a model that "
        "under-predicts hosted lenses; a selection on projected environment that lowers the outer signal in any gravity model. "
        "References come from a PROVISIONAL look-up and must be checked before publication.</p>"
        "<p>Files: the note (PDF) and an archive of the analysis files read (files quoting the owner's chat words are cited by "
        "path and commit, not archived), the kit and a Lean 4 certificate of the stated arithmetic (its every-theorem-negated "
        "mutant fails on every theorem), with sha256 of every file.</p><p>kappa = 1/2 and 5.41 FITTED. Footings never pooled. "
        "Rule 6 and P9 stay ADOPTED. Adopts nothing.</p>")
META = {"metadata": {"upload_type": "publication", "publication_type": "workingpaper", "language": "eng", "title": title,
                     "version": "1.0", "creators": fb["creators"], "description": desc,
                     "keywords": ["weak lensing", "galaxy-galaxy lensing", "KiDS", "DESI", "isolation criteria",
                                  "satellite contamination", "systematics", "modified gravity"],
                     "license": fb["license"],
                     "related_identifiers": [{"identifier": F["text"]["fbl1.doi"], "relation": "references",
                                              "resource_type": "publication-workingpaper"}]},
        "built_from": {"creators_license": FBL1_META, "lane": os.path.relpath(HERE, ROOT),
                       "record": "NEW standalone record (not a new version of FBL1 or any other record)",
                       "status": "DRAFT, NOT PUBLISHED"}}
json.dump(META, open(os.path.join(HERE, "KIL1.zenodo.json"), "w"), indent=1, ensure_ascii=False)

# ------------------------------------------------------------------ facts file (sources, derived, printed needles)
F["derived"] = D
F["references"] = REF_USED
F["printed"] = NEED[:NEED_META_START]
F["printed_meta"] = NEED[NEED_META_START:]
json.dump(F, open(os.path.join(HERE, "KIL1_facts.json"), "w"), indent=1, sort_keys=True, ensure_ascii=False)
P(f"facts: {len(V)} values, {len(F['words'])} words, {len(F['text'])} texts, {len(D)} derived, {len(F['sources'])} source files (sha256 recorded); "
  f"{len(F['printed'])} needles printed in the note")

# ------------------------------------------------------------------ archive
LANES = [S.KSI1, S.KSY1, S.KSI2, S.HFG1]
EXTRA = []
for d in LANES:
    for fn in ("FROZEN_CRITERIA.md", "RESULT.md", "DEPARTURES.md"):
        rel = d + fn
        if tracked(rel): EXTRA.append(rel)
KITF = ("FROZEN_CRITERIA.md", "KIL1_sources.py", "KIL1_note_body.tex", "KIL1_build.py", "KIL1.lean", "KIL1_MUTATE.lean",
        "KIL1_facts.json", "KIL1.zenodo.json", "DEPARTURES.md", "README.md", "REVIEW_RESPONSE.md", "REVIEW_INDEPENDENT.md",
        "KIL1_count_overlap.py", "KIL1_count_overlap.json", "KIL1_audit.py", "KIL1_publish.py", "KIL1_publish_refusal_test.py")
KIT = [os.path.relpath(os.path.join(HERE, f), ROOT) for f in KITF if os.path.isfile(os.path.join(HERE, f))]
CAND = sorted(set(F["sources"]) | set(EXTRA) | set(KIT))
# Files that quote the owner's chat words are cited by path and commit, not archived (review 22; a default the owner can reverse).
OWNER_PAT = re.compile(r"(?:owner typed|owner's typed words in its chat:|relaying the owner's)\s*\"([^\"]{2,120})\"")
PHRASES = set()
for rel in CAND:
    PHRASES |= set(OWNER_PAT.findall(" ".join(open(os.path.join(ROOT, rel), encoding="utf-8", errors="replace").read().split())))
def quotes_owner(rel):
    txt = " ".join(open(os.path.join(ROOT, rel), encoding="utf-8", errors="replace").read().split())
    return any(ph in txt for ph in PHRASES)
CITED = {rel: subprocess.run(["git", "-C", ROOT, "log", "-1", "--format=%h", "HEAD", "--", rel], capture_output=True, text=True).stdout.strip()
         for rel in CAND if quotes_owner(rel)}
ARCH = [rel for rel in CAND if rel not in CITED]
MANI = {}
with zipfile.ZipFile(os.path.join(HERE, ZIP), "w", zipfile.ZIP_DEFLATED) as z:
    for rel in ARCH:
        b = open(os.path.join(ROOT, rel), "rb").read()
        if b"/" b"Users/" in b: finish(f"BUILD: FAILED (home path in {rel})", 1)
        zi = zipfile.ZipInfo(f"KIL1/{rel}", date_time=(2026, 12, 4, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, b); MANI[rel] = hashlib.sha256(b).hexdigest()
    cited_txt = "Cited by repository path and commit, not archived (they quote the owner's chat words; the owner can reverse this):\n" + \
                "".join(f"{rel} @ {h}\n" for rel, h in sorted(CITED.items()))
    zi = zipfile.ZipInfo("KIL1/CITED_NOT_ARCHIVED.txt", date_time=(2026, 12, 4, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
    z.writestr(zi, cited_txt.encode()); MANI["CITED_NOT_ARCHIVED.txt"] = hashlib.sha256(cited_txt.encode()).hexdigest()
json.dump({"archived": MANI, "cited_not_archived": CITED}, open(os.path.join(HERE, "KIL1_archive_manifest.json"), "w"), indent=1, sort_keys=True)
P(f"archive: {len(MANI)} files in {ZIP}; {len(CITED)} files cited by path and commit, not archived: {', '.join(sorted(os.path.basename(os.path.dirname(r_)) + '/' + os.path.basename(r_) for r_ in CITED))}")

# ------------------------------------------------------------------ compile
rt, _ = run(SANDBOX + ["tectonic", "--only-cached", TEX], HERE, os.path.join(HERE, "KIL1_tex_build.txt"))
if rt != 0 or not os.path.isfile(os.path.join(HERE, PDF)): finish("BUILD: FAILED (tectonic; see KIL1_tex_build.txt)", 1)
import fitz
npages = len(fitz.open(os.path.join(HERE, PDF)))
P(f"PDF: {PDF} ({npages} pages), tectonic offline, exit 0")
rel = os.path.relpath(HERE, LEAN_DIR)
rl, tl = run(SANDBOX + ["lake", "env", "lean", f"{rel}/KIL1.lean"], LEAN_DIR, os.path.join(HERE, "compile.txt"))
rm, tm = run(SANDBOX + ["lake", "env", "lean", f"{rel}/KIL1_MUTATE.lean"], LEAN_DIR, os.path.join(HERE, "compile_MUTATE.txt"))
lines = open(os.path.join(HERE, "KIL1_MUTATE.lean")).read().splitlines()
starts = [k + 1 for k, l in enumerate(lines) if l.startswith("theorem ")] + [len(lines) + 1]
errl = {int(m.group(1)) for m in re.finditer(r"KIL1_MUTATE\.lean:(\d+):\d+: error", tm)}
nerr = sum(any(starts[j] <= q < starts[j + 1] for q in errl) for j in range(len(starts) - 1))
P(f"Lean: KIL1.lean exit {rl} (must be 0, no error, no sorry); mutant exit {rm}, theorems with an error {nerr} of {len(TH)} (must be all)")
if rl != 0 or "error" in tl or "sorry" in tl or rm == 0 or nerr < len(TH): finish("BUILD: FAILED (Lean)", 1)
if not 4 <= npages <= 6: finish(f"BUILD: FAILED (PDF has {npages} pages; the criteria ask for 4 to 5, 6 under D7)", 1)
for fn in (PDF, ZIP):
    P(f"md5 {fn} {hashlib.md5(open(os.path.join(HERE, fn), 'rb').read()).hexdigest()}")
finish("BUILD: FINAL", 0)
