#!/usr/bin/env python3
"""WBD1 deposit kit (DRAFT, NOT PUBLISHED), step 1: build.

Reads every number, lane word and short text through WBD1_sources.facts() (each file's blob at the public commit PIN,
which must equal the disk bytes; sha256 recorded), computes the derived arithmetic of FROZEN_CRITERIA.md section 3,
writes WBD1_facts.json (with every printed needle), fills the note (TeX -> PDF with tectonic, cached resources only,
network denied), writes the Lean certificate and its mutant (every theorem negated; must fail on every theorem) and
compiles both in a no-network sandbox with compile.txt / compile_MUTATE.txt tied to the sha256 of the file compiled,
writes the Zenodo metadata (creators and licence copied from KIL1's) and the archive (the three lanes' files read, the
prior-art file and the kit; context files and files that quote the owner's chat words are cited by path and public
commit, not archived) with a sha256 manifest. Ends "BUILD: FINAL" only if the PDF has at most 5 pages, the certificate
compiles and the mutant fails on every theorem. Nothing is deposited; Zenodo is never contacted; no token is read.

  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1_build.py

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib, importlib.util, json, math, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]; NICE = ["nice", "-n", "17"]
TEX = "WBD1_wide_binary_distance_2026.tex"; PDF = TEX.replace(".tex", ".pdf"); ZIP = "WBD1_archive_2026.zip"
FT = ("canonical", "alt")
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
def finish(last, code):
    P(last); open(os.path.join(HERE, "WBD1_build.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)
def run(cmd, cwd, out, tie=None):
    r = subprocess.run(NICE + cmd, cwd=cwd, capture_output=True, text=True)
    txt = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
    head = f"sha256 {os.path.basename(tie)} {hashlib.sha256(open(tie, 'rb').read()).hexdigest()}\n" if tie else ""
    open(out, "w").write(head + txt + f"exit {r.returncode}\n"); return r.returncode, txt

# ------------------------------------------------------------------ facts
spec = importlib.util.spec_from_file_location("wbd1src", os.path.join(HERE, "WBD1_sources.py"))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
F = S.facts(ROOT)
V = F["values"]
CHECKS_WORD = ("E1a", "E1b", "E2b", "E4", "E5", "E6", "Z1", "Z2", "Z3", "Z4", "Z5", "Z6", "Z7")
CHECKS_INFO = ("E2a", "E3", "E7", "ZS")
POOLS = ("wide", "close", "rise")


def derived(V, W):
    """The derived arithmetic of FROZEN_CRITERIA.md section 3 (the audit recomputes it with its own code)."""
    D = {}
    D1 = V["fa2.D1"]
    for k in CHECKS_WORD + CHECKS_INFO:
        D[f"chg.{k}"] = 100.0 * (V[f"fa2.{k}"] - D1) / D1
    D["q4pct"] = 100.0 * (V["fa2.Dapp"] - V["fa2.Dabs"]) / V["fa2.Dabs"]
    D["q4keep"] = 100.0 * V["fa2.Dapp"] / V["fa2.Dabs"]
    D["q4.U"], D["q4.V"] = 100.0 * V["fa2.q4.fracU"], 100.0 * V["fa2.q4.fracV"]
    D["z1shift"] = -V["pz.c1"] / 1000.0
    D["cross_ratio"] = V["fa2.cross"] / D["z1shift"]
    for k in ("d01", "d12", "d23", "d03", "C"):
        D[f"z.{k}"] = V[f"fa2.{k}"] / V[f"fa2.{k}_sig"]
        D[f"wz.{k}"] = D[f"z.{k}"] / max(1.0, V[f"fa2.widen.{k}"])
    D["Ccheck"] = V["fa2.d12"] - 0.4 * (V["fa2.d01"] + V["fa2.d23"])
    D["sp.diff"] = V["td1.sp.second"] - V["td1.sp.main"]
    D["sp.tol"] = V["td1.tol.a"] + V["td1.tol.b"] * abs(V["td1.sp.main"])
    D["f_pct"], D["sf_pct"] = 100.0 * V["td1.C.f"], 100.0 * V["td1.C.sf"]
    D["Fhi_pct"] = 100.0 * V["td1.F_hi.f"]
    for ab in ("NV", "NR", "DF"):
        D[f"abl.{ab}"] = 100.0 * (V["td1.C.Dm"] - V[f"td1.{ab}.Dm"]) / V["td1.C.Dm"]
    D["compfrac"] = V["td1.diag.8.pair"] / V["td1.diag.0.pair"]
    for pool in POOLS:
        for j in range(9):
            D[f"rz.{pool}.{j}"] = V[f"td1.res.{pool}.{j}"] / V[f"td1.res.{pool}.{j}_sig"]
    D["patBLc"], D["patBLa"] = 100.0 * V["td1.pow.BLc.PAT"], 100.0 * V["td1.pow.BLa.PAT"]
    D["faBL"] = 100.0 * max(V[f"td1.pow.{t}.{k}"] for t in ("BLc", "BLa") for k in ("FAC", "FAN"))
    forms = [(st, fm) for st in POOLS for fm in ("L1", "L2", "D", "D2")]
    D["q3.nforms"] = float(len(forms))
    D["q3.tp6_ns"] = float(sum(W[f"td1.q3.{st}.{fm}.w.{t}"] == "NOT SEPARABLE (no power)" for st, fm in forms for t in ("TP6c", "TP6a")))
    D["q3.close_ns"] = float(sum(W[f"td1.q3.close.{fm}.w.{t}"] == "NOT SEPARABLE (no power)" for fm in ("L1", "L2", "D", "D2") for t in ("TP6c", "TP6a", "BLc", "BLa")))
    wr = [(st, fm, t) for st, fm in forms if st != "close" for t in ("BLc", "BLa")]
    D["q3.bl_wr"] = float(len(wr))
    D["q3.bl_below"] = float(sum(W[f"td1.q3.{st}.{fm}.w.{t}"] == "BELOW IT" for st, fm, t in wr))
    return D


D = derived(V, F["words"])
if D["q3.tp6_ns"] != 2 * D["q3.nforms"] or D["q3.close_ns"] != 16:
    finish("BUILD: FAILED (the note states every TP6 and every close-pool word is NOT SEPARABLE; the facts disagree)", 1)
def G(k): return float(D[k[2:]]) if k.startswith("d.") else float(V[k])

# ------------------------------------------------------------------ formatting; every printed needle recorded
NEED = []
def _rec(expr, needle): NEED.append([expr, needle]); return needle
def v(k, nd=3): return _rec(f"v({k!r},{nd})", f"{G(k):+.{nd}f}")
def n(k, nd=3): return _rec(f"n({k!r},{nd})", f"{G(k):.{nd}f}")
def s(k): return _rec(f"s({k!r})", f"{G(k):+.1f}")
def a(k): return _rec(f"a({k!r})", f"{abs(G(k)):.1f}")
def i(k): return _rec(f"i({k!r})", f"{int(round(G(k))):,}")
def e(k, nd=2):
    m_, e_ = f"{G(k):.{nd}e}".split("e"); _rec(f"e({k!r},{nd})", m_); return f"{m_}\\times10^{{{int(e_)}}}"
def tex_plain(t):
    t = t.replace("\\", "\\textbackslash{}").replace("&", "\\&").replace("%", "\\%").replace("#", "\\#").replace("_", "\\_")
    t = t.replace("<=", "$\\le$").replace(">=", "$\\ge$").replace("+-", "$\\pm$")
    return re.sub(r"(?<![\\$])([<>|])", r"$\1$", t)
def t(k):
    raw = F["text"][k]
    if "$" in raw:                                   # already TeX (the DR4XA1 sentence)
        _rec(f"t({k!r})", None); return raw
    _rec(f"t({k!r})", None); return tex_plain(raw)
def r(k): _rec(f"r({k!r})", None); return F["text"][k]
def w(k): word = F["words"][k]; _rec(f"w({k!r})", word); return tex_plain(word).replace("$\\pm$", "+-")
def c(k): return "\\texttt{" + _rec(f"c({k!r})", F["commits"][k]) + "}"
RN = {ref[0]: str(j + 1) for j, ref in enumerate(F["refs"])}
def rn(eid): return _rec(f"rn({eid!r})", RN[eid])

# ------------------------------------------------------------------ Lean certificate: the arithmetic the note states
def L(k): return f"(/- fact {k} -/ ({float(V[k])!r} : ℝ))"
def PR(fmtname, k, nd=None):
    val = {"n": lambda: f"{G(k):.{nd}f}", "a": lambda: f"{abs(G(k)):.1f}", "s": lambda: f"{G(k):+.1f}", "v": lambda: f"{G(k):+.{nd}f}"}[fmtname]()
    return f"(/- printed {fmtname} {k} {nd} -/ ({val.lstrip('+')} : ℝ))"
def HALF(nd): return f"{0.5 * 10 ** -nd:.{nd + 1}f}"
TH = []
TH.append(("reproduced_within_dr4fa1_sigma", f"|{L('fa2.D1')} - {L('fa1.duv')}| ≤ {L('fa1.duv_sig')} ∧ {L('fa2.D1')} / {L('fa2.s1')} ≥ 2 ∧ |{L('fa2.D1')} / {L('fa2.s1')} - {PR('n', 'fa2.z1', 1)}| < 0.05"))
TH.append(("no_check_in_the_word_moves_a_third", " ∧ ".join(f"{L('fa2.D1')} - {L(f'fa2.{k}')} < {L('fa2.D1')} / 3" for k in CHECKS_WORD) + f" ∧ {L('fa2.Dabs')} - {L('fa2.Dapp')} < {L('fa2.Dabs')} / 3"))
TH.append(("check_changes_as_printed", " ∧ ".join(f"|({L(f'fa2.{k}')} - {L('fa2.D1')}) / {L('fa2.D1')} * 100 - {PR('v', f'd.chg.{k}', 0)}| < 0.5" for k in ("Z1", "Z4", "Z5", "Z6", "Z7", "ZS", "E1a", "E1b", "E2b", "E4", "E5", "E6", "E2a", "E3", "E7"))))
TH.append(("apparent_magnitude_fall_as_printed", f"|({L('fa2.Dapp')} - {L('fa2.Dabs')}) / {L('fa2.Dabs')} * 100 - {PR('v', 'd.q4pct', 0)}| < 0.5 ∧ |{L('fa2.Dapp')} / {L('fa2.Dabs')} * 100 - {PR('n', 'd.q4keep', 0)}| < 0.5 ∧ |{L('fa2.q4.fracU')} * 100 - {PR('n', 'd.q4.U', 0)}| < 0.5 ∧ |{L('fa2.q4.fracV')} * 100 - {PR('n', 'd.q4.V', 0)}| < 0.5"))
TH.append(("zero_crossing_over_z1_shift_as_printed", f"|-{L('pz.c1')} / 1000 - {PR('n', 'd.z1shift', 3)}| < 0.0005 ∧ |{L('fa2.cross')} / (-{L('pz.c1')} / 1000) - {PR('n', 'd.cross_ratio', 1)}| < 0.05"))
TH.append(("smooth_trend_rule", f"{L('fa2.d03')} / {L('fa2.d03_sig')} ≥ 2 ∧ {L('fa2.C')} / {L('fa2.C_sig')} < 2 ∧ 0 < {L('fa2.d01')} ∧ 0 < {L('fa2.d23')} ∧ |{L('fa2.C')} - ({L('fa2.d12')} - 0.4 * ({L('fa2.d01')} + {L('fa2.d23')}))| < 0.0001 ∧ {L('fa2.d03')} / ({L('fa2.d03_sig')} * {L('fa2.widen.d03')}) ≥ 2"))
TH.append(("slice_differences_z_as_printed", " ∧ ".join(f"|{L(f'fa2.{k}')} / {L(f'fa2.{k}_sig')} - {PR('n', f'd.z.{k}', 2)}| < 0.005" for k in ("d01", "d12", "d23", "d03", "C"))))
TH.append(("widened_z_as_printed", " ∧ ".join((f"|{L(f'fa2.{k}')} / ({L(f'fa2.{k}_sig')} * {L(f'fa2.widen.{k}')}) - {PR('n', f'd.wz.{k}', 2)}| < 0.005" if V[f"fa2.widen.{k}"] > 1 else f"{L(f'fa2.widen.{k}')} ≤ 1 ∧ |{L(f'fa2.{k}')} / {L(f'fa2.{k}_sig')} - {PR('n', f'd.wz.{k}', 2)}| < 0.005") for k in ("d01", "d12", "d23", "d03", "C"))))
TH.append(("acceleration_boost_makes_no_difference", f"|{L('fa2.eTP6.canonical')}| < 0.001 ∧ |{L('fa2.eTP6.alt')}| < 0.001"))
TH.append(("second_path_misses_tolerance", f"{L('td1.sp.second')} - {L('td1.sp.main')} > {L('td1.tol.a')} + {L('td1.tol.b')} * {L('td1.sp.main')} ∧ |{L('td1.sp.second')} - {L('td1.sp.main')} - {PR('n', 'd.sp.diff', 4)}| < 0.00005 ∧ |{L('td1.tol.a')} + {L('td1.tol.b')} * {L('td1.sp.main')} - {PR('n', 'd.sp.tol', 4)}| < 0.00005"))
TH.append(("model_fraction_as_printed", f"|{L('td1.C.Dm')} / {L('td1.data.duv')} - {L('td1.C.f')}| < 0.000001 ∧ |{L('td1.C.f')} * 100 - {PR('n', 'd.f_pct', 0)}| < 0.5 ∧ |{L('td1.C.f')} - {PR('n', 'td1.C.f', 2)}| < 0.005 ∧ {L('td1.data.duv')} = {L('fa2.D1')}"))
zlo, zhi = round(V["td1.C.z"], 2) - 0.005, round(V["td1.C.z"], 2) + 0.005
TH.append(("model_shortfall_z_as_printed", f"0 < {L('td1.data.duv')} - {L('td1.C.Dm')} ∧ ({zlo:.3f} : ℝ) ^ 2 * ({L('td1.data.duv_sig')} ^ 2 + {L('td1.C.sem')} ^ 2) < ({L('td1.data.duv')} - {L('td1.C.Dm')}) ^ 2 ∧ ({L('td1.data.duv')} - {L('td1.C.Dm')}) ^ 2 < ({zhi:.3f} : ℝ) ^ 2 * ({L('td1.data.duv_sig')} ^ 2 + {L('td1.C.sem')} ^ 2) ∧ |{L('td1.data.duv')} - {L('td1.C.Dm')} - {L('td1.res.duv')}| < 0.000001"))
TH.append(("fraction_x1p5_within_two_sigma", f"{L('td1.F_hi.z')} < 2 ∧ |{L('td1.F_hi.f')} * 100 - {PR('n', 'd.Fhi_pct', 0)}| < 0.5"))
TH.append(("ablation_shares_as_printed", " ∧ ".join(f"|({L('td1.C.Dm')} - {L(f'td1.{ab}.Dm')}) / {L('td1.C.Dm')} * 100 - {PR('n', f'd.abl.{ab}', 0)}| < 0.5" for ab in ("NV", "NR", "DF"))))
TH.append(("companion_fraction_ratio_as_printed", f"|{L('td1.diag.8.pair')} / {L('td1.diag.0.pair')} - {PR('n', 'd.compfrac', 1)}| < 0.05"))
TH.append(("residuals_are_data_minus_model", " ∧ ".join(f"|{L(f'td1.data.{p_}.{j}')} - {L(f'td1.mod.{p_}.{j}')} - {L(f'td1.res.{p_}.{j}')}| < 0.000001" for p_ in POOLS for j in range(9))))
TH.append(("wide_level_within_one_sigma_close_and_rise_not", f"|{L('td1.res.wide.all')}| < {L('td1.res.wide.all_sig')} ∧ {L('td1.res.close.all')} < -2 * {L('td1.res.close.all_sig')} ∧ {L('td1.res.rise.all')} > 2 * {L('td1.res.rise.all_sig')}"))
TH.append(("td1_wide_levels_reproduce_dr4fa2", " ∧ ".join(f"|{L(f'td1.data.wide.{j}')} - {L(f'fa2.lev9.{j}')}| < 0.000000000001" for j in range(9))))
TH.append(("slope_model_fraction", f"|{L('td1.slope.C')} / {L('td1.slope.data')} - {L('td1.slope.C_f')}| < 0.000001"))
for tp, ft in (("TP6c", "canonical"), ("TP6a", "alt")):
    TH.append((f"tp6_not_separable_{ft}", f"|{L(f'td1.q3.wide.L1.sep.{tp}')}| < 3 ∧ |{L(f'td1.pow.{tp}.sep')}| < 3 ∧ |{L(f'td1.q3.wide.L1.sep.{tp}')} - {PR('n', f'td1.q3.wide.L1.sep.{tp}', 2)}| < 0.005 ∧ |{L(f'td1.pow.{tp}.sep')} - {PR('n', f'td1.pow.{tp}.sep', 2)}| < 0.005"))
for tp, ft in (("BLc", "canonical"), ("BLa", "alt")):
    TH.append((f"bl_below_it_{ft}", f"{L(f'td1.q3.wide.L1.sep.{tp}')} ≥ 3 ∧ {L(f'td1.q3.wide.L1.zT.{tp}')} ≤ -2 ∧ |{L(f'td1.q3.wide.L1.zT.{tp}')} - {PR('s', f'td1.q3.wide.L1.zT.{tp}')}| < 0.05"))
for tc, tb, ft in (("TP6c", "BLc", "canonical"), ("TP6a", "BLa", "alt")):
    k = "td1.q3.wide.L1"
    TH.append((f"zero_distance_ordering_{ft}", f"{L(k + '.mu.N')} < {L(k + '.l')} ∧ {L(k + '.l')} < {L(k + '.mu.C')} ∧ {L(k + '.mu.C')} < {L(k + f'.mu.{tc}')} ∧ {L(k + f'.mu.{tc}')} < {L(k + f'.mu.{tb}')} ∧ |{L(k + f'.zT.{tc}')} - {PR('s', k + f'.zT.{tc}')}| < 0.05"))
TH.append(("zero_distance_z_as_printed", f"|{L('td1.q3.wide.L1.zN')} - {PR('n', 'td1.q3.wide.L1.zN', 1)}| < 0.05 ∧ |{L('td1.q3.wide.L1.zC')} - {PR('s', 'td1.q3.wide.L1.zC')}| < 0.05 ∧ 0 < {L('td1.q3.wide.L1.zN')} ∧ {L('td1.q3.wide.L1.zC')} < 0"))
TH.append(("bl_power_as_printed", f"|{L('td1.pow.BLc.PAT')} * 100 - {PR('n', 'd.patBLc', 0)}| < 0.5 ∧ |{L('td1.pow.BLa.PAT')} * 100 - {PR('n', 'd.patBLa', 0)}| < 0.5 ∧ {L('td1.pow.BLc.FAC')} = 0 ∧ {L('td1.pow.BLc.FAN')} = 0 ∧ {L('td1.pow.BLa.FAC')} = 0 ∧ {L('td1.pow.BLa.FAN')} = 0"))
TH.append(("sample_sizes_hold_their_pools", f"{L('n.wideU')} < {L('n.U')} ∧ {L('n.wideV')} < {L('n.V')} ∧ {L('fa2.cells_above')} ≤ {L('fa2.cells_all')} ∧ {L('fa2.cells_all')} = {L('fa2.ncell')}"))
HEADER = ("/-\nWBD1 (DRAFT, NOT PUBLISHED): Lean certificate for the arithmetic the WBD1 note states, and nothing else.\n"
          "Every number is a fact read from the source lanes' committed files by WBD1_build.py (marked /- fact ID -/) or a\n"
          "rounding the note prints (marked /- printed ... -/); WBD1_audit.py checks each against WBD1_facts.json.\n"
          "It certifies differences, ratios, percentages, sigma distances and threshold comparisons; nothing about the physics or code.\n"
          "kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.\n-/\nimport Mathlib\n\nnamespace WBD1\n\n")
def lean(mut):
    out = HEADER
    for nm, st in TH:
        out += f"theorem {nm} :\n    {('¬ (' + st + ')') if mut else st} := by norm_num [abs_lt, abs_le]\n\n"
    return out + "end WBD1\n"
open(os.path.join(HERE, "WBD1.lean"), "w").write(lean(False)); open(os.path.join(HERE, "WBD1_MUTATE.lean"), "w").write(lean(True))
P(f"Lean: {len(TH)} theorems; mutant negates every one")

# ------------------------------------------------------------------ references: only PRIOR_ART.md entries (D: one look-up)
def refs_tex():
    items = []
    for eid, st, fields, label in F["refs"]:
        if not (st.startswith("READ ON THE PAGE") or st == "PARTLY READ"): raise SystemExit(f"reference {eid} has status {st}")
        lab = {"READ ON THE PAGE": "read on the page", "READ ON THE PAGE (HTML partly)": "read on the page; full text partly read",
               "PARTLY READ": "partly read: fields seen only"}[st]
        _rec(f"ref({eid!r})", None)
        items.append(f"\\item {', '.join(tex_plain(f_) for f_ in fields)}. [{lab}]")
    return ("\\section*{References (one PROVISIONAL web look-up; titles not recorded; check each against its source)}\n"
            "\\begin{enumerate}\\setlength{\\itemsep}{0pt}\n" + "\n".join(items) + "\n\\end{enumerate}")
env = {"v": v, "n": n, "s": s, "a": a, "i": i, "e": e, "t": t, "r": r, "w": w, "c": c, "rn": rn, "NTH": len(TH)}
body = open(os.path.join(HERE, "WBD1_note_body.tex")).read()
env["REFS"] = refs_tex()
TEXT = re.sub(r"<<(.+?)>>", lambda m: str(eval(m.group(1), env)), body)
if "<<" in TEXT or ">>" in TEXT: finish("BUILD: FAILED (unfilled placeholder in the note)", 1)
open(os.path.join(HERE, TEX), "w").write(TEXT)

# ------------------------------------------------------------------ metadata (creators and licence copied from KIL1's)
NEED_META_START = len(NEED)
title = "Gaia DR4 Wide Binaries: the Velocity Excess over Newtonian Mock Skies Rises with Distance from the Sun at Fixed Acceleration"
desc = ("<p><b>AI-assisted research programme; not peer reviewed. Information only. POST HOC, not blind. Frozen words first: "
        f"DR4FA1 per-sample words {w('fa1.U.canonical')} (U) and {w('fa1.V.canonical')} / {w('fa1.V.alt')} (V, canonical / alt), U against V "
        f"{w('fa1.UV.canonical')}; DR4FA2 {w('fa2.Q1')}, {w('fa2.overall')}, {w('fa2.Q5')}; DR4TD1 companion model {w('td1.q1.word')}; "
        f"zero-distance limit: slight boost TP6 {w('td1.q3.wide.L1.w.TP6c')} (both footings), bare law {w('td1.q3.wide.L1.w.BLc')} (both footings). "
        "No registered label changes. kappa = 1/2 and 5.41 FITTED; the canonical and alt footings are never pooled; rule 6 and P9 stay "
        "ADOPTED; cold dark energy is a gravitating field component, never a particle; this note adopts nothing.</b></p>"
        "<p>Groups testing gravity with wide binaries expect contamination by hidden companions to grow with distance, several use "
        "nearby samples, and two papers compare two distance limits. This note measures, in Gaia DR4 wide binaries (2-30 kAU), the "
        "excess of the scaled relative velocity over conditioned Newtonian mock skies at matched Newtonian acceleration and matched "
        f"absolute magnitude of the fainter star. The 250-500 pc sample exceeds the &lt;250 pc sample by {v('fa2.D1', 4)} +- {n('fa2.s1', 4)}; "
        f"in nine distance slices the excess rises from {v('fa2.lev9.0')} +- {n('fa2.lev9.0_sig')} (0-100 pc) to {v('fa2.lev9.8')} +- "
        f"{n('fa2.lev9.8_sig')} (450-500 pc) without a step at 250 pc, and no check counted in the word moved the difference by a third. "
        "A provisional population of ordinary hidden companions with distance-dependent detection matches the wide-pair level slice "
        f"by slice but makes {n('d.f_pct', 0)} +- {n('d.sf_pct', 0)} % of the near-far difference and climbs in close pairs where the data do not "
        "(word NO WORD: the analysis's second code path missed its tolerance). A straight-line extrapolation of the wide-pair excess "
        f"to zero distance gives {v('td1.q3.wide.L1.l')} +- {n('td1.q3.wide.L1.s')}, between the Newtonian ({v('td1.q3.wide.L1.mu.N')}) and the "
        f"companions-only ({v('td1.q3.wide.L1.mu.C')}) values calibrated on mock skies, and below what the record's unscreened law would "
        f"leave ({v('td1.q3.wide.L1.mu.BLc')} canonical / {v('td1.q3.wide.L1.mu.BLa')} alt). Two readings are set out at equal strength. "
        "References come from one PROVISIONAL web look-up and must be checked before publication.</p>"
        "<p>Files: the note (PDF) and an archive of the analysis files read, the prior-art file and the kit, with a Lean 4 "
        "certificate of the stated arithmetic (its every-theorem-negated mutant fails on every theorem) and sha256 of every file; "
        "context files and files that quote the owner's chat words are cited by path and public commit, not archived.</p>"
        "<p>kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.</p>")
META = {"metadata": {"upload_type": "publication", "publication_type": "workingpaper", "language": "eng", "title": title,
                     "version": "1.0", "creators": json.loads(F["text"]["kil1.creators"]), "description": desc,
                     "keywords": ["wide binaries", "Gaia DR4", "hidden companions", "distance dependence", "selection effects",
                                  "modified gravity", "mock catalogues"],
                     "license": F["text"]["kil1.license"],
                     "related_identifiers": [{"identifier": F["text"]["doi.first1"], "relation": "references", "resource_type": "publication-workingpaper"},
                                             {"identifier": F["text"]["doi.xa1"], "relation": "references", "resource_type": "publication-workingpaper"}]},
        "built_from": {"creators_license": S.KIL1M, "lane": REL, "pin": F["pin"],
                       "record": "NEW standalone record (not a new version of DR4FIRST1, DR4XA1 or any other record)",
                       "status": "DRAFT, NOT PUBLISHED"}}
json.dump(META, open(os.path.join(HERE, "WBD1.zenodo.json"), "w"), indent=1, ensure_ascii=False)

# ------------------------------------------------------------------ facts file
F["derived"] = D
F["printed"] = NEED[:NEED_META_START]
F["printed_meta"] = NEED[NEED_META_START:]
json.dump(F, open(os.path.join(HERE, "WBD1_facts.json"), "w"), indent=1, sort_keys=True, ensure_ascii=False)
P(f"facts: {len(V)} values, {len(F['words'])} words, {len(F['text'])} texts, {len(D)} derived, {len(F['sources'])} source files "
  f"(sha256 of each blob at {F['pin']}, equal to the disk bytes); {len(F['printed'])} needles printed in the note")

# ------------------------------------------------------------------ archive
LANE_DIRS = (S.FA1, S.FA2, S.TD1)
ARCH_SRC = [rel for rel in F["sources"] if rel.startswith(LANE_DIRS) or rel == S.WBP]
CTX = [rel for rel in F["sources"] if rel not in ARCH_SRC]
OWNER_PAT = re.compile(r"(?:owner's words:?|owner:|owner typed|owner's typed words in its chat:|relaying the owner's)\s*(?:>\s*)?\"([^\"]{2,120})\"|\"([Yy]es[ ,][^\"]{0,80})\"")
def blob(rel): return subprocess.run(["git", "-C", ROOT, "show", f"{F['pin']}:{rel}"], capture_output=True).stdout
def quotes_owner(b): return bool(OWNER_PAT.search(" ".join(b.decode("utf-8", "replace").split())))
KITF = ("FROZEN_CRITERIA.md", "WBD1_sources.py", "WBD1_note_body.tex", "WBD1_build.py", "WBD1.lean", "WBD1_MUTATE.lean",
        "WBD1_facts.json", "WBD1.zenodo.json", "DEPARTURES.md", "README.md", "WBD1_audit.py", "WBD1_publish.py",
        "WBD1_publish_refusal_test.py", "compile.txt", "compile_MUTATE.txt")
def last_origin_commit(rel):
    return subprocess.run(["git", "-C", ROOT, "log", "-1", "--format=%h", "--abbrev=10", F["pin"], "--", rel], capture_output=True, text=True).stdout.strip()
CITED, ARCHB = {}, {}
for rel in ARCH_SRC:
    b = blob(rel)
    if quotes_owner(b): CITED[rel] = last_origin_commit(rel)
    else: ARCHB[rel] = b
for rel in CTX:
    CITED[rel] = last_origin_commit(rel)

# ------------------------------------------------------------------ compile (TeX, Lean) before the archive, so compile outputs are archived
rt, _ = run(SANDBOX + ["tectonic", "--only-cached", TEX], HERE, os.path.join(HERE, "WBD1_tex_build.txt"))
if rt != 0 or not os.path.isfile(os.path.join(HERE, PDF)): finish("BUILD: FAILED (tectonic; see WBD1_tex_build.txt)", 1)
import fitz
npages = len(fitz.open(os.path.join(HERE, PDF)))
P(f"PDF: {PDF} ({npages} pages), tectonic offline, exit 0")
rel = os.path.relpath(HERE, LEAN_DIR)
rl, tl = run(SANDBOX + ["lake", "env", "lean", f"{rel}/WBD1.lean"], LEAN_DIR, os.path.join(HERE, "compile.txt"), os.path.join(HERE, "WBD1.lean"))
rm, tm = run(SANDBOX + ["lake", "env", "lean", f"{rel}/WBD1_MUTATE.lean"], LEAN_DIR, os.path.join(HERE, "compile_MUTATE.txt"), os.path.join(HERE, "WBD1_MUTATE.lean"))
lines = open(os.path.join(HERE, "WBD1_MUTATE.lean")).read().splitlines()
starts = [k + 1 for k, l in enumerate(lines) if l.startswith("theorem ")] + [len(lines) + 1]
errl = {int(m.group(1)) for m in re.finditer(r"WBD1_MUTATE\.lean:(\d+):\d+: error", tm)}
nerr = sum(any(starts[j] <= q < starts[j + 1] for q in errl) for j in range(len(starts) - 1))
P(f"Lean: WBD1.lean exit {rl} (must be 0, no error, no sorry); mutant exit {rm}, theorems with an error {nerr} of {len(TH)} (must be all)")

MANI = {}
with zipfile.ZipFile(os.path.join(HERE, ZIP), "w", zipfile.ZIP_DEFLATED) as z:
    for rel_, b in sorted(ARCHB.items()):
        zi = zipfile.ZipInfo(f"WBD1/{rel_}", date_time=(2026, 12, 4, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, b); MANI[rel_] = hashlib.sha256(b).hexdigest()
    for fn in KITF:
        p_ = os.path.join(HERE, fn)
        if not os.path.isfile(p_): continue
        b = open(p_, "rb").read(); rel_ = f"{REL}/{fn}"
        zi = zipfile.ZipInfo(f"WBD1/{rel_}", date_time=(2026, 12, 4, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, b); MANI[rel_] = hashlib.sha256(b).hexdigest()
    cited_txt = ("Cited by repository path and public commit, not archived (context files, and any file that quotes the owner's chat "
                 "words; the owner can reverse this):\n" + "".join(f"{r_} @ {h}\n" for r_, h in sorted(CITED.items())))
    zi = zipfile.ZipInfo("WBD1/CITED_NOT_ARCHIVED.txt", date_time=(2026, 12, 4, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
    z.writestr(zi, cited_txt.encode()); MANI["CITED_NOT_ARCHIVED.txt"] = hashlib.sha256(cited_txt.encode()).hexdigest()
json.dump({"archived": MANI, "cited_not_archived": CITED, "kit_files": [f"{REL}/{fn}" for fn in KITF if os.path.isfile(os.path.join(HERE, fn))]},
          open(os.path.join(HERE, "WBD1_archive_manifest.json"), "w"), indent=1, sort_keys=True)
P(f"archive: {len(MANI)} files in {ZIP}; {len(CITED)} files cited by path and public commit, not archived")
for b in [open(os.path.join(HERE, fn), "rb").read() for fn in (TEX, "WBD1.zenodo.json", "WBD1_facts.json")]:
    if re.search(rb"/Use" rb"rs/|/ho" rb"me/[a-z]|C:\\\\Use" rb"rs|" + re.escape(os.path.basename(os.path.expanduser("~"))).encode(), b):
        finish("BUILD: FAILED (home path or username in an output)", 1)
if rl != 0 or "error" in tl or "sorry" in tl or rm == 0 or nerr < len(TH): finish("BUILD: FAILED (Lean)", 1)
if npages > 5: finish(f"BUILD: FAILED (PDF has {npages} pages; at most 5)", 1)
for fn in (PDF, ZIP):
    P(f"md5 {fn} {hashlib.md5(open(os.path.join(HERE, fn), 'rb').read()).hexdigest()}")
finish("BUILD: FINAL", 0)
