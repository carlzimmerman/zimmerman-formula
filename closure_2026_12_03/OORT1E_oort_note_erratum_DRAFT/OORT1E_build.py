#!/usr/bin/env python3
"""OORT1E deposit kit (DRAFT, NOT FILED), step 1: build.

Reads every number and lane word through OORT1E_sources.facts() (each file's bytes at the pinned commit, sha256
recorded), computes the derived arithmetic of FROZEN_CRITERIA.md section 3, fills the erratum (TeX -> PDF with tectonic,
cached resources only, network denied), writes the Lean certificate and its mutant (every theorem negated; must fail on
every theorem), the two metadata files (version 2 of the August record; a standalone record), OORT1E_facts.json (with
every printed needle), and the archive (the lanes' files read, at the pinned commit; their criteria, amendments, results
and departures; the kit), with a sha256 manifest. Files that quote the owner's chat words, and the record-wide files, are
cited by path and commit, not archived. Ends "BUILD: FINAL" only if the PDF has 3 to 4 pages, the certificate compiles
and the mutant fails on every theorem. Nothing is deposited; Zenodo is never contacted; no token is read.

  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_03/OORT1E_oort_note_erratum_DRAFT/OORT1E_build.py

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib, importlib.util, json, math, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]; NICE = ["nice", "-n", "17"]
TEX = "OORT1E_oort_erratum_2026.tex"; PDF = TEX.replace(".tex", ".pdf"); ZIP = "OORT1E_archive_2026.zip"
FT = ("canonical", "alt")
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
def finish(last, code):
    P(last); open(os.path.join(HERE, "OORT1E_build.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)
def run(cmd, cwd, out):
    r = subprocess.run(NICE + cmd, cwd=cwd, capture_output=True, text=True)
    txt = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
    open(out, "w").write(txt + f"exit {r.returncode}\n"); return r.returncode, txt
def git_bytes(rev, rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"{rev}:{rel}"], capture_output=True); return r.stdout if r.returncode == 0 else None

# ------------------------------------------------------------------ facts
spec = importlib.util.spec_from_file_location("oort1esrc", os.path.join(HERE, "OORT1E_sources.py"))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
F = S.facts(ROOT)
V = F["values"]


def derived(V):
    """The derived arithmetic of FROZEN_CRITERIA.md section 3 (the audit recomputes it with its own code)."""
    D = {}
    D["v1ratio"] = V["v1.Bpar"] / V["v1.Bperp"]
    D["v1pow"] = D["v1ratio"] ** (3.0 / 7.0)
    D["v1geff"] = V["v1.Bpar"] ** (1.0 / 7.0)
    for ft in FT:
        D[f"o1ratio.{ft}"] = V[f"o1.Bpar.{ft}"] / V[f"o1.Bperp.{ft}"]
        D[f"delta.{ft}"] = 1.0 - (V[f"o1.Bperp.{ft}"] / V[f"o1.Bpar.{ft}"]) ** 2
        D[f"fwd.{ft}.pct"] = 100.0 * V[f"fwd.U.{ft}.frac"]
        D[f"code.{ft}.dU"] = (V["code.V"] - V[f"code.U.{ft}"]) / V["code.sigma"]
        D[f"code.{ft}.dU_VB"] = (V["code.V"] - (V["code.ctrl.V"] + 2.0 * V["code.ctrl.sigma"]) - V[f"code.U.{ft}"]) / V["code.sigma"]
        D[f"o4.{ft}.dEb"] = ((V["o4.O"] - V["o4.E"]) / V["o4.E"] - V[f"o4.{ft}.Eb"]) / V["o4.sigma"]
        D[f"o4.{ft}.dU"] = (V["code.V"] - V[f"o4.{ft}.BT"] - V[f"code.U.{ft}"]) / V["code.sigma"]
    D["fwd.newton.pct"] = 100.0 * V["fwd.newton.frac"]
    D["code.dN"] = (V["code.V"] - V["code.VN"]) / V["code.sigma"]
    D["code.dfloor"] = (V["code.V"] - V["code.floor"]) / V["code.sigma"]
    D["code.B"] = V["code.ctrl.V"] + 2.0 * V["code.ctrl.sigma"]
    D["code.VmB"] = V["code.V"] - D["code.B"]
    D["code.Vtop"] = V["code.V"]
    D["o4.T2"] = (V["o4.O"] - V["o4.E"]) / V["o4.E"]
    D["o4.pct"] = -100.0 * D["o4.T2"]
    D["o4.pct_sig"] = 100.0 * V["o4.sigma"]
    D["o4.VmBT"] = V["code.V"] - V["o4.canonical.BT"]
    D["o4.dfloor"] = (D["o4.VmBT"] - V["code.floor"]) / V["code.sigma"]
    # D12 additions
    T = F["text"]
    D["floor_frac"] = 1.0 - V["o1.CMAX"]
    D["ring_pct"] = 100.0 * (1.0 - V["o1.ring_frac"])
    D["lc"] = (2.0 * float(T["o1.barrier"]) / float(T["o1.torque_a"].replace(",", ""))) ** 0.5
    for ft in FT:
        D[f"dJ.{ft}"] = math.pi * V[f"o1.delta.{ft}"]
        D[f"dJlc.{ft}"] = D[f"dJ.{ft}"] / D["lc"]
        D[f"qb.{ft}"] = V["o1.Q2.formB"] / V[f"o1.Q2.{ft}"]
        D[f"qb9.{ft}"] = 1e9 * D[f"qb.{ft}"]
    D["o3"] = V["code2.N"] - V["code.neither.N"]
    return D


D = derived(V)
def G(k): return float(D[k[2:]]) if k.startswith("d.") else float(V[k])

# ------------------------------------------------------------------ formatting; every printed needle recorded
NEED = []
def _rec(expr, needle): NEED.append([expr, needle]); return needle
def v(k, nd=3): return _rec(f"v({k!r},{nd})", f"{G(k):+.{nd}f}")
def n(k, nd=3): return _rec(f"n({k!r},{nd})", f"{G(k):.{nd}f}")
def i(k): return _rec(f"i({k!r})", f"{int(round(G(k))):,}")
UNI = (("ł", "{\\l}"), ("ó", "\\'{o}"), ("ń", "\\'{n}"), ("č", "\\v{c}"), ("ý", "\\'{y}"), ("á", "\\'{a}"), ("Ł", "{\\L}"))
def _tex_plain(t):
    t = t.replace("\\", "").replace("&", "\\&").replace("%", "\\%").replace("#", "\\#").replace("_", "\\_").replace("H₀", "H$_0$")
    t = t.replace(" x 1e-6", "$\\times10^{-6}$")
    t = re.sub(r"(-?\d+(?:\.\d+)?)e(-?\d+)", lambda m: f"${m.group(1)}\\times10^{{{int(m.group(2))}}}$", t)
    t = t.replace("–", "--")
    for a_, b_ in UNI: t = t.replace(a_, b_)
    return re.sub(r"(?<![\\$])([<>])", r"$\1$", t)
def e(k, nd=2):
    m_, e_ = f"{G(k):.{nd}e}".split("e"); _rec(f"e({k!r},{nd})", m_); return f"{m_}\\times10^{{{int(e_)}}}"
def t(k): _rec(f"t({k!r})", None); return _tex_plain(F["text"][k])
def R(k): _rec(f"R({k!r})", None); return _tex_plain(F["text"][k])
def u(k): _rec(f"u({k!r})", None); return F["text"][k]
def w(k): return _rec(f"w({k!r})", F["words"][k])
def c(k): return "\\texttt{" + _rec(f"c({k!r})", F["commits"][k]) + "}"

# ------------------------------------------------------------------ Lean certificate: the arithmetic the erratum states
def L(k): return f"(/- fact {k} -/ ({V[k]!r} : ℝ))"
def PR(k, nd):
    """A printed rounding as a Lean literal, tagged so the audit can recompute it."""
    return f"(/- printed {k} {nd} -/ ({G(k):.{nd}f} : ℝ))"
def PRs(k, nd):
    val = f"{G(k):+.{nd}f}"
    return f"(/- printed {k} {nd} -/ ({val.lstrip('+')} : ℝ))"
TH = []
r_v1 = f"({L('v1.Bpar')} / {L('v1.Bperp')})"
TH.append(("v1_ratio_as_printed", f"|{r_v1} - {PR('d.v1ratio', 3)}| < 0.0005 ∧ {PR('d.v1ratio', 3)} = {L('v1.ratio')}"))
TH.append(("reproduced_ratio_rounds_the_same_canonical", f"|{L('o1.Bpar.canonical')} / {L('o1.Bperp.canonical')} - {L('v1.ratio')}| < 0.0005"))
TH.append(("v1_spike_power_three_sevenths_by_bounds", f"({PR('d.v1pow', 3)} - 0.0005) ^ 7 < {r_v1} ^ 3 ∧ {r_v1} ^ 3 < ({PR('d.v1pow', 3)} + 0.0005) ^ 7"))
TH.append(("v1_geff_seventh_root_by_bounds", f"({PR('d.v1geff', 3)} - 0.0005) ^ 7 < {L('v1.Bpar')} ∧ {L('v1.Bpar')} < ({PR('d.v1geff', 3)} + 0.0005) ^ 7 ∧ "
           f"(1 + ({L('v1.geff_pct')} - 0.5) / 100) ^ 7 < {L('v1.Bpar')} ∧ {L('v1.Bpar')} < (1 + ({L('v1.geff_pct')} + 0.5) / 100) ^ 7"))
for ft in FT:
    TH.append((f"delta_as_printed_{ft}", f"|1 - ({L(f'o1.Bperp.{ft}')} / {L(f'o1.Bpar.{ft}')}) ^ 2 - {L(f'o1.delta.{ft}')}| < 0.00005 ∧ {PR(f'd.delta.{ft}', 4)} = {L(f'o1.delta.{ft}')}"))
TH.append(("power_gates", " ∧ ".join([f"{L(f'{r}.{ft}.power')} < 0.5" for r in ("jpl", "a1", "code2") for ft in FT] + [f"0.5 ≤ {L(f'code.{ft}.power')}" for ft in FT])))
VV, SG = L("code.V"), L("code.sigma")
TH.append(("code_newton_and_floor_distances_as_printed", f"|({VV} - {L('code.VN')}) / {SG} - {PRs('d.code.dN', 2)}| < 0.005 ∧ |({VV} - {L('code.floor')}) / {SG} - {PRs('d.code.dfloor', 2)}| < 0.005 ∧ "
           f"|({VV} - {L('code.VN')}) / {SG} - {L('code.canonical.dN')}| < 0.0001"))
TH.append(("code_bound_and_interval", f"|{L('code.ctrl.V')} + 2 * {L('code.ctrl.sigma')} - {L('code.B')}| < 0.000001 ∧ |{L('code.ctrl.V')} + 2 * {L('code.ctrl.sigma')} - {PR('d.code.B', 4)}| < 0.00005 ∧ "
           f"|{VV} - ({L('code.ctrl.V')} + 2 * {L('code.ctrl.sigma')}) - {PRs('d.code.VmB', 4)}| < 0.00005 ∧ |{VV} - {PRs('d.code.Vtop', 4)}| < 0.00005 ∧ {VV} < {L('code.ctrl.V')}"))
for ft in FT:
    U = L(f"code.U.{ft}"); VB = f"({VV} - ({L('code.ctrl.V')} + 2 * {L('code.ctrl.sigma')}))"
    TH.append((f"code_unscreened_distance_as_printed_{ft}", f"|({VV} - {U}) / {SG} - {PRs(f'd.code.{ft}.dU', 2)}| < 0.005 ∧ |({VV} - {U}) / {SG} - {L(f'code.{ft}.dU')}| < 0.0001"))
    TH.append((f"code_interval_contains_unscreened_and_word_undecided_{ft}",
               f"{VB} < {U} ∧ {U} < {VV} ∧ 2 < ({VV} - {U}) / {SG} ∧ ({VB} - {U}) / {SG} < 3 ∧ -3 < ({VV} - {U}) / {SG} ∧ |({VB} - {U}) / {SG} - {L(f'code.{ft}.dU_VB')}| < 0.0001"))
T2 = f"(({L('o4.O')} - {L('o4.E')}) / {L('o4.E')})"
TH.append(("o4_deficit_as_printed", f"|{T2} - {L('o4.T2')}| < 0.000001 ∧ |{T2} - {PRs('d.o4.T2', 4)}| < 0.00005 ∧ |-{T2} * 100 - {PR('d.o4.pct', 0)}| < 0.5 ∧ |{L('o4.sigma')} * 100 - {PR('d.o4.pct_sig', 0)}| < 0.5"))
for ft in FT:
    TH.append((f"o4_word_deficit_as_large_as_maximal_cell_{ft}",
               f"{T2} ≤ {L(f'o4.{ft}.Eb')} - 3 * {L('o4.sigma')} ∧ {T2} < {L(f'o4.{ft}.Ea')} + 3 * {L('o4.sigma')} ∧ |({T2} - {L(f'o4.{ft}.Eb')}) / {L('o4.sigma')} - {PRs(f'd.o4.{ft}.dEb', 2)}| < 0.005 ∧ "
               f"|({T2} - {L(f'o4.{ft}.Ea')}) / {L('o4.sigma')} - {PRs(f'o4.{ft}.dEa', 2)}| < 0.005"))
    U = L(f"code.U.{ft}"); VT = f"({VV} - {L(f'o4.{ft}.BT')})"
    TH.append((f"o4_transfer_information_as_printed_{ft}",
               f"|{VT} - {PRs('d.o4.VmBT', 4)}| < 0.00005 ∧ |({VT} - {U}) / {SG} - {PRs(f'd.o4.{ft}.dU', 2)}| < 0.005 ∧ ({VT} - {U}) / {SG} ≤ 2 ∧ "
               f"|({VT} - {L('code.floor')}) / {SG} - {PRs('d.o4.dfloor', 2)}| < 0.005 ∧ |({VT} - {U}) / {SG} - {L(f'o4.{ft}.dU_VmBT')}| < 0.0001"))
TH.append(("forward_route_fractions_as_printed", f"|{L('fwd.U.canonical.frac')} * 100 - {PR('d.fwd.canonical.pct', 0)}| < 0.5 ∧ |{L('fwd.U.alt.frac')} * 100 - {PR('d.fwd.alt.pct', 0)}| < 0.5 ∧ {L('fwd.newton.frac')} = 0"))
TH.append(("a2_selection_raises_V_canonical_template", f"{L('a2.U.none')} < {L('a2.U.plane30')}"))
TH.append(("floor_is_sixty_percent_of_newton", f"1 - {L('o1.CMAX')} = {PR('d.floor_frac', 1)} ∧ |{L('code.floor')} - (1 - {L('o1.CMAX')}) * {L('code.VN')}| < 0.000000001"))
TH.append(("ring_deficit_as_printed", f"|(1 - {L('o1.ring_frac')}) * 100 - {PR('d.ring_pct', 0)}| < 0.5"))
LC2 = f"(2 * {float(F['text']['o1.barrier'])!r} / {float(F['text']['o1.torque_a'].replace(',', ''))!r})"
TH.append(("loss_cone_value_as_printed", f"({PR('d.lc', 3)} - 0.0005) ^ 2 < {LC2} ∧ {LC2} < ({PR('d.lc', 3)} + 0.0005) ^ 2"))
for ft in FT:
    dl = L(f"o1.delta.{ft}")
    TH.append((f"delta_J_over_circular_and_loss_cone_{ft}",
               f"|3.141592 * {dl} - {PR(f'd.dJ.{ft}', 2)}| < 0.005 ∧ |3.141593 * {dl} - {PR(f'd.dJ.{ft}', 2)}| < 0.005 ∧ "
               f"({PR(f'd.dJlc.{ft}', 0)} - 0.5) ^ 2 * {LC2} < (3.141592 * {dl}) ^ 2 ∧ (3.141593 * {dl}) ^ 2 < ({PR(f'd.dJlc.{ft}', 0)} + 0.5) ^ 2 * {LC2}"))
    TH.append((f"form_b_quadrupole_ratio_as_printed_{ft}", f"|{L('o1.Q2.formB')} / {L(f'o1.Q2.{ft}')} * 1000000000 - {PR(f'd.qb9.{ft}', 1)}| < 0.05"))
    TH.append((f"lane_routine_geography_as_printed_{ft}", f"|{L(f'lr.{ft}.r_eq')} / {L(f'lr.{ft}.r_M')} - {PR(f'lr.{ft}.r_eq_over_r_M', 2)}| < 0.005 ∧ |{L(f'lr.{ft}.r_eq_over_r_M')} - {L(f'lr.{ft}.r_eq')} / {L(f'lr.{ft}.r_M')}| < 0.000001"))
TH.append(("alt_zone_starts_later_than_canonical", f"{L('lr.canonical.r_eq_over_r_M')} < 0.885 ∧ 1 < {L('lr.alt.r_eq_over_r_M')} ∧ {L('lr.canonical.r_eq')} < {L('lr.alt.r_eq')}"))
TH.append(("jpl_overlap_at_least", f"{L('code2.N')} - {L('code.neither.N')} = {PR('d.o3', 0)} ∧ {PR('d.o3', 0)} ≤ {L('jpl.N')}"))
TH.append(("o3d_transfer_short_of_measured", f"{L('o3d.maxN')} < {VV} ∧ {L('o3d.maxO')} < {L('code.ctrl.V')} ∧ {L('o4.canonical.BT')} = {L('o4.alt.BT')}"))
TH.append(("samples_overlap_counts", f"{L('code.of87')} ≤ {L('a1.N')} ∧ {L('code.N')} - {L('code.of87')} = {L('code2.N')} ∧ {L('code.N')} + {L('code.ctrl.N')} ≤ {L('o4.n')}"))
HEADER = ("/-\nOORT1E (DRAFT, NOT FILED): Lean certificate for the arithmetic the Oort erratum states, and nothing else.\n"
          "Every number is a fact read from the lanes' committed files by OORT1E_build.py (marked /- fact ID -/) or a\n"
          "rounding the erratum prints (marked /- printed ... -/); OORT1E_audit.py checks each against OORT1E_facts.json.\n"
          "Powers are certified by rational bounds (a^7 < r^3 < b^7), never by floating point; pi by 3.141592 < pi < 3.141593.\n"
          "kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.\n-/\nimport Mathlib\n\nnamespace OORT1E\n\n")
def lean(mut):
    out = HEADER
    for nm, st in TH:
        out += f"theorem {nm} :\n    {('¬ (' + st + ')') if mut else st} := by norm_num [abs_lt, abs_le]\n\n"
    return out + "end OORT1E\n"
open(os.path.join(HERE, "OORT1E.lean"), "w").write(lean(False)); open(os.path.join(HERE, "OORT1E_MUTATE.lean"), "w").write(lean(True))
P(f"Lean: {len(TH)} theorems; mutant negates every one")

# ------------------------------------------------------------------ the erratum
body = open(os.path.join(HERE, "OORT1E_note_body.tex")).read()
REF_ORDER = ("A6", "A1", "A5", "A2", "A3", "B1", "C2", "C3", "C1", "C4", "C5", "D-MW", "D-ML")
TWO_PAGES = {int(x) for x in F["text"]["ref2.two_pages"].split(",")}     # REFCHECK.md kit 2: every printed field matched on a second page
DIFFERS = int(F["text"]["ref2.differs"])
REF_USED = []
def refs_tex():
    T_ = F["text"]; items = []
    for eid in REF_ORDER:
        st = T_.get(f"cite.{eid}.status", "")
        if eid == "A6":
            fields = [T_["cite.A6.name"], T_["ref.jpl.name"], T_["ref.jpl.url"], "data retrieved " + T_["fetch.jpl.date"]]
            body_ = ", ".join(_tex_plain(x) if "://" not in x else "\\url{" + x + "}" for x in fields) + " (web resource; partly checked: the site's general data citation)"
        elif eid == "A5":
            fields = [T_["cite.A5.name"], T_["cite.A5.url"]]
            body_ = _tex_plain(fields[0]) + ", \\url{" + fields[1] + "} (web resource; partly checked: no citation wording on its pages); fetched from " + _tex_plain(T_["ref.code.host"]) + "; described in [4] and updated in [5]"
        elif eid.startswith("D-"):
            k_ = {"D-MW": "mw", "D-ML": "ml"}[eid]
            fields = [T_[f"ref2.{k_}.author"], T_[f"ref2.{k_}.year"], T_[f"ref2.{k_}.title"], T_[f"ref2.{k_}.journal"], "doi:" + T_[f"ref2.{k_}.doi"]]
            body_ = f"{_tex_plain(fields[0])} ({fields[1]}). {_tex_plain(fields[2])}. {_tex_plain(fields[3])}, {_tex_plain(fields[4])} (bibliographic record only; content not read)"
            st = "REFCHECK SECTION D"
        elif st == "READ ON THE PAGE":
            fields = [T_[f"cite.{eid}.author"], T_[f"cite.{eid}.year"], T_[f"cite.{eid}.title"], T_[f"cite.{eid}.journal"], "doi:" + T_[f"cite.{eid}.doi"]] + (["arXiv:" + T_[f"cite.{eid}.arxiv"]] if T_[f"cite.{eid}.arxiv"] else [])
            body_ = f"{_tex_plain(fields[0])} ({fields[1]}). {_tex_plain(fields[2])}. {_tex_plain(fields[3])}, " + ", ".join(_tex_plain(x) for x in fields[4:])
        elif st == "PARTLY READ":
            fields = [T_[f"cite.{eid}.author"], T_[f"cite.{eid}.year"], T_[f"cite.{eid}.title"], "arXiv:" + T_[f"cite.{eid}.arxiv"]]
            body_ = f"{_tex_plain(fields[0])} ({fields[1]}). {_tex_plain(fields[2])}. {fields[3]} (preprint; no journal version seen)"
        else:
            raise SystemExit(f"reference {eid} has status {st}")
        num = len(items) + 1
        if not eid.startswith("D-"):
            body_ += "; read on two pages" if num in TWO_PAGES else "; read on one page"
        if num == DIFFERS: body_ += "; " + T_["ref2.differs_note"]
        REF_USED.append([eid, st, fields, num]); items.append(f"\\item {body_}.")
    return ("\\section*{References (PROVISIONAL web look-ups; check each against its source before filing)}\n\\begin{enumerate}\\setlength{\\itemsep}{0pt}\n"
            + "\n".join(items) + "\n\\end{enumerate}")
env = {"v": v, "n": n, "i": i, "e": e, "t": t, "R": R, "u": u, "w": w, "c": c, "NTH": len(TH)}
env["REFS"] = refs_tex()
TXT = re.sub(r"<<(.+?)>>", lambda m: str(eval(m.group(1), env)), body)
if "<<" in TXT or ">>" in TXT: finish("BUILD: FAILED (unfilled placeholder in the erratum)", 1)
open(os.path.join(HERE, TEX), "w").write(TXT)

# ------------------------------------------------------------------ metadata (creators and licence copied exactly from KIL1's)
NEED_META_START = len(NEED)
creators, lic = json.loads(F["text"]["kil1.creators"]), F["text"]["kil1.license"]          # standalone (and the PDF's author line)
creators_v1 = json.loads(F["text"]["v1.creators"])                                         # version 2: version 1's block unchanged (S10)
m1 = json.loads(git_bytes(S.PIN, S.NOTE_META))["metadata"]
T_ = F["text"]
ERR_TITLE = "Erratum to \"" + T_["v1.title"] + "\""
summary = (f"<p><b>Erratum (version 2 adds it; the version 1 files are unchanged).</b> AI-assisted research programme; not peer reviewed. "
           f"Information only; not blind. Frozen words first, per footing (canonical / alt): JPL proxy sample {w('jpl.word.canonical')} / {w('jpl.word.alt')}; "
           f"J/MNRAS/472/4634 {w('a1.word.canonical')} / {w('a1.word.alt')}; CODE v3.4.0 {w('code.word.canonical')} / {w('code.word.alt')}; "
           f"first-observation run {w('o4.word.canonical')} / {w('o4.word.alt')}. No detection was claimed in version 1 and none is claimed here. "
           "kappa = 1/2 and 5.41 FITTED; the canonical and alt footings are never pooled; rule 6 and P9 stay ADOPTED; the erratum adopts nothing.</p>"
           f"<p>Withdrawn: (W1) the {n('v1.spike_pct', 0)} % and {n('v1.rate_pct', 0)} % directional modulation of version 1 (the derivation it owed shows that "
           "the anisotropic part of the Sun's own potential torques comets about thirty times harder than the Galactic tide on the canonical footing, so the unscreened law would "
           "erase the Galactic-latitude pattern of new-comet aphelia rather than modulate it; the record's adopted form B is screened at these distances and "
           f"predicts the Newtonian pattern); (W2) the near-cancellation of a uniform boost; (W3) the {n('v1.floor_pct', 1)} % / {n('v1.ceil_pct', 1)} % table and the correlated pair as the framework's signature. "
           f"Corrected in scope (W4): version 1's alt-footing zone figures were canonical values carried over; the KIC 8462852 margin ({T_['v1.orders']} orders against the {T_['v1.signal']} signal) is withdrawn with W1, the slack product stands as arithmetic. "
           "Answered: the owed power analysis. Three catalogues were examined under criteria frozen first; two lack the power to decide and the third reads "
           f"{w('code.word.canonical')} on both footings, because its control of old comets reads higher than the new comets and a discovery deficit near the "
           "Galactic plane, which amendment A2 assumes is the selection at work, raises the statistic. A fourth run measured that selection (a deficit of comets first observed near the plane); its effect "
           "on the statistic is a model and changes no word. The comet test does not decide. No lane tested the predicted shift of original 1/a against the catalogues. "
           "Prior work (Pauco and Klacka 2016 and 2017; Vokrouhlicky, Nesvorny and Tremaine 2024; Milgrom 2009; Iorio 2010) is credited in the erratum. "
           f"Updated: the quoted measured kappa ({n('v1.kappa', 3)} +- {n('v1.kappa_sig', 3)}) is superseded; the H0-consistent value is {n('k.h0', 2)} +- {n('k.h0_sig', 2)} "
           f"and the record's current combined value {n('k.comb', 3)} +- {n('k.comb_sig', 3)}; kappa = 1/2 remains fitted, not derived.</p>")
v1desc = m1["description"]
for a_, b_ in (("the surviving signal is directional: ~7% modulation of the spike position and ~17% of the injection rate with aphelion direction.",
                "the surviving signal is directional: ~7% modulation of the spike position and ~17% of the injection rate with aphelion direction. [WITHDRAWN by the erratum, W1 and W2.]"),
               ("priced arrow by arrow.", "priced arrow by arrow. [The margin and the ~0.17 signal are WITHDRAWN by the erratum, W4; the slack product stands as arithmetic.]"),
               ("the correlated pair is the framework-specific signature.", "the correlated pair is the framework-specific signature. [WITHDRAWN by the erratum, W3.]"),
               ("an Oort cloud is Newtonian inside ~r_M and anisotropic quasi-Newtonian beyond,", "an Oort cloud is Newtonian inside ~r_M and anisotropic quasi-Newtonian beyond [canonical footing; erratum W4],")):
    if v1desc.count(a_) != 1: finish(f"BUILD: FAILED (version 1 description sentence not found once: {a_[:40]})", 1)
    v1desc = v1desc.replace(a_, b_)
notes_v1 = m1["notes"]
_old = "The tide-scaling exponents are leading-order and stated, not derived."
if notes_v1.count(_old) != 1: finish("BUILD: FAILED (version 1 notes sentence not found)", 1)
notes_v2 = notes_v1.replace(_old, "(Version 1 said the tide-scaling exponents were leading-order and stated, not derived; the erratum's W1 supersedes that scaling.)")
ARCH_DESC = ("an archive of the analysis files it reads, except amendments A1-A3 of lane OORT1, OORT1's fetch log and OORT4's criteria and result, which quote "
             "the author's private instructions and are public in the record's repository at the commits the erratum names; with the kit that builds and audits it "
             "and a Lean 4 certificate of its arithmetic (its every-theorem-negated mutant fails on every theorem)")
v2desc = (summary + "<p>Files added in version 2: the erratum (PDF) and " + ARCH_DESC + ".</p>"
          "<p>Version 1 description, kept as deposited, with the erratum's withdrawals marked in square brackets:</p><p>" + v1desc + "</p>"
          "<p>kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.</p>")
META_V2 = {"metadata": {"upload_type": m1["upload_type"], "publication_type": m1["publication_type"], "title": T_["v1.title"],
                        "version": "v2 (erratum added)", "language": m1["language"], "creators": creators_v1, "description": v2desc,
                        "keywords": m1["keywords"] + ["erratum"], "license": lic,
                        "notes": notes_v2 + " Version 2 adds an erratum (OORT1E); the version 1 files are unchanged."},
           "built_from": {"creators": S.NOTE_META + " (version 1's block, unchanged)", "license": "closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1.zenodo.json",
                          "version_1_metadata": S.NOTE_META, "lane": REL,
                          "record": f"NEW VERSION (version 2) of deposition {int(V['v1.depid'])}, concept {T_['v1.conceptdoi']}; the version 1 files are kept unchanged",
                          "status": "DRAFT, NOT FILED"}}
sadesc = (summary.replace("<b>Erratum (version 2 adds it; the version 1 files are unchanged).</b>", f"<b>Erratum to version {T_['v1.version']} of doi:{T_['v1.doi']}.</b>")
          + "<p>Files: the erratum (PDF) and " + ARCH_DESC + ".</p><p>kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 "
          "stay ADOPTED. Adopts nothing.</p>")
META_SA = {"metadata": {"upload_type": "publication", "publication_type": "workingpaper", "title": ERR_TITLE, "version": "1.0",
                        "language": "eng", "creators": creators, "description": sadesc,
                        "keywords": ["erratum", "Oort cloud", "long-period comets", "external field effect", "modified gravity"],
                        "license": lic,
                        "related_identifiers": [{"identifier": T_["v1.doi"], "relation": "isSupplementTo", "resource_type": "publication-preprint"},
                                                {"identifier": T_["v1.conceptdoi"], "relation": "references", "resource_type": "publication-preprint"}]},
           "built_from": {"creators_license": "closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1.zenodo.json", "lane": REL,
                          "record": f"NEW standalone record, not a new version; related to {T_['v1.doi']}", "status": "DRAFT, NOT FILED"}}
json.dump(META_V2, open(os.path.join(HERE, "OORT1E.zenodo_v2.json"), "w"), indent=1, ensure_ascii=False)
json.dump(META_SA, open(os.path.join(HERE, "OORT1E.zenodo_standalone.json"), "w"), indent=1, ensure_ascii=False)

# ------------------------------------------------------------------ the version-2 plan (what version 2 would contain)
PLAN = {"inherited_from_version_1": F["v1files"], "added": [PDF, ZIP], "deleted": [],
        "version_1": {"deposition_id": int(V["v1.depid"]), "doi": T_["v1.doi"], "conceptdoi": T_["v1.conceptdoi"]},
        "local_copies_of_version_1_files": {"OORT_CLOUD_EFE_INSTRUMENT.pdf": "opus_48_extended_research/papers/pdf/OORT_CLOUD_EFE_INSTRUMENT.pdf",
                                            "OORT_CLOUD_EFE_INSTRUMENT.md": S.NOTE,
                                            "tabby_exo_oort_a0_2026.py": "real_research/tabby_exo_oort_a0_2026.py",
                                            "stage61_drain_reading_fork_2026.py": "nbody_2026/stage61_drain_reading_fork_2026.py"}}
for f_ in PLAN["inherited_from_version_1"]:
    lp = os.path.join(ROOT, PLAN["local_copies_of_version_1_files"][f_["name"]])
    b = open(lp, "rb").read()
    if hashlib.md5(b).hexdigest() != f_["md5"] or len(b) != f_["size"]: finish(f"BUILD: FAILED (local copy of {f_['name']} differs from the version 1 record)", 1)
if {PDF, ZIP} & {f_["name"] for f_ in F["v1files"]}: finish("BUILD: FAILED (a new file name collides with a version 1 file)", 1)
json.dump(PLAN, open(os.path.join(HERE, "OORT1E_version2_plan.json"), "w"), indent=1)
P(f"version-2 plan: {len(F['v1files'])} version 1 files inherited unchanged (local copies equal by md5 and size), {len(PLAN['added'])} added, none deleted")

# ------------------------------------------------------------------ facts file (sources, derived, printed needles)
F["derived"] = D
F["printed"] = NEED[:NEED_META_START]
F["printed_meta"] = NEED[NEED_META_START:]
F["references"] = REF_USED
json.dump(F, open(os.path.join(HERE, "OORT1E_facts.json"), "w"), indent=1, sort_keys=True, ensure_ascii=False)
P(f"facts: {len(V)} values, {len(F['words'])} words, {len(F['text'])} texts, {len(D)} derived, {len(F['sources'])} source files (sha256 at {S.PIN}); "
  f"{len(F['printed'])} needles printed in the erratum")

# ------------------------------------------------------------------ archive
LANE_DOCS = [S.O1 + f for f in ("FROZEN_CRITERIA.md", "RESULT.md", "DEPARTURES.md", "AMENDMENT_A1_ORIGINAL_ORBITS.md", "AMENDMENT_A2_CODE_CATALOGUE.md",
                                "AMENDMENT_A3_TEXT_EXPORT_ONLY.md", "FETCH_LOG.md", "oort1_data_code.out", "oort1_data_orig.out", "oort1_data.out")] + \
            [S.O3D + f for f in ("FROZEN_CRITERIA.md", "RESULT.md", "DEPARTURES.md")] + [S.O4 + f for f in ("FROZEN_CRITERIA.md", "RESULT.md", "oort4_result.out")] + \
            [REL + "/ERRATUM_DRAFT.md"]
LANE_DOCS = [x for x in LANE_DOCS if x != REL + "/ERRATUM_DRAFT.md"]   # a kit file: read from disk, cited at its origin commit
KITF = ("FROZEN_CRITERIA.md", "OORT1E_sources.py", "OORT1E_note_body.tex", "OORT1E_build.py", "OORT1E.lean", "OORT1E_MUTATE.lean", "OORT1E_facts.json",
        "OORT1E.zenodo_v2.json", "OORT1E.zenodo_standalone.json", "OORT1E_version2_plan.json", "DEPARTURES.md", "README.md", "OORT1E_audit.py",
        "OORT1E_publish.py", "OORT1E_publish_refusal_test.py", "OORT1E_lane_routine_values.py", "OORT1E_lane_routine_values.json",
        "OORT1E_lane_routine_values.out", "REVIEW_INDEPENDENT.md", "REVIEW_RESPONSE.md", "ERRATUM_DRAFT.md")
KIT = [f"{REL}/{f}" for f in KITF]
LANE = sorted((set(F["sources"]) | set(LANE_DOCS)) - set(KIT))
V1_FILES_LOCAL = (S.NOTE,)                       # a version 1 file (holds the repository URL with a username); cited, already in version 1
def lane_bytes(rel): return git_bytes(S.FILE_PIN.get(rel, S.PIN), rel)
OWNER_PAT = re.compile(r"(?:owner's words:?|owner:|owner typed|owner's typed words in its chat:)\s*(?:>\s*)?\"([^\"]{2,120})\"|\"([Yy]es[ ,][^\"]{0,80})\"")
def flat(b): return " ".join(b.decode("utf-8", errors="replace").split())
CAND = {rel: (lane_bytes(rel) if rel in LANE else open(os.path.join(ROOT, rel), "rb").read()) for rel in LANE + KIT}
missing = [rel for rel, b in CAND.items() if b is None]
if missing: finish(f"BUILD: FAILED (not at the pinned commit: {missing})", 1)
PHRASES = {a or b for rel, by in CAND.items() for a, b in OWNER_PAT.findall(flat(by))}
CITED, WHY = {}, {}
for rel, by in CAND.items():
    why = ("record-wide file or another kit's file" if rel in S.RECORD_WIDE or rel == S.KIL1_META else
           "a version 1 file of the record" if rel in V1_FILES_LOCAL else
           "quotes the author's private instructions" if any(ph in flat(by) for ph in PHRASES) else None)
    if why:
        h = subprocess.run(["git", "-C", ROOT, "log", "-1", "--format=%h", S.PIN, "--", rel], capture_output=True, text=True).stdout.strip()
        if not h or git_bytes(h, rel) != by: finish(f"BUILD: FAILED (cited file {rel} is not on origin/main as read)", 1)
        CITED[rel], WHY[rel] = h, why
ARCH = sorted(rel for rel in CAND if rel not in CITED)
if any(rel.startswith("_external_data/") for rel in ARCH): finish("BUILD: FAILED (an external data file would be archived)", 1)
MANI = {}
with zipfile.ZipFile(os.path.join(HERE, ZIP), "w", zipfile.ZIP_DEFLATED) as z:
    for rel in ARCH:
        b = CAND[rel]
        if any(x in b for x in (b"/" b"Users/", b"/" b"home/", b"C:" b"\\Users", b"carl" b"zimmerman")): finish(f"BUILD: FAILED (home path or username in {rel})", 1)
        zi = zipfile.ZipInfo(f"OORT1E/{rel}", date_time=(2026, 12, 4, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, b); MANI[rel] = hashlib.sha256(b).hexdigest()
    cited_txt = ("Cited by repository path and public commit (origin/main), not archived:\n" +
                 "".join(f"{rel} @ {h} ({WHY[rel]})\n" for rel, h in sorted(CITED.items())))
    zi = zipfile.ZipInfo("OORT1E/CITED_NOT_ARCHIVED.txt", date_time=(2026, 12, 4, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
    z.writestr(zi, cited_txt.encode()); MANI["CITED_NOT_ARCHIVED.txt"] = hashlib.sha256(cited_txt.encode()).hexdigest()
json.dump({"archived": MANI, "lane_files_at": S.PIN, "kit_files": KIT, "cited_not_archived": CITED, "why_cited": WHY},
          open(os.path.join(HERE, "OORT1E_archive_manifest.json"), "w"), indent=1, sort_keys=True)
P(f"archive: {len(MANI)} files in {ZIP} (lane files as at {S.PIN}); {len(CITED)} cited by path and commit, not archived: "
  + ", ".join(sorted(os.path.basename(os.path.dirname(r_)) + '/' + os.path.basename(r_) for r_ in CITED)))

# ------------------------------------------------------------------ compile
rt, _ = run(SANDBOX + ["tectonic", "--only-cached", TEX], HERE, os.path.join(HERE, "OORT1E_tex_build.txt"))
if rt != 0 or not os.path.isfile(os.path.join(HERE, PDF)): finish("BUILD: FAILED (tectonic; see OORT1E_tex_build.txt)", 1)
import fitz
npages = len(fitz.open(os.path.join(HERE, PDF)))
P(f"PDF: {PDF} ({npages} pages), tectonic offline, exit 0")
rel = os.path.relpath(HERE, LEAN_DIR)
rl, tl = run(SANDBOX + ["lake", "env", "lean", f"{rel}/OORT1E.lean"], LEAN_DIR, os.path.join(HERE, "compile.txt"))
rm, tm = run(SANDBOX + ["lake", "env", "lean", f"{rel}/OORT1E_MUTATE.lean"], LEAN_DIR, os.path.join(HERE, "compile_MUTATE.txt"))
for fn_, ln_ in (("compile.txt", "OORT1E.lean"), ("compile_MUTATE.txt", "OORT1E_MUTATE.lean")):   # tie each output to the file compiled (S13)
    body_ = open(os.path.join(HERE, fn_)).read()
    open(os.path.join(HERE, fn_), "w").write(f"sha256 {ln_} {hashlib.sha256(open(os.path.join(HERE, ln_), 'rb').read()).hexdigest()}\n" + body_)
lines = open(os.path.join(HERE, "OORT1E_MUTATE.lean")).read().splitlines()
starts = [k + 1 for k, l in enumerate(lines) if l.startswith("theorem ")] + [len(lines) + 1]
errl = {int(m.group(1)) for m in re.finditer(r"OORT1E_MUTATE\.lean:(\d+):\d+: error", tm)}
nerr = sum(any(starts[j] <= q < starts[j + 1] for q in errl) for j in range(len(starts) - 1))
P(f"Lean: OORT1E.lean exit {rl} (must be 0, no error, no sorry); mutant exit {rm}, theorems with an error {nerr} of {len(TH)} (must be all)")
if rl != 0 or "error" in tl or "sorry" in tl or rm == 0 or nerr < len(TH): finish("BUILD: FAILED (Lean)", 1)
if not 3 <= npages <= 5: finish(f"BUILD: FAILED (PDF has {npages} pages; at most 5 under D12)", 1)
for fn in (PDF, ZIP):
    P(f"md5 {fn} {hashlib.md5(open(os.path.join(HERE, fn), 'rb').read()).hexdigest()}")
finish("BUILD: FINAL", 0)
