#!/usr/bin/env python3
"""DR4RES1 EARLY NOTE builder (owner decision 2026-12-02j): the registered primary fit of the Gaia DR4 wide binaries,
statistical error only, labels to follow. Version 1 of the results record; the full results follow as a new version.

  python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_build.py --early-note [--neighbours-manifest P]
  python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_build.py --early-note --rehearsal-dr3

Inputs, read-only (release folder dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/): pipeline_dr4_fitlines.out
(the frozen pipeline's fit line per footing and its [7(e)] lines), pipeline_dr4.log (pair count as printed; a deep-pair
count only if the pipeline prints one for the catalogue), wide_binaries_dr4.csv (rows and sha256), G3_chunk_sha256.txt,
G8_primary_build.json (cut flow; lines beginning "DP9:" skipped), the neighbours manifest (sha256, transport line).
amdt14_dr4.out and arm_c_dr4.out are NOT read (they carry rows and words).
Refuses unless the fit line of BOTH footings is present exactly once and parses.
--rehearsal-dr3: the DR3 dry-run files stand in, for FORMAT ONLY; every output goes to
early_note_REHEARSAL_DR3_NOT_A_RESULT/ and carries the watermark "FORMAT REHEARSAL ON DR3, NOT A RESULT, NOT FOR
DEPOSIT"; the publish script refuses that folder.
Outputs (early_note/): DR4RES1_early_note.tex / .pdf, DR4RES1_early.lean / _MUTATE.lean, compile_early.txt /
compile_early_MUTATE.txt, DR4RES1_early_facts.json, DR4RES1_early.zenodo.json, DR4RES1_early_manifest.json,
DR4RES1_early_build.out. No label, verdict word or interpretation; no number typed by hand.
--figures (decision 2026-12-02k): version 1.1, the same note plus four figures (DR4RES1_early_figures.py), into
early_note_v1_1/ (with --rehearsal-dr3: early_note_REHEARSAL_DR3_NOT_A_RESULT_v1_1/); early_note/ is not touched.
kappa = 1/2 FITTED; footings never pooled.
"""
import socket


def _no_network(*a, **k):
    raise RuntimeError("DR4RES1 early note: network disabled")


socket.socket = _no_network
socket.create_connection = _no_network
socket.getaddrinfo = _no_network

import argparse, datetime, hashlib, importlib.util, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
_spec = importlib.util.spec_from_file_location("dr4res1gen", os.path.join(HERE, "DR4RES1_generate.py"))
G = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(G)
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
SANDBOX = ["nice", "-n", "15", "sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]
REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
DRY = "dr4_push_2026_11_05/DP3_release_day/dry_run_dr3"
WATERMARK = "FORMAT REHEARSAL ON DR3, NOT A RESULT, NOT FOR DEPOSIT"
TITLE = "Gaia DR4 wide binaries: the registered primary fit (statistical error only; labels to follow)"
TEXN_V10 = "DR4RES1_early_note.tex"
TEXN_V11 = "DR4RES1_early_note_v1_1.tex"          # version 1.1 (decision 2026-12-02k): a new file name, so a new version of the record keeps both PDFs apart
VERSION_V10 = "1.0 (primary fit, labels to follow)"
VERSION_V11 = "1.1 (primary fit with figures, labels to follow)"
DECISION_V11 = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02k_DR4_NOTE_WITH_FIGURES.md"
FOOT_TAG = {"canonical": "canonical", "alt": "alt footing"}
LOG = []


def P(s):
    s = s.replace(ROOT + "/", "").replace(os.path.expanduser("~"), "<home>")
    LOG.append(s)
    print(s, flush=True)


def fit_pat(f):
    return r"^  catalog \[a0 " + re.escape(FOOT_TAG[f]) + r"\]\s+gamma_inf = (\S+) \+- (\S+)  \(chi2/bin=(\S+), bins=(\S+), kappa=(\S+)\)$"


E7_END = r"\n(?!    \[7\(e\)\])"
DIST = r"(?:Newton |canonical |top |alt |MI |gamma_hat - )(\d+\.\d+) = ([+-]\d+\.\d+)"
PRED = r"prediction (\d+\.\d+) \+- \S+ \(both footings\) = ([+-]\d+\.\d+)"


def block_of(text, f):
    m = list(re.finditer(fit_pat(f), text, re.M))
    if len(m) != 1:
        return None, len(m)
    rest = text[m[0].end():]
    e = re.search(E7_END, rest)
    return (rest[:e.start()] if e else rest), 1


def half_unit(s):
    s = s.lstrip("+-")
    d = len(s.split(".")[1]) if "." in s else 0
    return "0." + "0" * d + "5" if d else "0.5"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rehearsal-dr3", action="store_true")
    ap.add_argument("--neighbours-manifest", default=None)
    ap.add_argument("--figures", action="store_true", help="version 1.1 (decision 2026-12-02k): the same note with figures, into early_note_v1_1/")
    a = ap.parse_args()
    try:
        os.nice(15)
    except OSError:
        pass
    reh = a.rehearsal_dr3
    figs = a.figures
    out = os.path.join(HERE, ("early_note_REHEARSAL_DR3_NOT_A_RESULT" if reh else "early_note") + ("_v1_1" if figs else ""))
    TEXN = TEXN_V11 if figs else TEXN_V10
    os.makedirs(out, exist_ok=True)
    utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%MZ")
    if reh:
        src = dict(fit=DRY + "/pipeline_dr3_extract_builder_fitlines.out", log=DRY + "/pipeline_dr3_extract_builder.log",
                   csv=DRY + "/wb_dr3_extract_builder.csv", build=DRY + "/D2_build_extract_builder.json", chunks=REL + "/G3_chunk_sha256.txt",
                   nm=a.neighbours_manifest)
    else:
        nm = a.neighbours_manifest or REL + "/neighbours_manifest_dr4.json"
        src = dict(fit=REL + "/pipeline_dr4_fitlines.out", log=REL + "/pipeline_dr4.log", csv=REL + "/wide_binaries_dr4.csv",
                   build=REL + "/G8_primary_build.json", chunks=REL + "/G3_chunk_sha256.txt", nm=nm)
    P(f"DR4RES1 early note build {utc}" + (f"  [{WATERMARK}]" if reh else "") + ("  [version 1.1, with figures, decision 2026-12-02k]" if figs else "") + "; kappa = 1/2 FITTED; footings never pooled. Nothing is published.")
    for k in ("fit", "csv", "build", "chunks"):
        if not os.path.isfile(os.path.join(ROOT, src[k])):
            P(f"REFUSED: {src[k]} does not exist")
            print("EARLY NOTE BUILD: REFUSED"); return 3
    fit_text = open(os.path.join(ROOT, src["fit"]), encoding="utf-8").read()
    blocks = {}
    for f in ("canonical", "alt"):
        b, n = block_of(fit_text, f)
        if b is None:
            P(f"REFUSED: the {f} fit line occurs {n} times in {src['fit']} (exactly one is required)")
            print("EARLY NOTE BUILD: REFUSED"); return 3
        blocks[f] = b
    F = G.Facts(os.path.join(HERE, "ledger", "LEDGER_DR4RES1.json"), [])
    D = G.Doc(F)
    S, w = D.S, D.w
    VB = lambda fid: r"\vbline{%s}{%s}" % (fid, G.tex_escape(F.d[fid]["value"]))
    lean = []
    try:
        regs = [("rec11", "closure_2026_11_24/DR4REC1_v1_1_fallback_note/DR4REC1_v1_1.zenodo.json"),
                ("oc12", "closure_2026_11_28/LFL1_like_for_like_milky_way/DR4OC1_v1_2.zenodo.json"),
                ("oc11", "closure_2026_11_28/DR4LP1_last_predata_items/DR4OC1_v1_1.zenodo.json"),
                ("oc10", "closure_2026_11_25/DR4OC1_outcome_complete_paper/DR4OC1.zenodo.json")]
        for k, p in regs:
            F.js(f"reg.{k}.title", p, ["metadata", "title"], role="text")
            F.js(f"reg.{k}.version", p, ["deposited", "version"], role="text")
            F.js(f"reg.{k}.doi", p, ["deposited", "doi"], role="text")
        F.js("meta.author", regs[1][1], ["metadata", "creators", 0, "name"], role="text")
        F.js("meta.affil", regs[1][1], ["metadata", "creators", 0, "affiliation"], role="text")
        for f in ("canonical", "alt"):
            F.re(f"fit.{f}.line", src["fit"], fit_pat(f)[:-1].replace("^", "^(", 1) + ")$", group=1, role="text")
            for gi, nm_ in enumerate(("g", "s", "chi2", "bins", "kappa"), start=1):
                F.re(f"fit.{f}.{nm_}", src["fit"], fit_pat(f), group=gi, role="number")
            within = [[fit_pat(f), E7_END]]
            n7 = len(re.findall(r"^    \[7\(e\)\] .*$", blocks[f], re.M))
            for i in range(n7):
                F.re(f"e7.{f}.{i}", src["fit"], r"^    (\[7\(e\)\] .*)$", occ=i, within=within, role="verbatim")
            F.re(f"e7.{f}.rawg", src["fit"], r"raw gamma_hat = (\S+), sigma_fit = (\S+);", group=1, within=within, role="number")
            F.re(f"e7.{f}.raws", src["fit"], r"raw gamma_hat = (\S+), sigma_fit = (\S+);", group=2, within=within, role="number")
            nd = len(re.findall(DIST, blocks[f]))
            for k in range(nd):
                F.re(f"e7.{f}.ref{k}", src["fit"], DIST, group=1, occ=k, within=within, role="number")
                F.re(f"e7.{f}.d{k}", src["fit"], DIST, group=2, occ=k, within=within, role="number")
            if re.search(PRED, blocks[f]):
                F.re(f"e7.{f}.pref", src["fit"], PRED, group=1, within=within, role="number")
                F.re(f"e7.{f}.pd", src["fit"], PRED, group=2, within=within, role="number")
            g, s_ = G.ln(F, f"e7.{f}.rawg"), G.ln(F, f"e7.{f}.raws")
            hg, hs = half_unit(F.d[f"e7.{f}.rawg"]["value"]), half_unit(F.d[f"e7.{f}.raws"]["value"])
            pairs = [(f"ref{k}", f"d{k}") for k in range(nd)] + ([("pref", "pd")] if f"e7.{f}.pref" in F.d else [])
            for r_, d_ in pairs:
                r, d = G.ln(F, f"e7.{f}.{r_}"), G.ln(F, f"e7.{f}.{d_}")
                hd = half_unit(F.d[f"e7.{f}.{d_}"]["value"])
                # printed distance d = (gamma-hat - reference) / sigma_fit, to the printed precision of d, gamma-hat and sigma_fit
                lean.append((f"e7_{f.replace(' ', '_')}_{r_}", f"|({g} - {r}) - {d} * {s_}| ≤ ({hd} : ℝ) * {s_} + ({hs} : ℝ) * |{d}| + ({hg} : ℝ)",
                             "by norm_num [abs_le]"))
            lean.append((f"fit_line_equals_7e_raw_{f}", f"{G.ln(F, f'fit.{f}.g')} = {g} ∧ {G.ln(F, f'fit.{f}.s')} = {s_}", "by norm_num"))
        # counts and hashes
        F.csvrows("cnt.csvrows", src["csv"])
        F.sha("hash.csv", src["csv"], n=64)
        F.jsclean("cnt.build_npairs", src["build"], ["n_pairs"])
        has_log = os.path.isfile(os.path.join(ROOT, src["log"]))
        if has_log:
            F.re("cnt.logN", src["log"], r"^\[catalog\] \S+: N=(\d+)$", role="number")
            try:
                F.re("cnt.deep", src["log"], r"^\[catalog\] .*deep[^\n]*?(\d+)", role="number")
            except G.Missing:
                pass
        cf = json.loads("\n".join(l for l in open(os.path.join(ROOT, src["build"]), encoding="utf-8").read().splitlines() if not l.startswith("DP9:")))["cut_flow"]
        for i in range(len(cf)):
            F.jsclean(f"cut.{i}.name", src["build"], ["cut_flow", i, 0], role="text")
            F.jsclean(f"cut.{i}.n", src["build"], ["cut_flow", i, 1])
        n3 = F.count_re(src["chunks"], r"^(\S{64})\s+(\S+)$")
        for i in range(n3):
            F.re(f"chunk.{i}.h", src["chunks"], r"^(\S{64})\s+(\S+)$", group=1, occ=i, role="hash")
            F.re(f"chunk.{i}.n", src["chunks"], r"^(\S{64})\s+\S*/(\S+)$", group=2, occ=i, role="text")
        if src["nm"] and os.path.isfile(os.path.join(ROOT, src["nm"])):
            F.sha("nm.sha", src["nm"], n=64)
            try:
                F.re("nm.transport", src["nm"], r"(transport: [^\"]*)\"", role="text")
            except G.Missing:
                pass
        W3R = "closure_2026_12_02/DR4BLK1_bulk_transport/w3_RESULT.md"
        F.re("w3.spot", W3R, r"The archive spot-check word is \*\*(.+?)\*\*", role="text")
        F.globlist("dep.decisions", "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02*.md")
        F.globlist("dep.notes", REL + "/NOTE_2026-12-02*.md")
        depfiles = ["dr4_push_2026_11_05/DP5_dr4_fetchers/DEPARTURES.md", "dr4_push_2026_11_05/DP9_gaia_login_hook/README.md",
                    "closure_2026_12_02/DR4BLK1_bulk_transport/DEPARTURES.md", "closure_2026_12_02/DR4BLK1_bulk_transport/w1_DEPARTURES.md",
                    "closure_2026_12_02/DR4BLK1_bulk_transport/w3_DEPARTURES.md", "closure_2026_12_02/DR4PAR1_parallel_execution/DEPARTURES.md",
                    "closure_2026_12_02/DR4SF1_needed_pairs_route/DEPARTURES.md"]
        hp = r"^(?:- \*\*|## )((?:D\d+|R-[a-z]))\b"
        dep_ids = []
        for j, p in enumerate(depfiles):
            if not F.has(p):
                continue
            n = F.count_re(p, hp)
            for i in range(n):
                F.re(f"depid.{j}.{i}", p, hp, occ=i, role="text")
            dep_ids.append((j, p, n))
        if figs:                           # version 1.1: the values the figures show, read from the fit lines by recipe
            for f in ("canonical", "alt"):
                within = [[fit_pat(f), E7_END]]
                for fid, pat, grp, role in (("newton", r"distance to Newton (\d+\.\d+) = ", 1, "number"),
                                            ("amdt10", r"IN FORCE \((Amdt \d+), MG arm, BAND\)", 1, "text"),
                                            ("a_can", r"BAND\): canonical (\d+\.\d+) = ", 1, "number"),
                                            ("a_cantop", r"BAND\): canonical \S+ = \S+ / top (\d+\.\d+) = ", 1, "number"),
                                            ("a_alt", r"; alt (\d+\.\d+) = \S+ / top ", 1, "number"),
                                            ("a_alttop", r"; alt \S+ = \S+ / top (\d+\.\d+) = ", 1, "number"),
                                            ("thr_b", r"killed from above at >= (\d+\.\d+) \((Amdt [^;]*);", 1, "number"),
                                            ("thr_b_amdt", r"killed from above at >= (\d+\.\d+) \((Amdt [^;]*);", 2, "text"),
                                            ("thr_a", r"falsified below (\d+\.\d+) \((Amdt [^;]*);", 1, "number"),
                                            ("thr_a_amdt", r"falsified below (\d+\.\d+) \((Amdt [^;]*);", 2, "text")):
                    F.re(f"fig.{f}.{fid}", src["fit"], pat, group=grp, within=within, role=role)
                for k, tag in (("par", "PARALLEL"), ("perp", "PERPENDICULAR")):
                    pp = r"^  catalog \[a0 " + re.escape(FOOT_TAG[f]) + r"\] proj-" + tag + r" gamma_inf = (\S+) \+- (\S+)  \("
                    if F.count_re(src["fit"], pp) != 1:
                        raise G.Missing(f"{src['fit']}: the {f} proj-{tag} line is not present exactly once")
                    F.re(f"proj.{f}.{k}.g", src["fit"], pp, group=1, role="number")
                    F.re(f"proj.{f}.{k}.s", src["fit"], pp, group=2, role="number")
    except G.Missing as e:
        P(f"REFUSED: a source the early note needs is missing or does not match its recipe: {e}")
        print("EARLY NOTE BUILD: REFUSED"); return 3

    # ---------------------------------------------------------------- the note
    w(r"\begin{center}", r"{\large\bfseries " + G.tex_escape(TITLE) + r"}\\[4pt]",
      r"{\small " + S("meta.author") + ", " + S("meta.affil") + r". Built " + G.tex_escape(utc) + r". Gaia DR4 was released by ESA on 2026-12-02.\\",
      r"$\kappa=\tfrac12$ is fitted. The two footings are reported separately and never pooled. AI-assisted research programme; not peer reviewed.}",
      r"\end{center}")
    if reh:
        w(r"\rehearsalbanner")
    w(r"\textbf{Registrations this note answers:} " + "; ".join(S(f"reg.{k}.title") + ", version " + S(f"reg.{k}.version") + ", DOI " + S(f"reg.{k}.doi")
                                                             for k, _ in regs) + ".\\par")
    for f in ("canonical", "alt"):
        w(r"\textbf{" + f + r" footing}: the frozen pipeline's own fit line and its [7(e)] report lines, copied verbatim.",
          r"\begin{vbblock}", VB(f"fit.{f}.line"))
        i = 0
        while f"e7.{f}.{i}" in F.d:
            w(VB(f"e7.{f}.{i}")); i += 1
        w(r"\end{vbblock}")
    w(r"{\raggedright\textbf{Counts and hashes.} Rows of the primary catalogue \texttt{" + G.tex_escape(os.path.basename(src["csv"])) + "}: " + S("cnt.csvrows") +
      r"; pairs in the build record: " + S("cnt.build_npairs") +
      (r"; pairs as the pipeline prints them: " + S("cnt.logN") if "cnt.logN" in F.d else r"; the pipeline log was not on disk at build time") +
      (r"; deep pairs as the pipeline prints them: " + S("cnt.deep") if "cnt.deep" in F.d else
       r"; deep pairs: the frozen pipeline prints no deep-pair count for the catalogue fit, and none is computed here") +
      r". sha256 of the primary catalogue: \texttt{" + S("hash.csv") + r"}. The base-extract chunks (sha256): " +
      "; ".join(S(f"chunk.{i}.n") + r" \texttt{" + S(f"chunk.{i}.h") + "}" for i in range(n3)) + ".\\par}")
    w(r"\textbf{Cut flow} (the build record, in order): " + "; ".join(S(f"cut.{i}.name") + " " + S(f"cut.{i}.n") for i in range(len(cf))) + ".\\par")
    w(r"{\raggedright\textbf{Neighbour cones.} " + ((r"Neighbours manifest sha256 \texttt{" + S("nm.sha") + "}" + ((r"; its transport line: " + S("nm.transport")) if "nm.transport" in F.d else "") + ". ")
                                       if "nm.sha" in F.d else r"No neighbours manifest was on disk at build time. ") +
      r"The cones of cut-13 came from ESA's bulk files (decisions 2026-12-02c and 2026-12-02e); the archive spot-check word on disk at build time: " + S("w3.spot") + ".\\par}")
    w(r"\textbf{What is still to come.} The error given with each fit, sigma\_fit, is the statistical error of the fit only. The registered "
      r"systematic term sigma\_sys(b), the D2 rows, the robustness requirement, the R statistic and therefore every registered label are still "
      r"to come; " + r"\tocome{every registered label may read UNDECIDED}" + r". Contamination by unseen companions can only raise the velocity ratio.\par")
    w(r"{\raggedright\textbf{Departures of release day, by name} (read from disk at build time). Owner decision files: " +
      "; ".join(r"\texttt{" + G.tex_escape(os.path.basename(x)) + "}" for x in F.d["dep.decisions"]["value"].split("\n")
                if "RESULTS_DEPOSIT" not in x and "EARLY_NOTE_DEPOSIT" not in x) +
      ". Notes in the release folder: " + ("; ".join(r"\texttt{" + G.tex_escape(os.path.basename(x)) + "}" for x in F.d["dep.notes"]["value"].split("\n") if x) or "none") +
      ". Departure files: " + "; ".join(r"\texttt{" + G.tex_escape(p) + "} (" + (", ".join(S(f"depid.{j}.{i}") for i in range(n)) or "no numbered item") + ")"
                                         for j, p, n in dep_ids) + ".\\par}")
    w(r"\textbf{Reproduction.} The fit is deterministic: the frozen pipeline run with \nolinkurl{--catalog} on the catalogue named here reproduces the lines "
      r"of the two verbatim blocks. Every value in this note is read from the files named, by script; the Lean file \texttt{DR4RES1\_early.lean} certifies only that "
      r"each printed distance equals the difference of the printed values divided by the printed error, to the printed precision.\par")
    figrows = []
    if figs:
        import shutil
        _fs = importlib.util.spec_from_file_location("dr4res1fig", os.path.join(HERE, "DR4RES1_early_figures.py"))
        FG = importlib.util.module_from_spec(_fs)
        _fs.loader.exec_module(FG)
        fdir = os.path.join(out, "figures")
        shutil.rmtree(fdir, ignore_errors=True)
        try:
            figrows = FG.make_figures(fdir, src, F, watermark=WATERMARK if reh else None)
        except Exception as e:
            P(f"EARLY NOTE BUILD: FAILED (figures: {type(e).__name__} {e})"); open(os.path.join(out, "DR4RES1_early_build.out"), "w").write("\n".join(LOG) + "\n"); return 1
        fitn, bldn, csvn = (r"\texttt{" + G.tex_escape(os.path.basename(src[k])) + "}" for k in ("fit", "build", "csv"))
        sepcut = [i for i in range(len(cf)) if re.fullmatch(r"\d+(?:\.\d+)?<s<\d+(?:\.\d+)? kAU", F.d[f"cut.{i}.name"]["value"])]
        dcut = [i for i in range(len(cf)) if re.fullmatch(r"d<\d+(?:\.\d+)?", F.d[f"cut.{i}.name"]["value"])]
        caps = [r"For each footing in its own panel: the fitted value gamma\_inf with its error sigma\_fit as printed in that footing's fit line of " + fitn +
                r". The thin horizontal lines mark the registered values that the footing's own [7(e)] lines name, labelled with the pipeline's own wording.",
                r"For each footing in its own panel: the fitted values of the two projections with their errors, from the lines proj-PARALLEL and "
                r"proj-PERPENDICULAR of " + fitn + ".",
                r"Pairs remaining after each cut of the primary build, in order, exactly as the cut flow of " + bldn + r" gives them (logarithmic axis); "
                r"the last cut leaves " + S(f"cut.{len(cf) - 1}.n") + " pairs.",
                r"The catalogue's own columns as distributions (" + S("cnt.csvrows") + r" rows of " + csvn + r"): (a) projected separation, logarithmic bins "
                r"spanning the limits of the cut " + S(f"cut.{sepcut[0]}.name") + r"; (b) distance, bins up to the limit of the cut " + S(f"cut.{dcut[0]}.name") +
                r"; (c) pairs per cell of v\_perp / v\_c against projected separation, with v\_c = sqrt(G (M1 + M2) / s) from the columns v\_perp\_kms, "
                r"M1\_msun, M2\_msun and sep\_kAU and the constants G, MSUN and KAU of the frozen pipeline (upper edge: its VTCAP). Nothing is fitted or drawn on the counts."]
        w(r"{\raggedright\textbf{Figures (this version).} This version adds four figures to the text of the first version (decision file \texttt{" +
          G.tex_escape(os.path.basename(DECISION_V11)) + r"}). They show only values printed in the fit lines for the catalogue, the cut flow of the build "
          r"record and the catalogue's own columns; each plotted value is written by script to a data file beside its figure (\texttt{figures/figN\_data.json}).\par}")
        for (fp, dp), cap in zip(figrows, caps):
            w(r"\begin{figure}[!htbp]\centering", r"\includegraphics[width=\linewidth]{figures/" + os.path.basename(fp) + "}",
              r"\caption{" + cap + "}", r"\end{figure}")
    pre = G.PREAMBLE.replace(r"\begin{document}", "") + r"""\newcommand{\vbline}[2]{{\ttfamily\scriptsize #2}\par}
\newenvironment{vbblock}{\begin{flushleft}\setlength{\parskip}{0pt}}{\end{flushleft}}
\newcommand{\tocome}[1]{#1}
""" + (r"\newcommand{\rehearsalbanner}{\begin{center}\fcolorbox{red}{white}{\parbox{0.9\linewidth}{\centering\textcolor{red}{\bfseries " + WATERMARK + r"}}}\end{center}}" + "\n" if reh else "") + r"""\usepackage{graphicx}
""" + (r"\AddToHook{shipout/background}{\put(0.5\paperwidth,-0.5\paperheight){\makebox(0,0){\rotatebox{45}{\textcolor{red!25}{\fontsize{17}{17}\selectfont\bfseries " + WATERMARK + r"}}}}}" if reh else "") + "\n\\begin{document}\n"
    tex = pre + "\n".join(D.lines) + "\n\\end{document}\n"
    tex = tex.replace("%% DR4RES1: the Gaia DR4 results note.", "%% DR4RES1 EARLY NOTE (decision 2026-12-02j).")
    open(os.path.join(out, TEXN), "w", encoding="utf-8").write(tex)
    for mut in (False, True):
        G.write_lean(os.path.join(out, "DR4RES1_early_MUTATE.lean" if mut else "DR4RES1_early.lean"), lean, mut, False)
        p = os.path.join(out, "DR4RES1_early_MUTATE.lean" if mut else "DR4RES1_early.lean")
        t = open(p).read().replace("namespace DR4RES1M", "namespace DR4RES1EM").replace("end DR4RES1M", "end DR4RES1EM") \
            .replace("namespace DR4RES1\n", "namespace DR4RES1E\n").replace("end DR4RES1\n", "end DR4RES1E\n") \
            .replace("Wide-binary part: NOT GENERATED (its result files did not exist at build time).", "EARLY NOTE: the [7(e)] distances only (decision 2026-12-02j).")
        open(p, "w").write(t)
    # Zenodo metadata (early-note variant)
    base = json.load(open(os.path.join(ROOT, regs[1][1])))["metadata"]
    lines = "".join(f"<p>{f} footing, the frozen pipeline's fit line, verbatim: <code>{F.d[f'fit.{f}.line']['value'].strip()}</code></p>" for f in ("canonical", "alt"))
    desc = ("<p><b>" + (WATERMARK + ". " if reh else "") + "The registered primary fit of the Gaia DR4 wide binaries (ESA released DR4 on 2026-12-02), "
            "statistical error only; labels to follow. AI-assisted research programme; not peer reviewed. kappa = 1/2 is fitted; the two footings are "
            "reported separately and never pooled.</b></p>" + lines +
            f"<p>Rows of the primary catalogue: {F.d['cnt.csvrows']['value']}. The error given with each fit is the statistical error only. The registered "
            "systematic term sigma_sys(b), the D2 rows, the robustness requirement, the R statistic and therefore every registered label are still to "
            "come. Contamination by unseen companions can only raise the velocity ratio. The note lists the hashes of the catalogue and the base-extract chunks, the cut flow and every release-day departure by name. "
            "The full results follow as a later version of this record.</p>" +
            ("<p>This version adds figures to the text of the first version of this record (a new version of the same record, decision "
             "2026-12-02k): the fitted value per footing with the registered values its own report lines name, the two projections per footing, the "
             "cut flow of the primary build and the catalogue's own columns as distributions. Statistical error only; no label.</p>" if figs else ""))
    meta = dict(upload_type="publication", publication_type="workingpaper", language="eng",
                title=(f"[{WATERMARK}] " if reh else "") + TITLE, version=VERSION_V11 if figs else VERSION_V10, creators=base["creators"],
                description=desc, keywords=base["keywords"], license=base["license"],
                related_identifiers=[{"identifier": F.d[f"reg.{k}.doi"]["value"], "relation": "references", "resource_type": "publication-workingpaper"} for k, _ in regs])
    json.dump({"metadata": meta, "built_from": dict({"creators_keywords_license": regs[1][1], "rehearsal": reh},
                                                     **({"new_version_of": "the record of early_note/ (version 1.0), early_note/DR4RES1_record_v1.json", "decision": DECISION_V11} if figs else {}))}, open(os.path.join(out, "DR4RES1.zenodo.json"), "w"), indent=1)
    json.dump(dict(lane="DR4RES1 early note", decision="prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02j_DR4_EARLY_NOTE_DEPOSIT.md", build_utc=utc,
                   rehearsal=reh, sources=src, **({"figures_decision": DECISION_V11, "figure_constants_from": "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py"} if figs else {}), lean_theorems=[n for n, _, _ in lean], facts=list(F.d.values())),
              open(os.path.join(out, "DR4RES1_early_facts.json"), "w"), indent=1, ensure_ascii=False)
    P(f"facts {len(F.d)}; Lean theorems {len(lean)}; footings: canonical [7(e)] lines {sum(1 for k in F.d if k.startswith('e7.canonical.') and k.split('.')[-1].isdigit())}, "
      f"alt {sum(1 for k in F.d if k.startswith('e7.alt.') and k.split('.')[-1].isdigit())}")
    # compile
    pdf = os.path.join(out, TEXN[:-4] + ".pdf")
    if os.path.exists(pdf):
        os.remove(pdf)
    r = subprocess.run(SANDBOX + ["tectonic", "--only-cached", TEXN], cwd=out, capture_output=True, text=True)
    open(os.path.join(out, "DR4RES1_early_tex_build.txt"), "w").write((r.stdout + r.stderr).replace(ROOT + "/", "") + f"exit {r.returncode}\n")
    if r.returncode != 0 or not os.path.isfile(pdf):
        P("EARLY NOTE BUILD: FAILED (tectonic)"); open(os.path.join(out, "DR4RES1_early_build.out"), "w").write("\n".join(LOG) + "\n"); return 1
    lrel = os.path.relpath(out, LEAN_DIR)
    codes = {}
    for nm_, outn in (("DR4RES1_early.lean", "compile_early.txt"), ("DR4RES1_early_MUTATE.lean", "compile_early_MUTATE.txt")):
        r = subprocess.run(SANDBOX + ["lake", "env", "lean", f"{lrel}/{nm_}"], cwd=LEAN_DIR, capture_output=True, text=True)
        open(os.path.join(out, outn), "w").write((r.stdout + r.stderr).replace(ROOT + "/", "").replace(os.path.expanduser("~"), "<home>") + f"exit {r.returncode}\n")
        codes[nm_] = r.returncode
    P(f"PDF {os.path.getsize(pdf)} bytes; Lean exit {codes['DR4RES1_early.lean']} (must be 0); twin exit {codes['DR4RES1_early_MUTATE.lean']} (must not be 0)")
    sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
    status = WATERMARK if reh else ("EARLY NOTE WITH FIGURES BUILT" if figs else "EARLY NOTE BUILT")
    if codes["DR4RES1_early.lean"] != 0 or codes["DR4RES1_early_MUTATE.lean"] == 0:
        status = "FAILED (Lean)"
    json.dump(dict(lane="DR4RES1 early note", status=status, rehearsal=reh, build_utc=utc, fitlines=src["fit"], fitlines_sha256=sha(os.path.join(ROOT, src["fit"])),
                   tex_sha256=sha(os.path.join(out, TEXN)), pdf=os.path.basename(pdf), pdf_sha256=sha(pdf), pdf_bytes=os.path.getsize(pdf),
                   lean_sha256=sha(os.path.join(out, "DR4RES1_early.lean")), lean_mutate_sha256=sha(os.path.join(out, "DR4RES1_early_MUTATE.lean")),
                   **({"version": VERSION_V11, "decision": DECISION_V11,
                       "figures": [dict(figure="figures/" + os.path.basename(fp), figure_sha256=sha(fp), data="figures/" + os.path.basename(dp), data_sha256=sha(dp))
                                   for fp, dp in figrows]} if figs else {})),
              open(os.path.join(out, "DR4RES1_early_manifest.json"), "w"), indent=1)
    P("EARLY NOTE BUILD: " + status)
    open(os.path.join(out, "DR4RES1_early_build.out"), "w").write("\n".join(LOG) + "\n")
    return 0 if not status.startswith("FAILED") else 1


if __name__ == "__main__":
    sys.exit(main())
