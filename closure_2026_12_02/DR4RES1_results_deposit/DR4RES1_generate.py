#!/usr/bin/env python3
"""DR4RES1 generator: writes the paper source, the Lean certificate (and its failing twin), the Zenodo metadata and
the facts file of the Gaia DR4 results deposit from the files on disk. No number or label is typed here: every one
is a "fact" read from a named source file by a recorded recipe (regex, JSON path, owner quote, ledger cell, file
hash) or computed from other facts by a named operation; DR4RES1_audit.py re-reads every fact from its source with
its own code and compares it with the .tex, the .lean and the .zenodo.json. Standard library only; sockets disabled.

  python3 -I -B DR4RES1_generate.py --ledger-json L --missing-json M --build-utc T [--release-dir D] [--r-json F]
        [--out-dir O] [--codepath-test]

Called by DR4RES1_build.py; not meant to be run alone. --codepath-test is used only by DR4RES1_wb_codepath_test.py
(a temporary folder, nothing kept but PASS / FAIL counts). kappa = 1/2 FITTED; footings never pooled; a Newton-side
result is "survives", never "confirmed". Nothing here says the data favour the framework.
"""
import socket


def _no_network(*a, **k):
    raise RuntimeError("DR4RES1: network disabled")


socket.socket = _no_network
socket.create_connection = _no_network
socket.getaddrinfo = _no_network

import argparse, glob, hashlib, importlib.util, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REQ = json.load(open(os.path.join(HERE, "DR4RES1_required.json")))
TEX_NAME = "DR4RES1_gaia_dr4_results_2026.tex"
FOOTS = ("canonical", "alt")
_xs = importlib.util.spec_from_file_location("dr4res1extras", os.path.join(HERE, "DR4RES1_full_extras.py"))
X = importlib.util.module_from_spec(_xs)
_xs.loader.exec_module(X)          # version 2.0 additions (page one, erratum, registered extras, post hoc, figures)


class Missing(Exception):
    pass


X.Missing = Missing                # the extras module raises and catches the generator's own Missing


# ---------------------------------------------------------------- text helpers (DR4RES1_audit.py has its own copy)
UMAP = {"—": "---", "–": "--", "’": "'", "‘": "`", "“": "``", "”": "''",
        "≥": r"\ensuremath{\geq}", "≤": r"\ensuremath{\leq}", "σ": r"\ensuremath{\sigma}",
        "γ": r"\ensuremath{\gamma}", "Δ": r"\ensuremath{\Delta}", "×": r"\ensuremath{\times}",
        "±": r"\ensuremath{\pm}", "κ": r"\ensuremath{\kappa}", "→": r"\ensuremath{\rightarrow}",
        "̂": "", "∑": r"\ensuremath{\Sigma}", "Σ": r"\ensuremath{\Sigma}", " ": " "}
UMAP["\u2026"] = r"\ldots{}"
TMAP = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}",
        "~": r"\textasciitilde{}", "^": r"\textasciicircum{}", "<": r"\textless{}", ">": r"\textgreater{}", "|": r"\textbar{}"}


def tex_escape(s):
    out = []
    for c in s:
        if c in TMAP:
            out.append(TMAP[c])
        elif c in UMAP:
            out.append(UMAP[c])
        elif ord(c) > 126:
            out.append("?")
        else:
            out.append(c)
    return "".join(out)


def norm_ws(s):
    return " ".join(s.split())


def render_ledger(v):
    if isinstance(v, str):
        return v
    if isinstance(v, list):
        return "; ".join(render_ledger(x) for x in v)
    if isinstance(v, dict):
        if "value" in v and set(v) <= {"value", "analysis"}:
            return render_ledger(v["value"])
        return "; ".join(f"{k}: {render_ledger(x)}" for k, x in v.items())
    if v is None:
        return "(none)"
    return str(v)


def lean_num(s):
    s = s.strip()
    if s.startswith("+"):
        s = s[1:]
    float(s)                      # must parse
    return s


# ---------------------------------------------------------------- facts
class Facts:
    def __init__(self, ledger_json, missing):
        self.d = {}
        self.cache = {}
        self.ledger_json = ledger_json
        self.missing = missing

    def _read(self, path):
        full = os.path.normpath(os.path.join(ROOT, path))
        if full not in self.cache:
            if not os.path.isfile(full):
                raise Missing(path)
            self.cache[full] = open(full, encoding="utf-8", errors="replace").read()
        return self.cache[full]

    def _put(self, fid, spec, value, role):
        if fid in self.d and self.d[fid]["value"] != value:
            raise SystemExit(f"fact {fid} defined twice with different values")
        self.d[fid] = dict(spec, id=fid, value=value, role=role)
        return value

    def _subst(self, pat):
        return re.sub(r"\{fact:([^}]+)\}", lambda m: re.escape(self.d[m.group(1)]["value"]), pat)

    def re(self, fid, path, pat, group=1, occ=0, within=None, role="text", norm=False, dotall=False):
        text = self._read(path)
        for st, en in (within or []):
            m = re.search(self._subst(st), text, re.M)
            if not m:
                raise Missing(f"{path}: within-start {st}")
            text = text[m.end():]
            if en:
                m2 = re.search(self._subst(en), text, re.M)
                if m2:
                    text = text[:m2.start()]
        flags = re.M | (re.S if dotall else 0)
        hits = list(re.finditer(self._subst(pat), text, flags))
        if not hits or (occ >= 0 and occ >= len(hits)):
            raise Missing(f"{path}: {pat} (occurrence {occ})")
        v = hits[occ].group(group)
        if norm:
            v = norm_ws(v)
        spec = dict(kind="re", src=path, pattern=self._subst(pat), group=group, occ=occ,
                    within=[[self._subst(a), self._subst(b) if b else None] for a, b in (within or [])], norm=norm, dotall=dotall)
        return self._put(fid, spec, v, role)

    def count_re(self, path, pat, dotall=False):
        return len(re.findall(pat, self._read(path), re.M | (re.S if dotall else 0)))

    def js(self, fid, path, keys, fmt=None, role="number", optional=False):
        obj = json.loads(self._read(path))
        cur = obj
        for k in keys:
            if isinstance(cur, dict) and k in cur:
                cur = cur[k]
            elif isinstance(cur, list) and isinstance(k, int) and k < len(cur):
                cur = cur[k]
            elif optional:
                cur = None
                break
            else:
                raise Missing(f"{path}: {keys}")
        v = jfmt(cur, fmt)
        return self._put(fid, dict(kind="json", src=path, keys=keys, fmt=fmt, optional=optional), v, role)

    def rejson(self, fid, path, pat, keys, group=1, occ=0, role="label"):
        text = self._read(path)
        hits = list(re.finditer(pat, text, re.M))
        if len(hits) <= occ:
            raise Missing(f"{path}: {pat}")
        cur = json.loads(hits[occ].group(group))
        for k in keys:
            cur = cur[k]
        return self._put(fid, dict(kind="rejson", src=path, pattern=pat, group=group, occ=occ, keys=keys), jfmt(cur, None), role)

    def jsclean(self, fid, path, keys, role="number"):
        """JSON after dropping any line that begins with "DP9:" (a stray login message of an earlier hook version)."""
        txt = "\n".join(l for l in self._read(path).splitlines() if not l.startswith("DP9:"))
        cur = json.loads(txt)
        for k in keys:
            cur = cur[k]
        return self._put(fid, dict(kind="jsonclean", src=path, keys=keys), jfmt(cur, None), role)

    def globlist(self, fid, pattern, role="text"):
        """repo-relative paths matching a glob, sorted, one per line (the list is read from disk, not typed)."""
        v = "\n".join(sorted(os.path.relpath(p, ROOT) for p in glob.glob(os.path.join(ROOT, pattern))))
        return self._put(fid, dict(kind="glob", pattern=pattern), v, role)

    def csvrows(self, fid, path, role="number"):
        """data rows of a CSV file: non-empty lines after the header line (counted, never parsed)."""
        full = os.path.normpath(os.path.join(ROOT, path))
        if not os.path.isfile(full):
            raise Missing(path)
        n = 0
        with open(full, "rb") as fh:
            for i, line in enumerate(fh):
                if i and line.strip():
                    n += 1
        return self._put(fid, dict(kind="csvrows", src=path), str(n), role)

    def calc(self, fid, op, args, fmt, role="number"):
        x = [float(self.d[a]["value"]) for a in args]
        v = format(do_calc(op, x), fmt)
        return self._put(fid, dict(kind="calc", op=op, args=args, fmt=fmt), v, role)

    def sha(self, fid, path, n=16, role="hash"):
        full = os.path.normpath(os.path.join(ROOT, path))
        if not os.path.isfile(full):
            raise Missing(path)
        h = hashlib.sha256()
        with open(full, "rb") as f:
            for b in iter(lambda: f.read(1 << 20), b""):
                h.update(b)
        return self._put(fid, dict(kind="sha256", src=path, n=n), h.hexdigest()[:n], role)

    def quote(self, fid, path, occ):
        text = self._read(path)
        hits = re.findall(r'\*\*"(.+?)"\*\*', text, re.S)
        if len(hits) <= occ:
            raise Missing(f"{path}: owner quote {occ}")
        return self._put(fid, dict(kind="quote", src=path, occ=occ), norm_ws(hits[occ]), "quote")

    def nquotes(self, path):
        return len(re.findall(r'\*\*"(.+?)"\*\*', self._read(path), re.S))

    def led(self, fid, row, idx, role="label", what="value"):
        L = json.load(open(self.ledger_json, encoding="utf-8"))
        r = [x for x in L["rows"] if x["id"] == row][0]
        v = r["state"] if what == "state" else (r["status_today"] if what == "status" else render_ledger(r["fields"][idx]["value"]))
        return self._put(fid, dict(kind="ledger", row=row, idx=idx, what=what), v, role)

    def ledcount(self, fid, key):
        L = json.load(open(self.ledger_json, encoding="utf-8"))
        return self._put(fid, dict(kind="ledger_count", key=key), str(L["counts"][key]), "number")

    def miss(self, fid):
        return self._put(fid, dict(kind="missing_count"), str(len(self.missing)), "number")

    def has(self, path):
        return os.path.isfile(os.path.normpath(os.path.join(ROOT, path)))


def jfmt(v, fmt):
    if v is None:
        return "(absent)"
    if isinstance(v, bool):
        return "true" if v else "false"
    if fmt and isinstance(v, (int, float)):
        return format(v, fmt)
    if isinstance(v, (dict, list)):
        return json.dumps(v, sort_keys=True)
    return str(v)


def do_calc(op, x):
    if op == "sub":
        return x[0] - x[1]
    if op == "band_dist":            # MWB1's dist(): 0 inside the band, else the nearer edge in units of the error
        m, s, lo, hi = x
        return 0.0 if lo <= m <= hi else min(abs(m - lo), abs(m - hi)) / s
    raise SystemExit(f"unknown calc op {op}")


# ---------------------------------------------------------------- the document
class Doc:
    def __init__(self, F):
        self.F = F
        self.lines = []

    def S(self, fid):
        return r"\src{%s}{%s}" % (fid, tex_escape(self.F.d[fid]["value"]))

    def L(self, fid):
        return r"\lab{%s}{%s}" % (fid, tex_escape(self.F.d[fid]["value"]))

    def LSB(self, fid):            # a like-for-like label: always with "self-built only" (DR4MWA R5; addendum item 7)
        return r"\labsb{%s}{%s}" % (fid, tex_escape(self.F.d[fid]["value"]))

    def w(self, *s):
        self.lines.extend(s)


def build_facts_and_tex(a, F):
    rel = a.release_dir
    mw = rel + "/milky_way"
    D = Doc(F)
    S, L, LSB, w = D.S, D.L, D.LSB, D.w
    lean = []        # (name, statement, proof)

    # ---- registrations answered
    regs = [("rec11", "closure_2026_11_24/DR4REC1_v1_1_fallback_note/DR4REC1_v1_1.zenodo.json"),
            ("rec10", "closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_gaia_dr4_predata_record_2026.zenodo.json"),
            ("oc12", "closure_2026_11_28/LFL1_like_for_like_milky_way/DR4OC1_v1_2.zenodo.json"),
            ("oc11", "closure_2026_11_28/DR4LP1_last_predata_items/DR4OC1_v1_1.zenodo.json"),
            ("oc10", "closure_2026_11_25/DR4OC1_outcome_complete_paper/DR4OC1.zenodo.json"),
            ("sbp12", "closure_2026_11_25/SBP1_seal_paper/SBP1_v1_2.zenodo.json")]
    for k, p in regs:
        F.js(f"reg.{k}.title", p, ["metadata", "title"], role="text")
        F.js(f"reg.{k}.version", p, ["deposited", "version"], role="text")
        F.js(f"reg.{k}.doi", p, ["deposited", "doi"], role="text")
        F.js(f"reg.{k}.concept", p, ["deposited", "concept_doi"], role="text")
    creators = json.loads(open(os.path.join(ROOT, regs[2][1])).read())["metadata"]["creators"]
    F.js("meta.author", regs[2][1], ["metadata", "creators", 0, "name"], role="text")
    F.js("meta.affil", regs[2][1], ["metadata", "creators", 0, "affiliation"], role="text")

    # ---- standing rules and the permission
    perm = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02f_DR4_RESULTS_DEPOSIT.md"
    F.quote("perm.words", perm, 0)

    wb_present = all(F.has(p) for p in (rel + "/outcome_map_dr4.json", rel + "/outcome_map_dr4.out"))
    partial = len(F.missing) > 0
    if wb_present:
        X.version_facts(F)             # the earlier versions of this record (their receipts), named on the title page
    F.miss("build.missing")

    # ================================================================ title page
    w(r"\begin{center}",
      r"{\Large\bfseries Gaia DR4 Scored as Registered:\\ Wide Binaries and the Milky Way Against Rows Fixed Before the Data}\\[6pt]",
      r"{\small " + S("meta.author") + ", " + S("meta.affil") + (r". Full results, the version after the early note's version " + S("v11.version") if "v11.version" in F.d else r". First version") + r", built " + tex_escape(a.build_utc) + r".\\",
      r"Gaia DR4 was released by ESA on 2026-12-02. This note reports what the registered scorers printed on it.\\",
      r"$\kappa=\tfrac12$ is fitted. The two footings (canonical and alt) are never pooled. The theory is not closed.\\",
      r"Nothing here says the data favour this framework. AI-assisted research programme; not peer reviewed.}",
      r"\end{center}")
    if partial:
        w(r"\partialbanner{" + S("build.missing") + "}")
    if a.codepath_test:
        w(r"\codepathbanner")
    page_one_at = len(D.lines)         # version 2.0: the plain-words page goes here, before the registrations
    w(r"\textbf{Registrations this note answers.}", r"\begin{itemize}")
    for k, _ in regs:
        w(r"\item " + S(f"reg.{k}.title") + ", version " + S(f"reg.{k}.version") + ", DOI " + S(f"reg.{k}.doi") +
          " (all versions: " + S(f"reg.{k}.concept") + ").")
    w(r"\end{itemize}",
      r"The Milky Way seal is described in the SBP1 record listed last. The owner's permission for this deposit, quoted "
      r"from \texttt{prep\_2026/gaia\_dr4\_prep/OWNER\_DECISION\_2026-12-02f\_DR4\_RESULTS\_DEPOSIT.md}: ``" + S("perm.words") + "''.")

    # ================================================================ Milky Way facts
    LF, MWB = mw + "/frozen/lfl1_score.out", mw + "/frozen/mwb1_score.out"
    DET = "closure_2026_12_02/DR4MWV1_milky_way_blind_rerun/mwv1_mwb1_detail.out"
    ADD, RES = mw + "/ADDENDUM_2026-12-02_BLIND_RERUN.md", mw + "/RESULT_MILKY_WAY_2026-12-02.md"
    SB1O = "closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.out"
    DIAGO = mw + "/diag_h_fit_lt_34p5/sb1_dr4_diag.out"
    SPM = "closure_2026_12_02/DR4BLK1_bulk_transport/spm1_dr4_report.out"
    LFLC = "closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md"
    MWBPY = "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py"
    vec = (r"^  \[{f}\] vector: N (?P<N>\S+); chi2 form B (?P<cF>\S+) \(s (?P<s>\S+)\); predicted halo (?P<halo>.+?) for M200 "
           r"(?P<mass>.+?) \(best (?P<best>\S+)\); Delta (?P<d>\S+); p (?P<pF>\S+) / (?P<pL>\S+) -> (?P<lab>.+?)   "
           r"\[information: (?P<info>.+?), chi2 (?P<infochi>\S+)\]$")
    for f in FOOTS:
        for g, role in (("N", "number"), ("cF", "number"), ("halo", "text"), ("mass", "text"), ("best", "number"), ("d", "number"),
                        ("pF", "number"), ("pL", "number"), ("lab", "label"), ("info", "text"), ("infochi", "number")):
            F.re(f"mw.lfl1.{f}.vec.{g}", LF, vec.replace("{f}", f), group=g, role=role)
        for q in ("P2_Vc_R0", "P2_V20"):
            pat = (r"^  \[" + f + r"\]   " + q + r": (?P<v>\S+) \+- (?P<e>\S+); form B (?P<flo>\S+)\.\.(?P<fhi>\S+) \(d (?P<dF>\S+)\); "
                   r"predicted halo (?P<llo>\S+)\.\.(?P<lhi>\S+) \(d (?P<dL>\S+)\) -> (?P<lab>.+)$")
            for g in ("v", "e", "flo", "fhi", "dF", "llo", "lhi", "dL", "lab"):
                F.re(f"mw.lfl1.{f}.{q}.{g}", LF, pat, group=g, role="label" if g == "lab" else "number")
        for q in ("vector", "P2_Vc_R0", "P2_V20"):
            F.rejson(f"mw.lfl1.{f}.common.{q}", LF, r"^COMMON: (\{.*\})$", [f, q])
        for q in ("P2_vector", "P2_slope_15_22", "P2_slope_15_27.5", "P2_V20", "P2_Vc_R0"):
            F.rejson(f"mw.mwb1.{f}.common.{q}", MWB, r"^COMMON: (\{.*\})$", [f, q])
        blk = [[r"^== smf_out/sb1_dr4_mwb1\.json: .*$", r"^== "],
               [r"^  \[" + f + r"\] P2 vector", r"^  \[(?:canonical|alt)\] P2 vector"]]
        F.re(f"mw.det.{f}.vec.line", DET, r"^  \[" + f + r"\] P2 vector N .*$", group=0,
             within=[[r"^== smf_out/sb1_dr4_mwb1\.json: .*$", r"^== "]], role="text")
        vpat = (r"^  \[" + f + r"\] P2 vector N (?P<N>\S+): chi2 RM-v (?P<cF>\S+) \(p (?P<pF>\S+), s (?P<s>\S+)\), NFW (?P<cR>\S+) "
                r"\(p (?P<pR>\S+)\), dchi2 NFW-RMv (?P<dc>\S+), PD (?P<pd>\S+) -> (?P<lab>.+)$")
        for g in ("N", "cF", "pF", "cR", "pR", "lab"):
            F.re(f"mw.det.{f}.vec.{g}", DET, vpat, group=g, within=[[r"^== smf_out/sb1_dr4_mwb1\.json: .*$", r"^== "]],
                 role="label" if g == "lab" else "number")
        for q in ("P2_slope_15_22", "P2_slope_15_27.5", "P2_V20", "P2_Vc_R0"):
            pat = (r"^    " + re.escape(q) + r"\s+(?P<m>\S+) \+- (?P<s>\S+); RM-v band (?P<flo>\S+)\.\.(?P<fhi>\S+); "
                   r"NFW band (?P<rlo>\S+)\.\.(?P<rhi>\S+) -> (?P<lab>.+)$")
            for g in ("m", "s", "flo", "fhi", "rlo", "rhi", "lab"):
                F.re(f"mw.det.{f}.{q}.{g}", DET, pat, group=g, within=blk, role="label" if g == "lab" else "number")
            F.calc(f"mw.det.{f}.{q}.dF", "band_dist", [f"mw.det.{f}.{q}.{x}" for x in ("m", "s", "flo", "fhi")], ".2f")
            F.calc(f"mw.det.{f}.{q}.dR", "band_dist", [f"mw.det.{f}.{q}.{x}" for x in ("m", "s", "rlo", "rhi")], ".2f")
        F.calc(f"mw.lfl1.{f}.vec.diff", "sub", [f"mw.lfl1.{f}.vec.best", f"mw.lfl1.{f}.vec.cF"], "+.2f")
    # variants (separate calls, no weight)
    for tag, sub in (("rand", "frozen/lfl1_score_random_only.out"), ("diag", "diag_h_fit_lt_34p5/lfl1_score.out"),
                     ("a27", "a2_7_single/lfl1_score.out")):
        for f in FOOTS:
            for g in ("cF", "best", "d", "lab"):
                F.re(f"mw.var.{tag}.lfl1.{f}.{g}", mw + "/" + sub, vec.replace("{f}", f), group=g, role="label" if g == "lab" else "number")
    for tag, sub in (("rand", "frozen/mwb1_score_random_only.out"), ("diag", "diag_h_fit_lt_34p5/mwb1_score.out"),
                     ("a27", "a2_7_single/mwb1_score.out")):
        for f in FOOTS:
            for q in ("P2_vector", "P2_slope_15_22", "P2_slope_15_27.5", "P2_V20", "P2_Vc_R0"):
                F.rejson(f"mw.var.{tag}.mwb1.{f}.{q}", mw + "/" + sub, r"^COMMON: (\{.*\})$", [f, q])
    # frozen rules (thresholds) from the frozen sources
    F.re("rule.lfl1.both_p", LFLC, r"BOTH EXCLUDED\*\* if p_F < (\S+) and p_L", role="number")
    F.re("rule.lfl1.gap", LFLC, r"FORM B PREFERRED\*\* if Delta >= (\S+)\.", role="number")
    F.re("rule.lfl1.dcons", LFLC, r"FORM B\s+PREFERRED if d_F <= (\S+) and d_L >= (\S+);", group=1, dotall=True, role="number")
    F.re("rule.lfl1.dexcl", LFLC, r"FORM B\s+PREFERRED if d_F <= (\S+) and d_L >= (\S+);", group=2, dotall=True, role="number")
    F.re("rule.mwb1.pcons", MWBPY, r"label=label\(pF >= (\S+), pF < (\S+), pR >= \S+, pR < \S+\)", group=1, role="number")
    F.re("rule.mwb1.pexcl", MWBPY, r"label=label\(pF >= (\S+), pF < (\S+), pR >= \S+, pR < \S+\)", group=2, role="number")
    F.re("rule.mwb1.dcons", MWBPY, r"label\(dF <= (\S+), dF >= (\S+), dR <= \S+, dR >= \S+\)", group=1, role="number")
    F.re("rule.mwb1.dexcl", MWBPY, r"label\(dF <= (\S+), dF >= (\S+), dR <= \S+, dR >= \S+\)", group=2, role="number")
    # chain and curve facts
    F.re("mw.spm.k4", SPM, r"^(K4 median .*)$", role="text")
    F.re("mw.spm.k4word", SPM, r"^K4 median .* -> (\S+)$", role="label")
    for k in ("stars", "written", "no_counterpart", "from_gaia_source", "from_all_source"):
        F.rejson(f"mw.spm.{k}", SPM, r"^A2\.6 counts: (\{.*\})$", [k], role="number")
    F.re("mw.sb1.disc", SB1O, r"^disc sample: (\S+)", role="number")
    F.re("mw.sb1.nbins", SB1O, r"^bins (\S+); <v_R\^2> scale length (\S+) kpc", group=1, role="number")
    F.re("mw.sb1.h", SB1O, r"^bins (\S+); <v_R\^2> scale length (\S+) kpc", group=2, role="text")
    F.re("mw.sb1.cat", SB1O, r"catalogue sha256 (\S+);", role="hash")
    binpat = r"^  R\s+(?P<R>\S+) (?P<rng>\[\S+\))\s+v_c\s+(?P<v>\S+)\s+\+\s*(?P<up>\S+)\s+-\s*(?P<dn>\S+)\s+N (?P<N>\S+)$"
    for g in ("R", "rng", "v", "N"):
        F.re(f"mw.sb1.last.{g}", SB1O, binpat, group=g, occ=-1, role="number" if g != "rng" else "text")
    F.re("mw.diag.h", DIAGO, r"^bins (\S+); <v_R\^2> scale length (\S+) kpc", group=2, role="number")
    for i in range(3):
        F.re(f"mw.res.vcR.{i}", RES, r"v_c\((\S+)\) (\S+) \(", group=1, occ=i, role="number")
        F.re(f"mw.sb1.vc.{i}", SB1O, r"^  R\s+{fact:mw.res.vcR.%d} \[\S+\)\s+v_c\s+(\S+)" % i, role="number")
        F.re(f"mw.diag.vc.{i}", DIAGO, r"^  R\s+{fact:mw.res.vcR.%d} \[\S+\)\s+v_c\s+(\S+)" % i, role="number")
    F.re("mw.smf.kept", mw + "/frozen/smf1_build.out", r"^SMF1 dr4: input sha256 \S+; (\S+) bins kept \(R (\S+)\.\.(\S+) kpc\), dropped (\S+);", group=1, role="number")
    F.re("mw.smf.lo", mw + "/frozen/smf1_build.out", r"^SMF1 dr4: input sha256 \S+; (\S+) bins kept \(R (\S+)\.\.(\S+) kpc\), dropped (\S+);", group=2, role="number")
    F.re("mw.smf.hi", mw + "/frozen/smf1_build.out", r"^SMF1 dr4: input sha256 \S+; (\S+) bins kept \(R (\S+)\.\.(\S+) kpc\), dropped (\S+);", group=3, role="number")
    F.re("mw.smf.dropped", mw + "/frozen/smf1_build.out", r"^SMF1 dr4: input sha256 \S+; (\S+) bins kept \(R (\S+)\.\.(\S+) kpc\), dropped (\S+);", group=4, role="number")
    F.re("mw.add.steeper", ADD, r"(The curve falls more steeply than[^.]*\.)", role="text")
    F.re("mw.add.params", ADD, r"(Form B has\s+no parameter fitted.*?DR3 curve\.)", role="text", norm=True, dotall=True)
    F.re("mw.add.defect", ADD, r"(With the scale-length fit below 34\.5 kpc.*?\(12 stars\)\.)", role="text", norm=True, dotall=True)
    F.re("mw.add.selfbuilt", ADD, r"(The P2 labels are SB1's alone while the window stays open to \S+);", role="text")
    F.re("mw.res.selfbuilt", RES, r"^\*\*(Self-built only; not independent of the theory's author)\*\*", role="text")
    F.re("mw.res.notindep", RES, r"(the SB1 curve is the record's own; it is the only DR4\s+curve\s+so far)", role="text", norm=True, dotall=True)

    # ================================================================ wide-binary facts (only when the result files exist)
    OMJ, OMO = rel + "/outcome_map_dr4.json", rel + "/outcome_map_dr4.out"
    RJ = a.r_json
    OMPY = "dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py"
    if wb_present:
        F.js("wb.k", OMJ, ["k"], fmt=None)
        F.re("rule.wb.guard", OMPY, r"^GUARD = (\S+)", role="number")
        F.re("rule.wb.newton", OMPY, r"^NEWTON = (\S+)", role="number")
        F.re("rule.wb.rkill", OMPY, r"^R_KILL_MIN, R_CONS_MIN, R_K_KILL, R_K_CONS = (\S+), (\S+), (\S+), (\S+)", group=1, role="number")
        F.re("rule.wb.rcons", OMPY, r"^R_KILL_MIN, R_CONS_MIN, R_K_KILL, R_K_CONS = (\S+), (\S+), (\S+), (\S+)", group=2, role="number")
        F.re("rule.wb.rkk", OMPY, r"^R_KILL_MIN, R_CONS_MIN, R_K_KILL, R_K_CONS = (\S+), (\S+), (\S+), (\S+)", group=3, role="number")
        F.re("rule.wb.rkc", OMPY, r"^R_KILL_MIN, R_CONS_MIN, R_K_KILL, R_K_CONS = (\S+), (\S+), (\S+), (\S+)", group=4, role="number")
        for f in FOOTS:
            P = ["footings", f]
            for key, fmt in (("gamma", ".4f"), ("sigma_fit", ".4f"), ("sigma_b", ".4f"), ("anchor", ".4f"),
                             ("edge_law_first_excluded_if_le", ".4f"), ("edge_screened_excluded_if_ge", ".4f"),
                             ("edge_sub_newton_le", ".4f"), ("z_from_newton", "+.2f"), ("z_below_anchor", "+.2f"), ("gate_ceiling", None)):
                F.js(f"wb.{f}.{key}", OMJ, P + [key], fmt=fmt)
            for d in ("b", "a", "e", "g2"):
                F.js(f"wb.{f}.sys.{d}", OMJ, P + ["sigma_sys", d], fmt=".4f", optional=True)
                F.js(f"wb.{f}.sysraw.{d}", OMJ, P + ["sigma_sys", d], fmt=None, optional=True, role="lean")
            for key in ("gamma", "sigma_fit", "anchor"):
                F.js(f"wb.{f}.raw.{key}", OMJ, P + [key], fmt=None, role="lean")
            F.js(f"wb.{f}.gate_pass", OMJ, P + ["gate_pass"], role="text")
            F.js(f"wb.{f}.label", OMJ, P + ["label"], role="label")
            F.js(f"wb.{f}.rows_b_label", OMJ, P + ["rows_b_label"], role="label", optional=True)
            for d in ("a", "e", "g2"):
                F.js(f"wb.{f}.rob.{d}", OMJ, P + ["robustness", d], role="label", optional=True)
            F.re(f"wb.{f}.words", OMO, r"^\[" + f + r"\] LABEL: \S+  --  (.*)$", role="label")
            F.re(f"wb.{f}.gline", OMO, r"^(\[" + f + r"\] gamma-hat .*)$", role="text")
            F.re(f"wb.{f}.d2line", OMO, r"^(\[" + f + r"\] D2 rows .*)$", role="text")
            try:
                F.re(f"wb.{f}.robline", OMO, r"^(\[" + f + r"\] robustness \(A3\.2\): .*)$", role="text")
            except Missing:
                pass
            for gk in ("primary", "alternative"):
                F.re(f"wb.{f}.gext.{gk}", OMO, r"^(\[" + f + r"\] information only, g_ext " + gk + r" .*)$", role="text")
            F.re(f"wb.{f}.info", OMO, r"^(\[" + f + r"\] information only: .*)$", role="text")
        F.js("wb.R.R", OMJ, ["R", "R"], fmt=".4f")
        F.js("wb.R.sigma", OMJ, ["R", "sigma_R"], fmt=".4f")
        F.js("wb.R.rawR", OMJ, ["R", "R"], fmt=None, role="lean")
        F.js("wb.R.rawsigma", OMJ, ["R", "sigma_R"], fmt=None, role="lean")
        F.js("wb.R.N", OMJ, ["R", "N_R"], fmt=None)
        F.js("wb.R.label", OMJ, ["R", "label"], role="label")
        F.re("wb.R.line", OMO, r"^(\[R\] CFG825 primary: .*)$", role="text")
        try:
            F.re("wb.R.fixed", OMO, r"^(\[R\] UNDECIDED is neither .*)$", role="text")
        except Missing:
            pass
        nspl = F.count_re(OMO, r"^  (?:SPLIT|information split|no split).*$")
        for i in range(nspl):
            F.re(f"wb.split.{i}", OMO, r"^  ((?:SPLIT|information split|no split).*)$", occ=i, role="text")
        for key, pat in (("nss", r"^  (NSS-off rung \(D7 N4\): .*)$"), ("n43", r"^  (D7 N4\.3: .*)$"), ("n7", r"^  (N7: .*)$"), ("d8", r"^  (D8: .*)$")):
            try:
                F.re(f"wb.fixed.{key}", OMO, pat, role="text")
            except Missing:
                pass
        if F.has(RJ):
            F.js("wb.cfg816.label", RJ, ["primary_label"], role="label")
        for key, p, pat in (("status", rel + "/nss_off_status.txt", r"^(.+)$"), ("sepbins", rel + "/sepbins_status.txt", r"^(.+)$"),
                            ("seedcan", rel + "/G10_seed_label.out", r"^  (canonical\s*: .*)$"), ("seedalt", rel + "/G10_seed_label.out", r"^  (alt\s*: .*)$"),
                            ("fbg11", rel + "/nss_off_fallback_counts.out", r"^(G11 rung: .*)$"),
                            ("fbsm", rel + "/nss_off_fallback_counts.out", r"^(seed-mean sweep .*)$")):
            if F.has(p):
                try:
                    F.re(f"wb.file.{key}", p, pat, role="text")
                except Missing:
                    pass
        SJ = rel + "/sigma_sys_dr4.json"
        if F.has(SJ):
            for f in FOOTS:
                for key in ("seed_mean_entry", "delta_bar", "delta_bar_se", "sigma_build"):
                    F.js(f"wb.sig.{f}.{key}", SJ, [f, key], fmt=".4f", optional=True)
            F.js("wb.sig.K", SJ, ["nss_off_seed_mean", "K"], optional=True)
        X.printed_facts(F, rel)

    # ================================================================ page one in plain words, and the erratum (version 2.0)
    if wb_present:
        rest, D.lines = D.lines, []
        X.plain_summary(F, D, rel)
        D.lines = rest[:page_one_at] + D.lines + rest[page_one_at:]
        X.erratum(F, D, rel)
    # ================================================================ summary
    w(r"\section{Summary of each scored confrontation, in both directions}")
    w(r"\subsection*{Wide binaries (the adopted theory, form B, on the D2 rows; R for CFG740's stiffness construction)}")
    if wb_present:
        F.re("rule.wb.words.sc", OMPY, r'^    "SCREENED_EXCLUDED": "(.+?)",$', role="text")
        F.re("rule.wb.words.lf", OMPY, r'^    "LAW_FIRST_EXCLUDED": "(.+?)",$', role="text")
        for f in FOOTS:
            w(r"\textbf{" + f + r" footing.} The frozen scorer's label: " + L(f"wb.{f}.label") + r" --- ``" + L(f"wb.{f}.words") + r"''. "
              r"Measured $\hat\gamma=" + S(f"wb.{f}.gamma") + r"\pm" + S(f"wb.{f}.sigma_fit") + r"$ (fit), $\sigma_{\rm sys}(b)=" + S(f"wb.{f}.sys.b") +
              r"$, total $\sigma=" + S(f"wb.{f}.sigma_b") + r"$. Both directions, as frozen: the row whose words are ``" + S("rule.wb.words.sc") +
              r"'' needed $\hat\gamma\geq" + S(f"wb.{f}.edge_screened_excluded_if_ge") + r"$; the row whose words are ``" + S("rule.wb.words.lf") +
              r"'' needed $\hat\gamma\leq" + S(f"wb.{f}.edge_law_first_excluded_if_le") + r"$ (the bare law's anchor is " + S(f"wb.{f}.anchor") +
              r"). Distances: from Newton " + S(f"wb.{f}.z_from_newton") + r"$\,\sigma$, below the anchor " + S(f"wb.{f}.z_below_anchor") + r"$\,\sigma$.\par")
        w(r"\textbf{R (CFG740's stiffness construction, never merged with the $\hat\gamma$ rows).} $R=" + S("wb.R.R") + r"\pm" + S("wb.R.sigma") +
          r"$, $N_R=" + S("wb.R.N") + r"$; the outcome map's word " + L("wb.R.label") +
          ((r"; CFG816's own label " + L("wb.cfg816.label")) if "wb.cfg816.label" in F.d else r"; CFG816's own label: its result file was absent at build time") + r".\par")
        w(r"Splits, as printed: " + "; ".join(S(f"wb.split.{i}") for i in range(nspl)) + r".\par")
        X.registered_extra(F, D, rel, glob)
    else:
        w(r"\textbf{WAITING.} The wide-binary result files (outcome map, sigma-sys file, CFG816's once-only file and the rest listed "
          r"in Section~\ref{sec:unknown}) did not exist when this was built. Nothing about the wide-binary result is stated here, "
          r"in either direction.\par")
    w(r"\subsection*{Milky Way (SB1 self-built curve; the sealed scorer MWB1 and the like-for-like scorer LFL1)}",
      S("mw.res.selfbuilt") + r": " + S("mw.res.notindep") + r". From the addendum: ``" + S("mw.add.selfbuilt") + r"''\par")
    for f in FOOTS:
        w(r"\textbf{" + f + r" footing, sealed scorer MWB1} (form B against an NFW halo fitted to the DR3 curve): vector " +
          L(f"mw.mwb1.{f}.common.P2_vector") + r"; P2\_slope\_15\_22 " + L(f"mw.mwb1.{f}.common.P2_slope_15_22") + r"; P2\_slope\_15\_27.5 " +
          L(f"mw.mwb1.{f}.common.P2_slope_15_27.5") + r"; P2\_V20 " + L(f"mw.mwb1.{f}.common.P2_V20") + r"; P2\_Vc\_R0 " +
          L(f"mw.mwb1.{f}.common.P2_Vc_R0") + r".\par")
        w(r"\textbf{" + f + r" footing, like-for-like scorer LFL1} (form B against the halo predicted in advance; prediction against prediction): "
          r"vector " + LSB(f"mw.lfl1.{f}.common.vector") + r", $\chi^2$ form B " + S(f"mw.lfl1.{f}.vec.cF") + r" against the best predicted halo " +
          S(f"mw.lfl1.{f}.vec.best") + r" over $N=" + S(f"mw.lfl1.{f}.vec.N") + r"$ points, gap $\Delta=" + S(f"mw.lfl1.{f}.vec.d") +
          r"$ (the threshold for a preference is $|\Delta|\geq" + S("rule.lfl1.gap") + r"$); P2\_Vc\_R0 " + LSB(f"mw.lfl1.{f}.common.P2_Vc_R0") +
          r"; P2\_V20 " + LSB(f"mw.lfl1.{f}.common.P2_V20") + r".\par")
    w(r"\textbf{Parameters fitted to the same data, quoted from the result's addendum.} ``" + S("mw.add.params") + r"'' "
      r"The scorer's own information line for the fitted halo: ``" + S("mw.lfl1.canonical.vec.info") + r"'', $\chi^2=" + S("mw.lfl1.canonical.vec.infochi") + r"$.\par")
    sl = "P2_slope_15_27.5"

    def rel3(x, y, words):          # the comparison word follows the numbers; Lean certifies the same comparison
        x, y = float(x), float(y)
        return (words[0], ">") if x > y else ((words[1], "=") if x == y else (words[2], "<"))
    w(r"\textbf{What counts against the framework, stated as plainly as what counts for it.} The measured slope of row P2\_slope\_15\_27.5, $" +
      S(f"mw.det.canonical.{sl}.m") + r"\pm" + S(f"mw.det.canonical.{sl}.s") + r"$ (MWB1's estimator), lies at a distance of " +
      S(f"mw.det.canonical.{sl}.dF") + r"$\,\sigma$ (canonical) and " + S(f"mw.det.alt.{sl}.dF") + r"$\,\sigma$ (alt) from form B's band, and " +
      S(f"mw.det.canonical.{sl}.dR") + r"$\,\sigma$ (canonical) and " + S(f"mw.det.alt.{sl}.dR") + r"$\,\sigma$ (alt) from the fitted halo's band.")
    for f in FOOTS:
        word, sym = rel3(F.d[f"mw.det.{f}.{sl}.dF"]["value"], F.d[f"mw.det.{f}.{sl}.dR"]["value"], ("farther from", "as far from", "nearer to"))
        w(r"On the " + f + r" footing the measurement is " + word + r" form B's band than the fitted halo's.")
        lean.append((f"mw_slope_dF_vs_dR_{f}", f"{ln(F, f'mw.det.{f}.{sl}.dF')} {sym} {ln(F, f'mw.det.{f}.{sl}.dR')}", "by norm_num"))
    w(r"A sealed exclusion needs " + S("rule.mwb1.dexcl") + r"$\,\sigma$. From the addendum: ``" + S("mw.add.steeper") + r"''")
    for f in FOOTS:
        word, sym = rel3(F.d[f"mw.det.{f}.vec.cR"]["value"], F.d[f"mw.det.{f}.vec.cF"]["value"], ("above", "equal to", "below"))
        w(r"On the vector (" + f + r"), the fitted halo's $\chi^2$ (" + S(f"mw.det.{f}.vec.cR") + r") is " + word + r" form B's (" +
          S(f"mw.det.{f}.vec.cF") + r").")
        lean.append((f"mw_vector_chi2_fitted_halo_vs_formB_{f}", f"{ln(F, f'mw.det.{f}.vec.cR')} {sym} {ln(F, f'mw.det.{f}.vec.cF')}", "by norm_num"))
        word, sym = rel3(F.d[f"mw.lfl1.{f}.vec.best"]["value"], F.d[f"mw.lfl1.{f}.vec.cF"]["value"], ("above", "equal to", "below"))
        w(r"Against the halo predicted in advance (" + f + r"), its best $\chi^2$ (" + S(f"mw.lfl1.{f}.vec.best") + r") is " + word +
          r" form B's (" + S(f"mw.lfl1.{f}.vec.cF") + r").")
        lean.append((f"mw_vector_chi2_predicted_halo_vs_formB_{f}", f"{ln(F, f'mw.lfl1.{f}.vec.best')} {sym} {ln(F, f'mw.lfl1.{f}.vec.cF')}", "by norm_num"))
    w(r"\par")

    # ================================================================ wide-binary detail
    w(r"\section{Wide binaries: the frozen rows and what was printed}\label{sec:wb}")
    if wb_present:
        w(r"Each footing has its own line; nothing is pooled. The lines below are copied from \texttt{outcome\_map\_dr4.out}.")
        for f in FOOTS:
            w(r"\begin{itemize}", r"\item " + S(f"wb.{f}.gline"), r"\item " + S(f"wb.{f}.d2line"),
              (r"\item " + S(f"wb.{f}.robline")) if f"wb.{f}.robline" in F.d else r"\item (no robustness line printed for this label)",
              r"\item " + S(f"wb.{f}.gext.primary"), r"\item " + S(f"wb.{f}.gext.alternative"), r"\item " + S(f"wb.{f}.info"), r"\end{itemize}")
            w(r"Gate: $\sigma_{\rm sys}(b)=" + S(f"wb.{f}.sys.b") + r"$ against the ceiling " + S(f"wb.{f}.gate_ceiling") + r" (pass: " + S(f"wb.{f}.gate_pass") +
              r"). Robustness, A3.2: (a) " + L(f"wb.{f}.rob.a") + r", (e) " + L(f"wb.{f}.rob.e") + r", (g2) " + L(f"wb.{f}.rob.g2") + r".\par")
            if "wb.sig.canonical.delta_bar" in F.d:
                w(r"$\sigma_{\rm sys}(b)$ entries (" + f + r"): seed-mean NSS-off entry " + S(f"wb.sig.{f}.seed_mean_entry") + r", $\bar\Delta=" +
                  S(f"wb.sig.{f}.delta_bar") + r"\pm" + S(f"wb.sig.{f}.delta_bar_se") + r"$; $\sigma_{\rm build}=" + S(f"wb.sig.{f}.sigma_build") + r"$.\par")
        w(r"\begin{itemize}", r"\item " + S("wb.R.line"))
        for k in ("R.fixed", "fixed.nss", "fixed.n43", "fixed.n7", "fixed.d8"):
            if f"wb.{k}" in F.d:
                w(r"\item " + S(f"wb.{k}"))
        for k in ("status", "sepbins", "seedcan", "seedalt", "fbg11", "fbsm"):
            if f"wb.file.{k}" in F.d:
                w(r"\item " + S(f"wb.file.{k}"))
        w(r"\end{itemize}")
        # Lean: each footing's label follows from its recorded numbers under the frozen rule
        for f in FOOTS:
            lean.extend(wb_lean(F, f))
        lean.append(wb_lean_R(F))
        lean.extend(X.printed_lean(F, ln))
    else:
        w(r"\textbf{WAITING:} not built (the result files are listed in Section~\ref{sec:unknown}).")

    # ================================================================ Milky Way detail
    w(r"\section{Milky Way: the chain, the numbers behind the labels, and the variants}\label{sec:mw}")
    w(r"\textbf{Proper motions (SPM1).} " + S("mw.spm.k4") + r". Stars asked " + S("mw.spm.stars") + r", written " + S("mw.spm.written") +
      r", no DR4 counterpart " + S("mw.spm.no_counterpart") + r"; rows from \texttt{gaia\_source} " + S("mw.spm.from_gaia_source") +
      r", from the all-source fallback " + S("mw.spm.from_all_source") + r".\par")
    w(r"\textbf{Curve (SB1, frozen script, unmodified).} Disc sample " + S("mw.sb1.disc") + r"; " + S("mw.sb1.nbins") + r" bins; scale length of "
      r"$\langle v_R^2\rangle$: " + S("mw.sb1.h") + r" kpc. The measurement file (SMF1) keeps " + S("mw.smf.kept") + r" bins (" + S("mw.smf.lo") +
      r"--" + S("mw.smf.hi") + r" kpc) and drops " + S("mw.smf.dropped") + r".\par")
    w(r"\begin{center}\small\begin{tabular}{llllll}\toprule",
      r"footing & row & measured & form B band & fitted NFW band & $d_F$ / $d_{\rm NFW}$ ($\sigma$) \\ \midrule")
    for f in FOOTS:
        for q in ("P2_slope_15_22", "P2_slope_15_27.5", "P2_V20", "P2_Vc_R0"):
            p = f"mw.det.{f}.{q}"
            w(f + " & " + tex_escape(q) + " & $" + S(p + ".m") + r"\pm" + S(p + ".s") + "$ & " + S(p + ".flo") + "..." + S(p + ".fhi") + " & " +
              S(p + ".rlo") + "..." + S(p + ".rhi") + " & " + S(p + ".dF") + " / " + S(p + ".dR") + r" \\")
    w(r"\bottomrule\end{tabular}\end{center}")
    w(r"These numbers are MWB1's own, printed by the blind re-run's detail script, which imports the sealed scorer unmodified "
      r"(\texttt{closure\_2026\_12\_02/DR4MWV1\_milky\_way\_blind\_rerun/mwv1\_mwb1\_detail.out}). Its labels for these rows: " +
      "; ".join(f + " " + ", ".join(L(f"mw.det.{f}.{q}.lab") for q in ("P2_slope_15_22", "P2_slope_15_27.5", "P2_V20", "P2_Vc_R0")) for f in FOOTS) +
      r". Vector, " + "; ".join(f + r": $\chi^2$ form B " + S(f"mw.det.{f}.vec.cF") + r" ($p$ " + S(f"mw.det.{f}.vec.pF") + r"), fitted NFW " +
                                 S(f"mw.det.{f}.vec.cR") + r" ($p$ " + S(f"mw.det.{f}.vec.pR") + r") " + L(f"mw.det.{f}.vec.lab") for f in FOOTS) + r".\par")
    w(r"\textbf{Like-for-like scorer, scalar rows.}")
    w(r"\begin{center}\small\begin{tabular}{llllll}\toprule",
      r"footing & row & measured & form B band ($d$) & predicted-halo band ($d$) & label \\ \midrule")
    for f in FOOTS:
        for q in ("P2_Vc_R0", "P2_V20"):
            p = f"mw.lfl1.{f}.{q}"
            w(f + " & " + tex_escape(q) + " & $" + S(p + ".v") + r"\pm" + S(p + ".e") + "$ & " + S(p + ".flo") + "..." + S(p + ".fhi") +
              " (" + S(p + ".dF") + ") & " + S(p + ".llo") + "..." + S(p + ".lhi") + " (" + S(p + ".dL") + ") & " + LSB(p + ".lab") + r" \\")
    w(r"\bottomrule\end{tabular}\end{center}")
    w(r"Predicted-halo $\chi^2$ for the four preset masses (M200 " + S("mw.lfl1.canonical.vec.mass") + r" solar masses): " +
      S("mw.lfl1.canonical.vec.halo") + r". The label rule (LFL1's frozen criteria): both excluded if both $p<" + S("rule.lfl1.both_p") +
      r"$; a preference at a gap of " + S("rule.lfl1.gap") + r" or more either way; otherwise the level label.\par")
    w(r"\textbf{Variants, each a separate call with no weight.} Random-errors-only file: MWB1 " +
      "; ".join(f + " slopes " + L(f"mw.var.rand.mwb1.{f}.P2_slope_15_22") + " / " + L(f"mw.var.rand.mwb1.{f}.P2_slope_15_27.5") +
                ", vector " + L(f"mw.var.rand.mwb1.{f}.P2_vector") for f in FOOTS) +
      r"; LFL1 vector " + "; ".join(f + " " + LSB(f"mw.var.rand.lfl1.{f}.lab") + r" ($\Delta=" + S(f"mw.var.rand.lfl1.{f}.d") + "$)" for f in FOOTS) +
      r". This variant omits the systematic error terms. A2.7 single-candidate file: MWB1 vector " +
      "; ".join(f + " " + L(f"mw.var.a27.mwb1.{f}.P2_vector") for f in FOOTS) + r"; LFL1 " +
      "; ".join(f + " " + LSB(f"mw.var.a27.lfl1.{f}.lab") + r" ($\Delta=" + S(f"mw.var.a27.lfl1.{f}.d") + "$)" for f in FOOTS) + r".\par")

    # ================================================================ defects
    w(r"\section{Defects found on release day}\label{sec:defects}")
    w(r"\textbf{The curve script's scale-length fit on DR4.} The frozen script fits $\ln\langle v_R^2\rangle$ against $R$ over all bins. "
      r"DR4 adds an outermost bin, " + S("mw.sb1.last.rng") + r" kpc at $R=" + S("mw.sb1.last.R") + r"$ with " + S("mw.sb1.last.N") +
      r" stars ($v_c=" + S("mw.sb1.last.v") + r"$), and the fit returns a scale length of " + S("mw.sb1.h") +
      r", so the asymmetric-drift term is dropped in every bin. The frozen output is the scored result, as the lane protocol requires. "
      r"A post hoc diagnostic (information only; the same script in a scratch copy, the fit restricted below that bin) gives a scale length of " +
      S("mw.diag.h") + r" kpc and $v_c$ = " + ", ".join(S(f"mw.diag.vc.{i}") + r" at " + S(f"mw.res.vcR.{i}") + r" kpc (frozen " + S(f"mw.sb1.vc.{i}") + ")"
                                                         for i in range(3)) +
      r". Its labels: MWB1 vector " + "; ".join(f + " " + L(f"mw.var.diag.mwb1.{f}.P2_vector") for f in FOOTS) + r"; LFL1 " +
      "; ".join(f + " " + LSB(f"mw.var.diag.lfl1.{f}.lab") + r" ($\Delta=" + S(f"mw.var.diag.lfl1.{f}.d") + "$)" for f in FOOTS) +
      r". The addendum's correction of the size: ``" + S("mw.add.defect") + r"'' A fix of the script for later releases is a departure for the owner.\par")
    # fetcher fixes, quoted from the departure files
    DP5D = "dr4_push_2026_11_05/DP5_dr4_fetchers/DEPARTURES.md"
    DP9R = "dr4_push_2026_11_05/DP9_gaia_login_hook/README.md"
    F.re("def.dp5", DP5D, r"^- \*\*(D1 \(2026-12-02[^*]*?)\*\*", role="text")
    F.re("def.dp5.body", DP5D, r"(the three A17 diagnostic tables .*?would fail at the archive)", role="text", norm=True, dotall=True)
    F.re("def.dp9", DP9R, r"(A second session found that v1's stderr status line was captured into the wrapper's .*?offline steps included\.)", role="text", norm=True, dotall=True)
    W3R = "closure_2026_12_02/DR4BLK1_bulk_transport/w3_RESULT.md"
    w(r"\textbf{Fetcher fixes.} DP5, departure " + S("def.dp5") + r": in the published DR4 data model " + S("def.dp5.body") +
      r"; fixed before any NSS file was fetched, no counted table or cut changed. DP9 (archive login): ``" + S("def.dp9") +
      r"'' Both are recorded departures; the files are in the archive.\par")

    # ================================================================ correction
    LFC = "closure_2026_12_02/DR4LFC1_lfl1_inner_reach_correction/CORRECTION.md"
    F.re("lfc.old", LFC, r'test "(cannot come\s+out for form B)"', role="text", norm=True, dotall=True)
    F.re("lfc.new", LFC, r"\*\*Corrected statement\.\*\* (.*?)(?=\n- \*\*)", role="text", norm=True, dotall=True)
    F.re("lfc.not", LFC, r"\*\*What it does not say\.\*\* (.*?)(?=\n- \*\*)", role="text", norm=True, dotall=True)
    F.re("lfc.sb", LFC, r"\*\*For the self-built curve\.\*\* (.*?)(?=\n- \*\*)", role="text", norm=True, dotall=True)
    w(r"\section{Correction to the like-for-like sentence (lane DR4LFC1)}\label{sec:lfc}")
    w(r"DR4OC1 version " + S("reg.oc12.version") + r" states that inside the sealed radial range the like-for-like test " + r"\superseded{" + S("lfc.old") + r"}. That sentence is "
      r"wrong. The correction, quoted: ``" + S("lfc.new") + r"'' What it does not say: ``" + S("lfc.not") + r"'' For the self-built curve: ``" +
      S("lfc.sb") + r"'' The registration's own text is not replaced; a new version of it would need a further word from the owner.\par")

    # ================================================================ ledger table
    LJ = json.load(open(a.ledger_json, encoding="utf-8"))
    for k in ("FILLED", "WAITING", "BY HAND", "STATUS ONLY", "PARSE FAILED", "VOCAB FAIL"):
        F.ledcount(f"led.count.{k.replace(' ', '_')}", k)
    w(r"\section{Every registered row, in ranked order (ledger DR4LED1)}\label{sec:ledger}")
    w(r"The ledger relays the scorers' own output files row by row with the frozen vocabulary; it computes no statistic and derives no label "
      r"(\texttt{ledger/LEDGER\_DR4RES1.md} in the archive holds every value). Row states: filled " + S("led.count.FILLED") + ", waiting " +
      S("led.count.WAITING") + ", by hand " + S("led.count.BY_HAND") + ", status only " + S("led.count.STATUS_ONLY") + ", parse failed " +
      S("led.count.PARSE_FAILED") + ", vocabulary failure " + S("led.count.VOCAB_FAIL") + r". Labels per footing, as printed:")
    w(r"{\scriptsize\begin{longtable}{p{0.06\linewidth}p{0.08\linewidth}p{0.30\linewidth}p{0.09\linewidth}p{0.155\linewidth}p{0.155\linewidth}}",
      r"\toprule row & family & status today & state & canonical labels & alt labels \\ \midrule\endhead")
    for r in LJ["rows"]:
        rid = r["id"]
        F.led(f"led.{rid}.state", rid, None, what="state", role="text")
        F.led(f"led.{rid}.status", rid, None, what="status", role="text")
        cells = {"canonical": [], "alt": []}
        for i, x in enumerate(r["fields"]):
            if x["role"] == "label" and x["state"] == "FILLED" and x["footing"] in cells:
                fid = f"led.{rid}.f{i}"
                F.led(fid, rid, i)
                cells[x["footing"]].append(LSB(fid) if rid in ("MW21", "MW22") or "lfl1" in x["source"] else L(fid))
        p7 = (r" \textbf{Erratum (Section~\ref{sec:erratum}): the split as printed carries no reading.}" if rid == "P7" and "v11.version" in F.d else "")
        w(tex_escape(rid) + " & " + tex_escape(r["family"]) + " & " + S(f"led.{rid}.status") + p7 + " & " + S(f"led.{rid}.state") + " & " +
          ("; ".join(cells["canonical"]) or "--") + " & " + ("; ".join(cells["alt"]) or "--") + r" \\")
    w(r"\bottomrule\end{longtable}}")

    # ================================================================ departures with the owner's words
    w(r"\section{Departures and decisions of release day, with the owner's words}\label{sec:dep}")
    w(r"Each owner decision is quoted from its file; the words are the owner's, verbatim, as the file records them.", r"\begin{itemize}")
    for p in sorted(glob.glob(os.path.join(ROOT, "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02*.md"))):
        rp = os.path.relpath(p, ROOT)
        tag = os.path.basename(p)[len("OWNER_DECISION_"):-3]
        F.re(f"dec.{tag}.title", rp, r"^# (.+)$", role="text")
        qs = [F.quote(f"dec.{tag}.q{i}", rp, i) for i in range(F.nquotes(rp))]
        if qs:
            words = ", ".join("``" + S(f"dec.{tag}.q{i}") + "''" for i in range(len(qs)))
        else:                       # no bold quote: the file's own section of the owner's words, as written there
            F.re(f"dec.{tag}.sect", rp, r"^## The owner's words[^\n]*\n\n(.*?)\n\n## ", role="quote", norm=True, dotall=True)
            words = "``" + S(f"dec.{tag}.sect") + "''"
        w(r"\item \texttt{" + tex_escape(os.path.basename(p)) + "}, headed ``" + S(f"dec.{tag}.title") + "''. Owner's words: " + words)
    APP = "dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md"
    appre = r"^Owner's words in chat, 2026-12-02[^\"\n]*?: (\"[^\"]+\"(?:, then \"[^\"]+\")?)"
    napp = F.count_re(APP, appre)
    for i in range(napp):
        F.re(f"app.q{i}", APP, appre, occ=i, role="quote")
    w(r"\item \texttt{OWNER\_APPROVAL\_DR4.md}, the approval lines dated 2026-12-02: " + "; ".join(S(f"app.q{i}") for i in range(napp)) + ".")
    w(r"\end{itemize}", r"Departure files of the lanes used today, with the heading of each item (full text in the archive):", r"\begin{itemize}")
    depfiles = ["dr4_push_2026_11_05/DP5_dr4_fetchers/DEPARTURES.md", "closure_2026_12_02/DR4BLK1_bulk_transport/DEPARTURES.md",
                "closure_2026_12_02/DR4BLK1_bulk_transport/w1_DEPARTURES.md", "closure_2026_12_02/DR4BLK1_bulk_transport/w3_DEPARTURES.md",
                "closure_2026_12_01/VET1_dr4_information_vetoes/DEPARTURES.md", "closure_2026_12_01/SPM1_sb1_dr4_pm_fetch/DEPARTURES.md",
                "closure_2026_12_01/SMF1_sb1_mwb1_measurement_file/DEPARTURES.md", "closure_2026_12_02/DR4PAR1_parallel_execution/DEPARTURES.md",
                "closure_2026_12_02/DR4SF1_needed_pairs_route/DEPARTURES.md"]
    hp = r"^(?:- \*\*|## )((?:D\d+|R-[a-z])\b[^\n]*?)(?:\*\*|$)"
    for j, p in enumerate(depfiles):
        if not F.has(p):
            w(r"\item \texttt{" + tex_escape(p) + r"}: absent at build time.")
            continue
        n = F.count_re(p, hp)
        for i in range(n):
            F.re(f"dep.{j}.h{i}", p, hp, occ=i, role="text")
        w(r"\item \texttt{" + tex_escape(p) + "}: " + ("; ".join(S(f"dep.{j}.h{i}") for i in range(n)) or "no numbered item"))
    w(r"\end{itemize}")

    # ================================================================ transport checks
    BLK = "closure_2026_12_02/DR4BLK1_bulk_transport/"
    F.re("tr.m1", BLK + "m1_RESULT.md", r"Word: \*\*(TRANSPORT IDENTICAL)\*\*", role="text")
    F.re("tr.m1ready", BLK + "m1_RESULT.md", r"^\*\*(BULK TRANSPORT READY)\*\* \(M1\)", role="text")
    F.re("tr.w1word", BLK + "w1_RESULT.md", r"^## Readiness word for W1, as frozen: \*\*(.+?)\*\*", role="text")
    F.re("tr.w1full", BLK + "w1_spotcheck_full_lead.md", r"^# (.+)$", role="text")
    F.re("tr.w3word", W3R, r"^\*\*(READY TO RUN: .*?)\*\*", role="text")
    F.re("tr.w3spot", W3R, r"The archive spot-check word is \*\*(.+?)\*\*", role="text")
    F.re("tr.m1csv", "closure_2026_12_02/DR4BLK1_bulk_transport/m1_RESULT.md", r"`sb1_pm_dr4\.csv` sha256 (\S{16})", role="hash")
    w(r"\section{Transport checks}\label{sec:transport}")
    w(r"\begin{itemize}",
      r"\item Milky Way proper motions rebuilt from ESA's bulk-download repository (DR4BLK1 M1): " + S("tr.m1ready") + "; against the archive fetch: " +
      S("tr.m1") + r" (the proper-motion file's sha256 begins " + S("tr.m1csv") + ").",
      r"\item Wide-binary base extract (W1): readiness word as frozen " + S("tr.w1word") + r"; the lead's comparison of all chunks: " + S("tr.w1full") + ".",
      r"\item Neighbour cones of cut-13 from the bulk files (W3): " + S("tr.w3word") + r"; archive spot-check word at build time: " + S("tr.w3spot") + ".",
      r"\end{itemize}")
    G3 = rel + "/G3_chunk_sha256.txt"
    n3 = F.count_re(G3, r"^(\S{64})\s+(\S+)$")
    for i in range(n3):
        F.re(f"hash.g3.{i}.h", G3, r"^(\S{16})\S{48}\s+(\S+)$", group=1, occ=i, role="hash")
        F.re(f"hash.g3.{i}.n", G3, r"^(\S{16})\S{48}\s+\S*/(\S+)$", group=2, occ=i, role="text")
    F.re("hash.pm", SPM, r"^files: sb1_pm_dr4\.csv sha256 (\S{16})", role="hash")
    F.re("hash.pm1", SPM, r"sb1_pm_dr4_single\.csv sha256 (\S{16})", role="hash")
    F.sha("hash.sb1json", "closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json")
    F.sha("hash.smf", mw + "/frozen/sb1_dr4_mwb1.json")
    for k, p in (("wbcsv", rel + "/wide_binaries_dr4.csv"), ("pairs", rel + "/pairs_dr4.csv"), ("nm", rel + "/neighbours_manifest_dr4.json")):
        if F.has(p):
            F.sha(f"hash.{k}", p)
    w(r"\textbf{Data products the results rest on (leading hex digits of each sha256; the manifest holds the full values).} "
      r"Archive extract chunks: " + ", ".join(S(f"hash.g3.{i}.n") + " " + S(f"hash.g3.{i}.h") for i in range(n3)) +
      r". Proper motions: \texttt{sb1\_pm\_dr4.csv} " + S("hash.pm") + r", single-candidate file " + S("hash.pm1") + r"; Ou+24 input catalogue " +
      S("mw.sb1.cat") + r"; SB1 curve " + S("hash.sb1json") + r"; SMF1 measurement file " + S("hash.smf") +
      "".join(r"; " + nm + " " + S(f"hash.{k}") for k, nm in (("wbcsv", "wide-binary catalogue"), ("pairs", "pair table"), ("nm", "neighbours manifest")) if f"hash.{k}" in F.d) +
      (r". The cone file and the wide-binary catalogue did not exist at build time." if "hash.wbcsv" not in F.d else ".") + r"\par")
    FRZ = "closure_2026_12_02/DR4FRZ_freeze_proof/FREEZE_PROOF.md"
    for k, lab in (("frozen", "FROZEN BEFORE RELEASE"), ("changed", "CHANGED AFTER RELEASE"), ("noorigin", "NOT ON ORIGIN"), ("mismatch", "HASH MISMATCH")):
        F.re(f"frz.{k}", FRZ, r"^\| " + lab + r"[^|]*\| (\S+) \|$", role="number")
    F.re("frz.set", FRZ, r"^## Part 1: the frozen set \((\S+) files\)", role="number")
    w(r"\textbf{Freeze proof (DR4FRZ).} Of the frozen set of " + S("frz.set") + r" files: frozen before the release " + S("frz.frozen") +
      r", changed after the release " + S("frz.changed") + r" (new files or a recorded departure, none a frozen criterion), not on origin " +
      S("frz.noorigin") + r", hash mismatch " + S("frz.mismatch") + r".\par")

    # ================================================================ figures and the post hoc section (version 2.0)
    if wb_present and not a.codepath_test:
        figure_section(F, D, a, rel)
        X.post_hoc(F, D, rel)
    # ================================================================ what is not yet known
    w(r"\section{What is not yet known}\label{sec:unknown}")
    if partial:
        w(r"\textbf{Required files missing at build time} (this build is PARTIAL and is not for deposit):", r"\begin{itemize}")
        for m in F.missing:
            w(r"\item \texttt{" + tex_escape(m["path"]) + "} (" + tex_escape(m["group"]) + ")")
        w(r"\end{itemize}")
    SEAL = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md"
    F.re("unk.window", SEAL, r"(appears on arXiv or in a refereed journal between \S+ and \S+)\.", role="text")
    VET = "closure_2026_12_01/VET1_dr4_information_vetoes/RESULT.md"
    F.re("unk.vet1", VET, r"^\*\*(readiness: .+?)\*\*", role="text")
    F.re("unk.vet1b", VET, r"(no VET1 row is\s+to be printed on DR4 yet)", role="text", norm=True, dotall=True)
    waiting = [r["id"] for r in LJ["rows"] if r["state"] == "WAITING"]
    byhand = [r["id"] for r in LJ["rows"] if r["state"] == "BY HAND"]
    pub = [r["id"] for r in LJ["rows"] if "PUBLISHED ANALYSIS" in r["status_today"]]
    w(r"\begin{itemize}",
      r"\item Rows the ledger reads WAITING: " + (", ".join(tex_escape(x) for x in waiting) or "none") + r"; rows that stay by hand: " +
      (", ".join(tex_escape(x) for x in byhand) or "none") + ".",
      r"\item Milky Way rows scored only when a published analysis exists (third-party Jeans, Oort or vertical analyses): " +
      (", ".join(tex_escape(x) for x in pub) or "none") + r". The seal's window: an analysis that " + S("unk.window") +
      r". Until it closes the P2 labels are the self-built curve's alone.",
      r"\item The information vetoes (VET1): " + S("unk.vet1") + r"; " + S("unk.vet1b") + ". VET1 has no verdict weight.",
      r"\end{itemize}")

    # ================================================================ reproduction
    w(r"\section{Reproduction}\label{sec:repro}")
    w(r"From the repository root, with no network: \texttt{python3 -I -B} \nolinkurl{closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_build.py} "
      r"(it runs the ledger filler read-only on the release folder, writes this note's source from the files on disk, compiles it and the Lean "
      r"certificate, and writes the archive and its manifest), then \texttt{DR4RES1\_audit.py}, which re-reads every number and label of this "
      r"note from its source file and compares. The archive holds the release folder's text files, the Milky Way files, the lanes of "
      r"release day, the decisions, the departure files, the ledger, this kit and the Lean outputs; the data products are listed by sha256 in "
      r"the manifest (they are ESA's files or built from them, and are not redistributed here). The Lean file \texttt{DR4RES1.lean} certifies "
      r"only the arithmetic stated here: that each label follows from its recorded numbers under the frozen rule, and the comparisons this "
      r"note writes in words. It certifies nothing about the physics or the data.\par")
    w(r"\textbf{Standing wording.} $\kappa=\tfrac12$ is fitted. Footings are never pooled. A Newton-side result for the adopted theory is "
      r"``survives''. The level and not-diagnostic labels are neither wins nor losses. The labels are the frozen scorers' own words; this note "
      r"adds no verdict word.\par")

    # ---- Milky Way Lean theorems
    lean[:0] = mw_lean(F)
    return D.lines, lean, wb_present, creators


# ---------------------------------------------------------------- figures (version 2.0)
FIG_DIR = "figures"


def figure_section(F, D, a, rel):
    S, w = D.S, D.w
    rows, src = X.make_full_figures(os.path.join(a.out_dir, FIG_DIR), F, rel, sys.modules[__name__])
    caps = {
        "fig1": r"For each footing in its own panel: the fitted value with its statistical error as printed in that footing's fit line of "
                r"\texttt{pipeline\_dr4\_fitlines.out}, and the registered values that the footing's own report lines name (as in version " + S("v11.version") + ").",
        "fig2": r"\textbf{ERRATUM (Section~\ref{sec:erratum}).} The two projections per footing as the frozen pipeline printed them, as in version " +
                S("v11.version") + r". The pipeline's classing compares angles measured from two different norths, so these values do not split "
                r"the pairs by the projected angle to the Galactic centre. \textbf{They carry no reading.} The main fit is unaffected.",
        "fig3": r"Pairs remaining after each cut of the primary build, in the order of \texttt{G8\_primary\_build.json} (logarithmic axis).",
        "fig4": r"The catalogue's own columns as distributions (as in version " + S("v11.version") + r"); nothing is fitted or drawn on the counts.",
        "fig5": r"The registered result per footing, from \texttt{outcome\_map\_dr4.json}: $\hat\gamma$ with its statistical error (circle) and its "
                r"total error including $\sigma_{\rm sys}(b)$ (square), against Newton, the Arm A anchor and the two registered exclusion edges as "
                r"the outcome map prints them. Neither edge is reached on either footing; the label is the outcome map's, explained on page one.",
        "fig6": r"Left: the registered separation bins of the report-only statistic $r_b$ (\texttt{sepbins\_dr4.json}) with their errors; nothing "
                r"is fitted on them. Middle and right, \textbf{POST HOC, information only}: the template curves lane ARA5 computed for four laws, "
                r"per footing (\texttt{closure\_2026\_12\_03/ARA5\_dr4\_shape\_test/ara5.json}); no registered weight.",
        "fig8": r"\textbf{POST HOC, information only} (lane DR4HC1): the weighted mean $r_b$ over the seven separation bins in each tercile of "
                r"the pair's larger RUWE, measured (circles, statistical errors) and for Newtonian mocks with each pair's Gaia noise (squares), "
                r"from \texttt{hc1\_results.json}. RUWE also responds to calibration effects; no registered weight.",
        "fig7": r"The ladder shifts of $\hat\gamma$ per footing, from \texttt{sigma\_sys\_dr4.json} (each rung against that file's own base fit).",
    }
    w(r"\section{Figures}\label{sec:figs}")
    w(r"Every plotted value is read by script from the file named in the caption and written to \texttt{figures/figN\_data.json} beside "
      r"the figure; the audit recomputes each with its own code.\par")
    for fp, dp in rows:
        key = re.match(r"(fig\d+)_", os.path.basename(fp)).group(1)
        w(r"\begin{figure}[!htbp]\centering", r"\includegraphics[width=\linewidth]{" + FIG_DIR + "/" + os.path.basename(fp) + "}",
          r"\caption{" + caps[key] + r"}\label{fig:" + key + "}", r"\end{figure}")
    F.figures = [dict(figure=FIG_DIR + "/" + os.path.basename(fp), data=FIG_DIR + "/" + os.path.basename(dp)) for fp, dp in rows]
    F.figure_sources = src


# ---------------------------------------------------------------- Lean
def ln(F, fid):
    v = lean_num(F.d[fid]["value"])
    return f"(/- fact {fid} -/ ({v} : ℝ))"


def mw_lean(F):
    out = []
    g, bp = ln(F, "rule.lfl1.gap"), ln(F, "rule.lfl1.both_p")
    for f in FOOTS:
        p = f"mw.lfl1.{f}.vec"
        lab = F.d[p + ".lab"]["value"]
        d = ln(F, p + ".d")
        cond = {"LEVEL": f"-{g} < {d} ∧ {d} < {g}", "FORM B PREFERRED": f"{g} ≤ {d}", "PREDICTED HALO PREFERRED": f"{d} ≤ -{g}"}.get(lab)
        if cond is None:
            raise SystemExit(f"Lean: no rule for LFL1 label {lab!r}")
        both = f"({ln(F, p + '.pF')} < {bp} ∧ {ln(F, p + '.pL')} < {bp})"
        out.append((f"lfl1_vector_{f}", f"¬ {both} ∧ {cond}", "by norm_num"))
        dec = max(len(F.d[p + x]["value"].split(".")[-1]) for x in (".best", ".cF", ".d"))
        tol = f"{1.5 * 10 ** (-dec):.{dec + 1}f}"     # three printed values, each rounded by half a unit of its last digit
        out.append((f"lfl1_vector_gap_{f}", f"|({ln(F, p + '.best')} - {ln(F, p + '.cF')}) - {d}| ≤ ({tol} : ℝ)", "by norm_num [abs_le]"))
        for q in ("P2_Vc_R0", "P2_V20"):
            s = f"mw.lfl1.{f}.{q}"
            lab = F.d[s + ".lab"]["value"]
            c, e = ln(F, "rule.lfl1.dcons"), ln(F, "rule.lfl1.dexcl")
            dF, dL = ln(F, s + ".dF"), ln(F, s + ".dL")
            fb, hl, be = f"({dF} ≤ {c} ∧ {e} ≤ {dL})", f"({dL} ≤ {c} ∧ {e} ≤ {dF})", f"({e} ≤ {dF} ∧ {e} ≤ {dL})"
            stmt = {"LEVEL": f"¬ {fb} ∧ ¬ {hl} ∧ ¬ {be}", "FORM B PREFERRED": fb, "PREDICTED HALO PREFERRED": hl, "BOTH EXCLUDED": be}.get(lab)
            if stmt is None:
                raise SystemExit(f"Lean: no rule for LFL1 scalar label {lab!r}")
            out.append((f"lfl1_{q}_{f}", stmt, "by norm_num"))
        # MWB1 vector
        v = f"mw.det.{f}.vec"
        pc, pe = ln(F, "rule.mwb1.pcons"), ln(F, "rule.mwb1.pexcl")
        pF, pR = ln(F, v + ".pF"), ln(F, v + ".pR")
        out.append((f"mwb1_vector_{f}", mwb_stmt(F.d[v + ".lab"]["value"], f"{pc} ≤ {pF}", f"{pF} < {pe}", f"{pc} ≤ {pR}", f"{pR} < {pe}"), "by norm_num"))
        # MWB1 slope and scalar rows: distance to each band, its printed value, and the label
        dc, de = ln(F, "rule.mwb1.dcons"), ln(F, "rule.mwb1.dexcl")
        for q in ("P2_slope_15_22", "P2_slope_15_27.5", "P2_V20", "P2_Vc_R0"):
            r = f"mw.det.{f}.{q}"
            m, s = ln(F, r + ".m"), ln(F, r + ".s")
            parts = []
            for band, dk in (("f", ".dF"), ("r", ".dR")):
                lo, hi = ln(F, r + f".{band}lo"), ln(F, r + f".{band}hi")
                mv, lov, hiv = (float(F.d[r + x]["value"]) for x in (".m", f".{band}lo", f".{band}hi"))
                if lov <= mv <= hiv:
                    gap = None; parts.append((f"({lo} ≤ {m} ∧ {m} ≤ {hi})", "0"))
                elif mv < lov:
                    gap = f"({lo} - {m})"; parts.append((f"{m} < {lo}", gap))
                else:
                    gap = f"({m} - {hi})"; parts.append((f"{hi} < {m}", gap))
            (cf, gf), (cr, gr) = parts
            cons = lambda gp: f"{gp} ≤ {dc} * {s}" if gp != "0" else "True"
            excl = lambda gp: f"{de} * {s} ≤ {gp}" if gp != "0" else "False"
            stmt = mwb_stmt(F.d[r + ".lab"]["value"], cons(gf), excl(gf), cons(gr), excl(gr))
            out.append((f"mwb1_{q.replace('.', 'p')}_{f}", f"{cf} ∧ {cr} ∧ ({stmt})", "by norm_num"))
            for gp, dk in ((gf, ".dF"), (gr, ".dR")):
                dv = ln(F, r + dk)
                if gp == "0":
                    out.append((f"mwb1_{q.replace('.', 'p')}_{f}{dk.replace('.', '_')}", f"{dv} = 0", "by norm_num"))
                else:
                    out.append((f"mwb1_{q.replace('.', 'p')}_{f}{dk.replace('.', '_')}", f"|{gp} - {dv} * {s}| ≤ (0.005 : ℝ) * {s}", "by norm_num [abs_le]"))
    return out


def mwb_stmt(lab, cF, eF, cR, eR):
    sup, exc, both = f"(({cF}) ∧ ({eR}))", f"(({eF}) ∧ ({cR}))", f"(({eF}) ∧ ({eR}))"
    if lab == "NOT DIAGNOSTIC":
        return f"¬ {sup} ∧ ¬ {exc} ∧ ¬ {both}"
    if lab == "FRAMEWORK-SUPPORTED":
        return sup
    if lab == "FRAMEWORK-EXCLUDED":
        return f"¬ {sup} ∧ {exc}"
    if lab == "BOTH EXCLUDED":
        return f"¬ {sup} ∧ ¬ {exc} ∧ {both}"
    raise SystemExit(f"Lean: no rule for MWB1 label {lab!r}")


def wb_rows(F, f, sysfid, lab):
    g, sf, A = ln(F, f"wb.{f}.raw.gamma"), ln(F, f"wb.{f}.raw.sigma_fit"), ln(F, f"wb.{f}.raw.anchor")
    k, N = ln(F, "wb.k"), ln(F, "rule.wb.newton")
    ss = ln(F, sysfid)
    S2 = f"({k} ^ 2 * ({sf} ^ 2 + {ss} ^ 2))"
    LF = f"({g} ≤ {A} ∧ {S2} ≤ ({A} - {g}) ^ 2)"
    SC = f"({N} ≤ {g} ∧ {S2} ≤ ({g} - {N}) ^ 2)"
    SUB = f"({g} ≤ {N} ∧ {S2} ≤ ({N} - {g}) ^ 2)"
    return {"SUB_NEWTON_NO_VERDICT": SUB, "LAW_FIRST_EXCLUDED": f"¬ {SUB} ∧ {LF} ∧ ¬ {SC}", "SCREENED_EXCLUDED": f"¬ {SUB} ∧ ¬ {LF} ∧ {SC}",
            "BOTH_EXCLUDED": f"¬ {SUB} ∧ {LF} ∧ {SC}", "UNDECIDED": f"¬ {SUB} ∧ ¬ {LF} ∧ ¬ {SC}"}.get(lab), SUB


def wb_lean(F, f):
    out = []
    g, gu = ln(F, f"wb.{f}.raw.gamma"), ln(F, "rule.wb.guard")
    b, gate = ln(F, f"wb.{f}.sysraw.b"), ln(F, f"wb.{f}.gate_ceiling")
    lab = F.d[f"wb.{f}.label"]["value"]
    _, SUB = wb_rows(F, f, f"wb.{f}.sysraw.b", "UNDECIDED")
    if lab == "GUARD_ZONE":
        stmt = f"{gu} < {g}"
    elif lab == "SUB_NEWTON_NO_VERDICT":
        stmt = f"{g} ≤ {gu} ∧ {SUB}"
    elif lab == "UNDECIDED_GATE":
        stmt = f"{g} ≤ {gu} ∧ ¬ {SUB} ∧ {gate} ≤ {b}"
    else:
        rb = F.d[f"wb.{f}.rows_b_label"]["value"] if lab == "UNDECIDED_ROBUSTNESS" else lab
        row, _ = wb_rows(F, f, f"wb.{f}.sysraw.b", rb)
        if row is None:
            raise SystemExit(f"Lean: no rule for wide-binary label {lab!r}")
        stmt = f"{g} ≤ {gu} ∧ {b} < {gate} ∧ {row}"
    out.append((f"wb_label_{f}", stmt, "by norm_num"))
    for d in ("a", "e", "g2"):
        rl = F.d.get(f"wb.{f}.rob.{d}", {}).get("value")
        if rl and rl not in ("(absent)", "MISSING") and F.d[f"wb.{f}.sysraw.{d}"]["value"] != "(absent)":
            row, _ = wb_rows(F, f, f"wb.{f}.sysraw.{d}", rl)
            if row is not None:
                out.append((f"wb_robustness_{d}_{f}", row, "by norm_num"))
    return out


def wb_lean_R(F):
    R, s = ln(F, "wb.R.rawR"), ln(F, "wb.R.rawsigma")
    km, cm, kk, kc = (ln(F, x) for x in ("rule.wb.rkill", "rule.wb.rcons", "rule.wb.rkk", "rule.wb.rkc"))
    kill = f"({km} ≤ {R} - 1 ∧ {kk} * {s} ≤ {R} - 1)"
    cons = f"(|{R} - 1| < {cm} ∧ {kc} * {s} ≤ {cm})"
    lab = F.d["wb.R.label"]["value"]
    stmt = {"KILLED": kill, "CONSISTENT": f"¬ {kill} ∧ {cons}", "UNDECIDED": f"¬ {kill} ∧ ¬ {cons}"}.get(lab)
    if stmt is None:
        raise SystemExit(f"Lean: no rule for R label {lab!r}")
    return ("wb_R_label", stmt, "by norm_num [abs_lt]")


def write_lean(path, lean, mutate, wb_present):
    ns = "DR4RES1M" if mutate else "DR4RES1"
    head = ["/-", "DR4RES1" + (" MUTATE twin: every theorem below is the negation of the certified one, with the same proof; each must fail."
                                if mutate else ": Lean certificate for the arithmetic the Gaia DR4 results note states, and nothing else."),
            "Every number is a fact read from a source file at build time by DR4RES1_generate.py (marked /- fact ID -/);",
            "DR4RES1_audit.py checks each against its source. The certificate shows that each printed label follows from its",
            "printed numbers under the frozen rule (LFL1 criteria section 3; mwb1_score.py label and scalar_label;",
            "dr4_outcome_map.py rows, label and r_label), and the comparisons the note writes in words.",
            "It certifies nothing about the physics, the data, or the scorers' code paths.",
            "Wide-binary part: " + ("included." if wb_present else "NOT GENERATED (its result files did not exist at build time)."),
            "kappa = 1/2 FITTED; footings never pooled. Adopts nothing.", "-/", "import Mathlib", "", f"namespace {ns}", ""]
    body = []
    for name, stmt, proof in lean:
        st = f"¬ ({stmt})" if mutate else stmt
        body += [f"theorem {name} :", f"    {st} := {proof}", ""]
    open(path, "w", encoding="utf-8").write("\n".join(head + body + [f"end {ns}", ""]))


# ---------------------------------------------------------------- tex + zenodo
PREAMBLE = r"""%% DR4RES1: the Gaia DR4 results note. GENERATED by DR4RES1_generate.py from the files on disk; do not edit by hand.
%% \src{fact id}{value} and \lab{fact id}{label} mark every number, quote and label read from a source file
%% (DR4RES1_facts.json); DR4RES1_audit.py re-reads each from its source and compares.
\documentclass[10pt]{article}
\usepackage[margin=0.85in]{geometry}
\usepackage{amsmath,amssymb}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\usepackage{microtype}
\usepackage{booktabs,array,longtable}
\usepackage{enumitem}
\usepackage{xcolor}
\usepackage{graphicx}
\usepackage[hidelinks]{hyperref}
\hypersetup{pdftitle={Gaia DR4 Scored as Registered: Wide Binaries and the Milky Way}}
\setlist{nosep,leftmargin=1.3em}
\setlength{\parskip}{3pt}\setlength{\parindent}{0pt}
\sloppy
\newcommand{\src}[2]{#2}
\newcommand{\lab}[2]{\textbf{#2}}
\newcommand{\labsb}[2]{\textbf{#2} (self-built only)}
\newcommand{\superseded}[1]{``#1'' (superseded, Section~\ref{sec:lfc})}
\newcommand{\partialbanner}[1]{\begin{center}\fcolorbox{red}{white}{\parbox{0.9\linewidth}{\centering\textcolor{red}{\bfseries PARTIAL BUILD --- NOT FOR DEPOSIT.}\\ Required result files missing at build time: #1. They are listed in Section~\ref{sec:unknown}. Nothing below states a result that depends on them.}}\end{center}}
\newcommand{\codepathbanner}{\begin{center}\fcolorbox{red}{white}{\parbox{0.9\linewidth}{\centering\textcolor{red}{\bfseries CODE-PATH TEST, NON-SCORING: not data, not a result.}}}\end{center}}
\begin{document}
"""


def zenodo(F, creators, wb_present, partial):
    def t(fid):
        return F.d[fid]["value"]
    rows5 = ("P2_vector", "P2_slope_15_22", "P2_slope_15_27.5", "P2_V20", "P2_Vc_R0")

    def mwb_f(f):
        labs = [t(f"mw.mwb1.{f}.common.{q}") for q in rows5]
        return (f"{f}: every sealed row {labs[0]}" if len(set(labs)) == 1 else
                f"{f}: " + ", ".join(f"{q} {l}" for q, l in zip(rows5, labs)))
    mwb = "; ".join(mwb_f(f) for f in FOOTS)
    lfl = "; ".join(f"{f}: vector {t(f'mw.lfl1.{f}.common.vector')} (self-built only; chi-squared {t(f'mw.lfl1.{f}.vec.cF')} for the theory, "
                    f"{t(f'mw.lfl1.{f}.vec.best')} for the best halo predicted in advance, gap {t(f'mw.lfl1.{f}.vec.d')})" for f in FOOTS)
    if wb_present:
        wb = "Wide binaries, the frozen outcome map's label per footing: " + "; ".join(f"{f}: {t(f'wb.{f}.label')} ({t(f'wb.{f}.words')})" for f in FOOTS) + \
             f". R for the stiffness construction: the outcome map's word {t('wb.R.label')}" + \
             (f", CFG816's own label {t('wb.cfg816.label')}" if "wb.cfg816.label" in F.d else "") + "."
    else:
        wb = "Wide binaries: WAITING, the result files did not exist at build time; nothing about them is stated."
    desc = ("<p><b>" + ("PARTIAL BUILD, NOT FOR DEPOSIT. " if partial else "") +
            "The Gaia DR4 results of this record, scored by the frozen scorers registered before the data (ESA released DR4 on 2026-12-02). "
            "AI-assisted research programme; not peer reviewed; not reproduced by any outside group. kappa = 1/2 is fitted; the two footings are "
            "never pooled; the theory is not closed; nothing here says the data favour this framework.</b></p>"
            f"<p>{wb}</p>"
            "<p>Milky Way, Gaia DR4 self-built curve (self-built only; not independent of the theory's author). Sealed scorer: " + mwb +
            ". Like-for-like scorer against the halo predicted in advance, prediction against prediction: " + lfl + ". " + t("mw.add.params") + " " +
            t("mw.add.steeper") + "</p><p>The note also carries the registered rows of the ledger, the departures of release day with the owner's "
            "words, the transport checks, the defect found in the curve script's scale-length fit on DR4, the correction to the registration's "
            "sentence on what the like-for-like test can read inside the sealed radial range, what is not yet known, and a Lean certificate of the arithmetic it "
            "states. Files: the note (PDF) and an archive of the result files, lanes, decisions and kit, with the sha256 of every data product.</p>" +
            ("<p><b>Erratum to the previous version (early note with figures):</b> the frozen pipeline's proj-PARALLEL, proj-PERPENDICULAR and "
             "[aniso] lines compare a position angle measured from celestial north with a bearing measured from Galactic north, so they do not "
             "split the pairs by the projected angle to the Galactic centre; the projections figure of that version showed those lines as printed; "
             "they carry no reading, and any earlier statement that the split's sign matched the pre-declared one is withdrawn. The main fit does "
             "not use orientation and is unaffected.</p><p>A separate section, POST HOC, INFORMATION ONLY, reports lanes run after the registered "
             "chain (the history of every past DR4 prediction, the shape across separation, the excess by mass, the direction-split null); they "
             "carry no registered weight and change no label. Both earlier versions of this record stay in it.</p>" if wb_present else ""))
    rel = [{"identifier": t(f"reg.{k}.doi"), "relation": "references", "resource_type": "publication-workingpaper"}
           for k in ("rec11", "rec10", "oc12", "oc11", "oc10", "sbp12")]
    LP = "closure_2026_11_28/LFL1_like_for_like_milky_way/DR4OC1_v1_2.zenodo.json"
    base = json.load(open(os.path.join(ROOT, LP)))["metadata"]
    meta = dict(upload_type="publication", publication_type="workingpaper", language="eng",
                title=("[PARTIAL BUILD, NOT FOR DEPOSIT] " if partial else "") + "Gaia DR4 Scored as Registered: Wide Binaries and the Milky Way Against Rows Fixed Before the Data",
                version="2.0 (full results)", creators=creators, description=desc, keywords=base["keywords"], license=base["license"], related_identifiers=rel)
    return {"metadata": meta, "built_from": {"creators_keywords_license": LP, "partial": partial}}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ledger-json", required=True)
    ap.add_argument("--missing-json", required=True)
    ap.add_argument("--build-utc", required=True)
    ap.add_argument("--release-dir", default=REQ["release_dir"])
    ap.add_argument("--r-json", default="campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json")
    ap.add_argument("--out-dir", default=HERE)
    ap.add_argument("--codepath-test", action="store_true")
    a = ap.parse_args()
    missing = json.load(open(a.missing_json))
    F = Facts(a.ledger_json, missing)
    try:
        lines, lean, wb_present, creators = build_facts_and_tex(a, F)
    except Missing as e:
        print(f"GENERATOR: a source the note needs is missing or does not match its recipe: {e}")
        return 1
    partial = len(missing) > 0
    tex = PREAMBLE + "\n".join(lines) + "\n\\end{document}\n"
    open(os.path.join(a.out_dir, TEX_NAME), "w", encoding="utf-8").write(tex)
    write_lean(os.path.join(a.out_dir, "DR4RES1.lean"), lean, False, wb_present)
    write_lean(os.path.join(a.out_dir, "DR4RES1_MUTATE.lean"), lean, True, wb_present)
    json.dump(zenodo(F, creators, wb_present, partial), open(os.path.join(a.out_dir, "DR4RES1.zenodo.json"), "w"), indent=1, ensure_ascii=False)
    json.dump(dict(lane="DR4RES1", build_utc=a.build_utc, release_dir=a.release_dir, r_json=a.r_json, ledger_json=os.path.relpath(a.ledger_json, a.out_dir),
                   wide_binaries_present=wb_present, partial=partial, codepath_test=a.codepath_test,
                   lean_theorems=[n for n, _, _ in lean], figures=getattr(F, "figures", []), figure_sources=getattr(F, "figure_sources", {}),
                   facts=list(F.d.values())),
              open(os.path.join(a.out_dir, "DR4RES1_facts.json"), "w"), indent=1, ensure_ascii=False)
    print(f"GENERATOR: {len(F.d)} facts; {len(lean)} Lean theorems; wide-binary part {'included' if wb_present else 'WAITING'}; "
          f"{'PARTIAL' if partial else 'complete'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
