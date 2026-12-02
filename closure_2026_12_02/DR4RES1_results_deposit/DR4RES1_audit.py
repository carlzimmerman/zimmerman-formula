#!/usr/bin/env python3
"""DR4RES1 audit: checks the built Gaia DR4 results deposit against its sources. Imports no module of the kit or of
the record; its re-reading code is written separately from DR4RES1_generate.py. Standard library only; sockets off.

  python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_audit.py [--tex PATH] [--final]

Checks (each prints PASS or FAIL with the reasons):
  C1  the ledger is reproducible: ledger_fill.py, rerun read-only into a temporary folder with the recorded arguments,
      writes a JSON identical to the kit's ledger
  C2  every fact of DR4RES1_facts.json is re-read from its source file by this script's own code and equals its value
  C3  every \\src / \\lab / \\labsb value in the .tex equals the escaped re-read value of its fact
  C4  every label is in the frozen vocabulary of ledger_spec.json
  C5  every like-for-like (LFL1) label carries "self-built only" (\\labsb), and no other label does
  C6  no hand-typed number: outside the fact macros the body has no numeric token except identifiers and dates
  C7  forbidden wording: "confirmed" for the theory, "proves", "cannot come out for form B" (outside \\superseded),
      a pooled footing, and verdict words of the note's own outside the frozen labels (body and Zenodo description)
  C8  no home path, e-mail address, token-like string or personal communication in the .tex, facts, Zenodo metadata,
      manifest, compile outputs or any archive member
  C9  archive: the zip is the manifest's; every member's sha256 equals the manifest's and the file on disk now
  C10 the PARTIAL mark is on the first page (and in the manifest status and the Zenodo title) exactly when a required
      file of DR4RES1_required.json is missing now, and the missing lists agree
  C11 Lean: every marked literal equals its fact; no unmarked number except structural ones; the certificate compiled
      (exit 0) and is the file compiled; every theorem of the twin fails
  C12 the PDF is the one built from this .tex
  C13 Zenodo metadata: creators, licence and keywords exactly as DR4OC1 v1.2's; every registration DOI cited
  C14 consistency: MWB1's labels in the detail file equal the scorer's printed labels; the variants' Lean-free checks
  --final adds: status FINAL, no required file missing, every archive member equal to the committed copy at HEAD.
Last line: AUDIT: PASS (...) or AUDIT: FAIL (...); exit 0 or 1.
kappa = 1/2 FITTED; footings never pooled.
"""
import socket


def _no_network(*a, **k):
    raise RuntimeError("DR4RES1 audit: network disabled")


socket.socket = _no_network
socket.create_connection = _no_network
socket.getaddrinfo = _no_network

import argparse, hashlib, io, json, os, re, shutil, subprocess, sys, tempfile, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
HOME = os.path.expanduser("~")
TEXN = "DR4RES1_gaia_dr4_results_2026.tex"
RESULTS = []


def check(name, problems, detail=""):
    ok = not problems
    RESULTS.append((name, ok))
    print(f"{'PASS' if ok else 'FAIL'} {name}{(': ' + detail) if detail else ''}")
    for p in problems[:25]:
        print(f"     - {p}")
    if len(problems) > 25:
        print(f"     ... and {len(problems) - 25} more")


def rd(rel):
    return open(os.path.normpath(os.path.join(ROOT, rel)), encoding="utf-8", errors="replace").read()


# ------------------------------------------------------------ escaping, written for the audit
ESC = {"\\": "\\textbackslash{}", "&": "\\&", "%": "\\%", "$": "\\$", "#": "\\#", "_": "\\_", "{": "\\{", "}": "\\}",
       "~": "\\textasciitilde{}", "^": "\\textasciicircum{}", "<": "\\textless{}", ">": "\\textgreater{}", "|": "\\textbar{}",
       "\u2014": "---", "\u2013": "--", "\u2019": "'", "\u2018": "`", "\u201c": "``", "\u201d": "''",
       "\u2265": "\\ensuremath{\\geq}", "\u2264": "\\ensuremath{\\leq}", "\u03c3": "\\ensuremath{\\sigma}", "\u03b3": "\\ensuremath{\\gamma}",
       "\u0394": "\\ensuremath{\\Delta}", "\u00d7": "\\ensuremath{\\times}", "\u00b1": "\\ensuremath{\\pm}", "\u03ba": "\\ensuremath{\\kappa}",
       "\u2192": "\\ensuremath{\\rightarrow}", "\u0302": "", "\u2026": "\\ldots{}", "\u2211": "\\ensuremath{\\Sigma}", "\u03a3": "\\ensuremath{\\Sigma}", "\u00a0": " "}


def esc(s):
    return "".join(ESC.get(c, c if ord(c) <= 126 else "?") for c in s)


# ------------------------------------------------------------ re-reading facts (independent of the generator)
def as_text(v, fmt):
    if v is None:
        return "(absent)"
    if v is True or v is False:
        return "true" if v else "false"
    if isinstance(v, (int, float)) and fmt:
        return ("{:" + fmt + "}").format(v)
    if isinstance(v, (dict, list)):
        return json.dumps(v, sort_keys=True)
    return str(v)


def ledger_text(v):
    if isinstance(v, str):
        return v
    if isinstance(v, list):
        return "; ".join(ledger_text(x) for x in v)
    if isinstance(v, dict):
        if "value" in v and set(v.keys()).issubset({"value", "analysis"}):
            return ledger_text(v["value"])
        return "; ".join(k + ": " + ledger_text(x) for k, x in v.items())
    return "(none)" if v is None else str(v)


def walk(obj, keys, optional=False):
    for k in keys:
        if isinstance(obj, dict) and k in obj:
            obj = obj[k]
        elif isinstance(obj, list) and isinstance(k, int) and 0 <= k < len(obj):
            obj = obj[k]
        elif optional:
            return None
        else:
            raise KeyError(str(keys))
    return obj


def reread(f, values, ledger, missing_now):
    k = f["kind"]
    if k == "re":
        text = rd(f["src"])
        for st, en in f["within"]:
            m = re.search(st, text, re.M)
            if m is None:
                raise KeyError("within " + st)
            text = text[m.end():]
            if en:
                m2 = re.search(en, text, re.M)
                if m2 is not None:
                    text = text[:m2.start()]
        fl = re.M | (re.S if f["dotall"] else 0)
        hits = [m for m in re.finditer(f["pattern"], text, fl)]
        v = hits[f["occ"]].group(f["group"])
        return " ".join(v.split()) if f["norm"] else v
    if k == "json":
        return as_text(walk(json.loads(rd(f["src"])), f["keys"], f["optional"]), f["fmt"])
    if k == "rejson":
        hits = list(re.finditer(f["pattern"], rd(f["src"]), re.M))
        return as_text(walk(json.loads(hits[f["occ"]].group(f["group"])), f["keys"]), None)
    if k == "jsonclean":
        txt = "\n".join(l for l in rd(f["src"]).splitlines() if not l.startswith("DP9:"))
        return as_text(walk(json.loads(txt), f["keys"]), None)
    if k == "glob":
        import glob as _g
        return "\n".join(sorted(os.path.relpath(p, ROOT) for p in _g.glob(os.path.join(ROOT, f["pattern"]))))
    if k == "csvrows":
        n = 0
        for i, line in enumerate(open(os.path.normpath(os.path.join(ROOT, f["src"])), "rb")):
            if i > 0 and len(line.strip()) > 0:
                n += 1
        return str(n)
    if k == "calc":
        x = [float(values[a]) for a in f["args"]]
        if f["op"] == "sub":
            r = x[0] - x[1]
        elif f["op"] == "band_dist":
            m, s, lo, hi = x
            r = 0.0 if (m >= lo and m <= hi) else min(abs(m - lo), abs(m - hi)) / s
        else:
            raise KeyError(f["op"])
        return ("{:" + f["fmt"] + "}").format(r)
    if k == "sha256":
        h = hashlib.sha256(open(os.path.normpath(os.path.join(ROOT, f["src"])), "rb").read()).hexdigest()
        return h[:f["n"]]
    if k == "quote":
        q = re.findall(r'\*\*"(.+?)"\*\*', rd(f["src"]), re.S)[f["occ"]]
        return " ".join(q.split())
    if k == "ledger":
        row = [r for r in ledger["rows"] if r["id"] == f["row"]][0]
        if f["what"] == "state":
            return row["state"]
        if f["what"] == "status":
            return row["status_today"]
        return ledger_text(row["fields"][f["idx"]]["value"])
    if k == "ledger_count":
        return str(ledger["counts"][f["key"]])
    if k == "missing_count":
        return str(len(missing_now))
    raise KeyError("unknown kind " + k)


# ------------------------------------------------------------ tex parsing
def macros(tex, names=("src", "lab", "labsb")):
    """[(name, id, raw value, start, end)] with brace matching that honours backslash escapes."""
    out = []
    for m in re.finditer(r"\\(" + "|".join(names) + r")\{([^{}]*)\}\{", tex):
        i, depth = m.end(), 1
        while i < len(tex) and depth:
            c = tex[i]
            if c == "\\":
                i += 2
                continue
            depth += (c == "{") - (c == "}")
            i += 1
        out.append((m.group(1), m.group(2), tex[m.end():i - 1], m.start(), i))
    return out


def group_after(tex, start):
    """content of the {...} group beginning at tex[start] == '{'"""
    i, depth = start + 1, 1
    while i < len(tex) and depth:
        c = tex[i]
        if c == "\\":
            i += 2
            continue
        depth += (c == "{") - (c == "}")
        i += 1
    return tex[start + 1:i - 1], i


def strip_macros(tex, keep_values):
    """the body with every fact macro replaced by its value (keep_values) or by a placeholder."""
    out, last = [], 0
    for name, fid, val, s, e in sorted(macros(tex), key=lambda x: x[3]):
        if s < last:
            continue
        out.append(tex[last:s])
        out.append(val if keep_values else " FACT ")
        last = e
    out.append(tex[last:])
    return "".join(out)


def required_missing_now(req):
    out = []
    for r in req["required"]:
        w = r.get("when")
        if w:
            p = os.path.join(ROOT, w["file"])
            if not os.path.isfile(p) or not open(p, errors="replace").read().startswith(w["starts_with"]):
                continue
        if not os.path.isfile(os.path.join(ROOT, r["path"])):
            out.append(r["path"])
    return out


HOME_RE = re.compile(r"/(?:Users|home)/[A-Za-z0-9._-]+")
MAIL_RE = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+\.[A-Za-z0-9.-]*[A-Za-z]{2,}")
TOK_RE = re.compile(r"(?<![A-Za-z0-9])(?=[A-Za-z0-9]*[A-Z])(?=[A-Za-z0-9]*[a-z])(?=[A-Za-z0-9]*[0-9])[A-Za-z0-9]{30,}(?![A-Za-z0-9])")
PERSONAL_RE = re.compile(r"(?im)^\s*(dear \w+|hi \w+,|hello \w+,|best regards|kind regards|sent from my)|\bphone:")


def leak_problems(name, text):
    p = []
    if HOME_RE.search(text) or HOME in text or ROOT in text:
        p.append(f"{name}: home-directory path")
    if MAIL_RE.search(text):
        p.append(f"{name}: e-mail address {MAIL_RE.search(text).group(0)!r}")
    t = TOK_RE.search(text)
    if t or ("ZENODO_ACCESS_" + "TOKEN=") in text or re.search(r"Bearer [A-Za-z0-9]{8,}", text):
        p.append(f"{name}: token-like string")
    if PERSONAL_RE.search(text):
        p.append(f"{name}: looks like a personal communication ({PERSONAL_RE.search(text).group(0)!r})")
    return p


FORBID = [(re.compile(r"(?i)(?<!not )(?<!never )\bconfirm(ed|s|ation)?\b"), "'confirmed' (only 'not confirmed' is allowed)"),
          (re.compile(r"(?i)\bprove[sn]?\b"), "'proves'"),
          (re.compile(r"(?i)\bpool(ed|ing|s)?\b"), "pooled footing"),
          (re.compile(r"(?i)footings? combined|combined footings?|average of the (two )?footings|both footings together"), "pooled footing")]
LFC_RE = re.compile(r"(?i)cannot\s+come\s+out\s+for\s+form\s+B")
OWN_VERDICT = re.compile(r"(?i)\b(wins?|winning|loses|losing|lost|falsif\w*|ruled out|rules out|vindicat\w*|validat\w*|success\w*|"
                         r"refut\w*|decisive\w*|breakthrough|disfavou?r\w*|supports? the|evidence (for|against)|kills?|killed)\b")


def forbidden(text, where, own_text=None, vocab_caps=()):
    p = []
    for rx, what in FORBID:
        for m in rx.finditer(text):
            if what == "pooled footing" and m.group(0).lower().startswith("pool"):
                around = text[max(0, m.start() - 60):m.end() + 60].lower()
                if "footing" not in around or re.search(r"\b(never|not|nothing)\b", text[max(0, m.start() - 30):m.start()].lower()):
                    continue                   # "pool" of candidates, or a negated pooling of footings
            p.append(f"{where}: {what}: ...{text[max(0, m.start() - 30):m.end() + 10]!r}")
    if LFC_RE.search(text):
        p.append(f"{where}: the superseded sentence outside \\superseded")
    if own_text is not None:
        allowed = own_text.replace("says the data favour this framework", "").replace("are neither wins nor losses", "")
        for m in OWN_VERDICT.finditer(allowed):
            p.append(f"{where}: verdict word of the note's own: {m.group(0)!r}")
        for w in vocab_caps:
            if re.search(r"(?<![A-Za-z_])" + re.escape(w) + r"(?![A-Za-z_])", allowed):
                p.append(f"{where}: frozen label word {w!r} written outside a label macro")
        if re.search(r"(?i)\bfavou?r", allowed):
            p.append(f"{where}: 'favour' outside the standing sentence")
    return p


FIG_NAMES = ("fig1_fit_per_footing", "fig2_projections", "fig3_cut_flow", "fig4_catalogue", "fig5_registered_label",
             "fig6_separation_bins", "fig7_ladder_shifts", "fig8_ruwe_terciles")
WORDING = re.compile(r"(?i)\b(confirm\w*|support\w*|favou?r\w*|disfavou?r\w*|rul(?:e|es|ed|ing) out)\b")
WORDING_OK = ("nothing here says the data favour this framework", "nothing here says the data favour the framework",
              "a newton-side result for the adopted theory is ``survives''", "never ``confirmed''", "v3s survives (not confirmed)")


def recompute_full_figures(fig_dir, data):
    """figures 5-7 recomputed from the JSON files with this audit's own code; figures 1-4 by the early audit's code."""
    rel = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
    out = {}
    om = json.loads(rd(rel + "/outcome_map_dr4.json"))
    newton = float(re.search(r"(?m)^NEWTON = (\S+)", rd("dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py")).group(1))
    p5 = {}
    for f in ("canonical", "alt"):
        r = om["footings"][f]
        p5[f] = {"gamma": r["gamma"], "sigma_fit": r["sigma_fit"], "sigma_b": r["sigma_b"],
                 "lines": [{"name": "Newton", "value": newton}, {"name": "Arm A anchor", "value": r["anchor"]},
                           {"name": "screened-excluded edge", "value": r["edge_screened_excluded_if_ge"]},
                           {"name": "law-first-excluded edge", "value": r["edge_law_first_excluded_if_le"]}]}
    out["fig5"] = p5
    sep = json.loads(rd(rel + "/sepbins_dr4.json"))
    ara = json.loads(rd("closure_2026_12_03/ARA5_dr4_shape_test/ara5.json"))
    bins = [{"lo": r["lo"], "hi": r["hi"], "r_b": r["ratio"], "err": r["sig_med"], "n": r["n"]} for r in sep["rows"]]
    tm = {}
    for f in ("canonical", "alt"):
        tm[f] = {}
        for m in ("M1_ArmA", "M2_iso", "M3a_best", "M5_MG_1.137"):
            key = m if m != "M3a_best" else "M3a_rs" + ("%g" % ara["tables"][f]["M3a_best"]["rs_best"])
            tm[f][m] = ara["tables"][f][key]["rb"]
    out["fig6"] = {"bins": bins, "bin_mid": [(b["lo"] * b["hi"]) ** 0.5 for b in bins], "post_hoc_templates": tm}
    ss = json.loads(rd(rel + "/sigma_sys_dr4.json"))
    hj = json.loads(rd("closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/hc1_results.json"))
    out["fig8"] = {"edges": hj["meta"]["ruwe_terciles"],
                   "terciles": [{"tercile": i + 1, "n": hj["table"][k]["n"], "measured": hj["table"][k]["meas"], "err": hj["table"][k]["err"],
                                 "newton_noise": hj["table"][k]["pred"]} for i, k in enumerate(("h2_t1", "h2_t2", "h2_t3"))]}
    out["fig7"] = {f: {"shifts": {k: ss[f]["shifts"][k] for k in sorted(ss[f]["shifts"])}, "base_gamma": ss[f]["base_gamma"]} for f in ("canonical", "alt")}
    return out


def c15(facts, body, fig_dir):
    pr = []
    figs = facts.get("figures") or []
    if [os.path.basename(x["figure"])[:-4] for x in figs] != list(FIG_NAMES):
        pr.append(f"the facts file's figure list is {[x['figure'] for x in figs]}")
    data = {}
    for x in figs:
        fp, dp = os.path.join(fig_dir, os.path.basename(x["figure"])), os.path.join(fig_dir, os.path.basename(x["data"]))
        key = os.path.basename(dp).split("_")[0]
        if not os.path.isfile(fp) or not os.path.isfile(dp):
            pr.append(f"{x['figure']}: figure or data file missing"); continue
        d = json.load(open(dp, encoding="utf-8"))
        data[key] = d
        if hashlib.sha256(open(fp, "rb").read()).hexdigest() != d["figure_sha256"]:
            pr.append(f"{key}: the data file's figure sha256 is not the figure's")
        for s_ in d["sources"]:
            if hashlib.sha256(open(os.path.join(ROOT, s_["file"]), "rb").read()).hexdigest() != s_["sha256"]:
                pr.append(f"{key}: source {s_['file']} changed since the figure was made")
        if ("\\includegraphics[width=\\linewidth]{" + x["figure"] + "}") not in body:
            pr.append(f"{x['figure']} is not included in the note")
    try:
        import importlib.util as _iu
        _sp = _iu.spec_from_file_location("dr4res1earlyaudit", os.path.join(HERE, "DR4RES1_early_audit.py"))
        EA = _iu.module_from_spec(_sp)
        _sp.loader.exec_module(EA)
        want = EA.recompute_figures(facts["figure_sources"], data)
        want.update(recompute_full_figures(fig_dir, data))
    except Exception as e:
        pr.append(f"cannot recompute the figures ({type(e).__name__} {e})")
        want = {}
    for key, w_ in sorted(want.items()):
        got = data.get(key, {}).get("plotted")
        if json.dumps(got, sort_keys=True) != json.dumps(w_, sort_keys=True):
            pr.append(f"{key}: a plotted value differs from the recomputed value (data file vs sources)")
    m = re.search(r"\\caption\{([^\n]*)\}\\label\{fig:fig2\}", body)
    if not m or "ERRATUM" not in m.group(1) or "carry no reading" not in m.group(1):
        pr.append("Figure 2's caption does not carry the erratum")
    m = re.search(r"\\caption\{([^\n]*)\}\\label\{fig:fig6\}", body)
    if not m or "POST HOC" not in m.group(1):
        pr.append("Figure 6's caption does not mark its template panels post hoc")
    pdftotext = shutil.which("pdftotext")
    for key, d in sorted(data.items()):
        txt = " ".join(d.get("texts", []))
        if pdftotext:
            txt += " " + subprocess.run([pdftotext, os.path.join(fig_dir, d["figure"]), "-"], capture_output=True, text=True).stdout
        for mm in WORDING.finditer(txt):
            pr.append(f"{key}: word {mm.group(0)!r} in the figure's text")
    check("C15 figures: every plotted value recomputed from its source by the audit's own code; files as recorded; captions; figure text", pr,
          f"{len(data)} figures" + ("" if pdftotext else "; pdftotext not found"))


def c16(body, fresh, zen, roles):
    """the note's own text and the facts it quotes, with two exemptions: the frozen scorers' labels (lab, labsb macros; their
    words are the registered vocabulary, printed as the scorers print them) and the owner's quoted words (facts of role
    'quote', and the decision files' own headings, ids dec.*: verbatim from the decision files)."""
    pr = []
    keep = []
    last = 0
    for name, fid, val, s_, e_ in sorted(macros(body), key=lambda x: x[3]):
        if s_ < last:
            continue
        keep.append(body[last:s_])
        keep.append(" LABEL " if name in ("lab", "labsb") else (" OWNERQUOTE " if roles.get(fid) == "quote" or fid.startswith("dec.") else val))
        last = e_
    keep.append(body[last:])
    rendered = "".join(keep)
    low = " ".join(rendered.split()).lower()
    for ok in WORDING_OK:
        low = low.replace(ok, " ")
    for mm in WORDING.finditer(low):
        pr.append(f"note: {mm.group(0)!r}: ...{low[max(0, mm.start() - 60):mm.end() + 30]!r}")
    dlow = re.sub(r"<[^>]+>", " ", zen["metadata"]["description"]).lower()
    for ok in WORDING_OK:
        dlow = dlow.replace(ok, " ")
    for mm in WORDING.finditer(dlow):
        pr.append(f"Zenodo description: {mm.group(0)!r}")
    ph = re.search(r"\\section\{POST HOC, INFORMATION ONLY\}(.*?)\\section\{", body, re.S)
    if not ph:
        pr.append("no section headed POST HOC, INFORMATION ONLY")
    else:
        items = ph.group(1).split("\\item ")[1:]
        if len(items) < 6:
            pr.append(f"the post hoc section has {len(items)} items")
        for it in items:
            if "post hoc" not in it.lower():
                pr.append(f"a post hoc item does not say it is post hoc: {it[:80]!r}")
        outside = body.replace(ph.group(0), "")
        for lane in ("ARA5", "AST1", "DR4NZ1", "DR4HIS1", "DR4HC1"):
            for mm in re.finditer(lane, outside):
                ctx = outside[max(0, mm.start() - 400):mm.end() + 400].lower()
                if "post hoc" not in ctx:
                    pr.append(f"{lane} named outside the post hoc section without 'post hoc' beside it")
    for mm in re.finditer(r"(?i)(caused by (unseen )?(close )?companions|companions cause|gravity is newtonian|newtonian gravity holds)", low):
        pr.append(f"a causal or theory sentence: {mm.group(0)!r}")
    for mm in re.finditer(r"\bARA[1-46]\b", rendered):
        pr.append(f"a theory-construction lane is named: {mm.group(0)}")
    n = len(re.findall(r"\\src\{ps\.und\.om\}", body))
    if n != 1:
        pr.append(f"the outcome map's UNDECIDED sentence appears {n} times (once required)")
    first = body.split("\\section{", 1)[0]
    for f in ("canonical", "alt"):
        for k in ("gamma", "sigma_fit", "sys.b", "sigma_b"):
            if "\\src{wb." + f + "." + k + "}" not in first:
                pr.append(f"page one lacks {f} {k}")
        if "\\lab{wb." + f + ".label}" not in first:
            pr.append(f"page one lacks the {f} label")
    er = re.search(r"\\section\{ERRATUM[^}]*\}(.*?)\\section\{", body, re.S)
    if not er or "carry no reading" not in er.group(1) or "withdrawn" not in er.group(1) or "unaffected" not in er.group(1):
        pr.append("the erratum section is missing or lacks 'carry no reading', 'withdrawn' or 'unaffected'")
    if body.find("\\section{ERRATUM") > body.find("\\section{Wide binaries"):
        pr.append("the erratum is not stated before the wide-binary detail")
    check("C16 wording: no confirm / support / favour / rule-out sentence; post hoc items marked; UNDECIDED explained once; page one; erratum", pr)


def main():
    if "--early-note" in sys.argv:                 # the early note has its own audit (DR4RES1_early_audit.py)
        rest = [x for x in sys.argv[1:] if x != "--early-note"]
        return subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "DR4RES1_early_audit.py")] + rest, cwd=ROOT).returncode
    ap = argparse.ArgumentParser()
    ap.add_argument("--tex", default=os.path.join(HERE, TEXN))
    ap.add_argument("--final", action="store_true")
    ap.add_argument("--fig-dir", default=os.path.join(HERE, "figures"), help="twin T4 only: a scratch copy of the figures folder")
    a = ap.parse_args()
    facts = json.load(open(os.path.join(HERE, "DR4RES1_facts.json"), encoding="utf-8"))
    man = json.load(open(os.path.join(HERE, "DR4RES1_archive_manifest.json")))
    req = json.load(open(os.path.join(HERE, "DR4RES1_required.json")))
    spec = json.load(open(os.path.join(ROOT, "closure_2026_12_02/DR4LED1_result_ledger/ledger_spec.json"), encoding="utf-8"))
    kit_ledger_path = os.path.join(HERE, "ledger", "LEDGER_DR4RES1.json")
    ledger = json.load(open(kit_ledger_path, encoding="utf-8"))
    tex = open(a.tex, encoding="utf-8").read()
    body = tex.split("\\begin{document}", 1)[1]
    missing_now = required_missing_now(req)
    print(f"DR4RES1 audit of {os.path.relpath(a.tex, ROOT) if a.tex.startswith(ROOT) else '<scratch copy>/' + os.path.basename(a.tex)}; "
          f"{len(facts['facts'])} facts; manifest status {man['status']}")

    # C1 ledger reproducible
    tmp = tempfile.mkdtemp(prefix="dr4res1_audit_")
    try:
        args = list(man["ledger_args"])
        args[args.index("--out-dir") + 1] = tmp
        r = subprocess.run([sys.executable, "-I", "-B", os.path.join(ROOT, "closure_2026_12_02/DR4LED1_result_ledger/ledger_fill.py")] + args,
                           cwd=ROOT, capture_output=True, text=True)
        fresh = open(os.path.join(tmp, "LEDGER_DR4RES1.json"), encoding="utf-8").read() if os.path.isfile(os.path.join(tmp, "LEDGER_DR4RES1.json")) else ""
        kit = open(kit_ledger_path, encoding="utf-8").read()
        fresh_n = fresh.replace(os.path.realpath(tmp), "<OUT>").replace(tmp, "<OUT>")
        kit_n = kit.replace(os.path.relpath(os.path.join(HERE, "ledger"), ROOT), "<OUT>")
        pr = [] if (r.returncode == 0 and json.loads(re.sub(r'"<outside the repo>/[^"]*"', '"<OUT>"', fresh_n) or "null") ==
                    json.loads(re.sub(r'"<outside the repo>/[^"]*"', '"<OUT>"', kit_n))) else [f"rerun exit {r.returncode}; JSON differs from the kit's ledger"]
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    check("C1 ledger reproducible (ledger_fill.py rerun read-only, identical JSON)", pr)

    # C2 facts re-read
    values, fresh_vals, pr = {}, {}, []
    for f in facts["facts"]:
        try:
            v = reread(f, fresh_vals, ledger, missing_now)
        except Exception as e:
            pr.append(f"{f['id']}: cannot re-read from {f.get('src', f['kind'])}: {type(e).__name__} {e}")
            v = None
        fresh_vals[f["id"]] = v
        values[f["id"]] = f["value"]
        if v is not None and v != f["value"]:
            pr.append(f"{f['id']}: facts file {f['value']!r}, source now {v!r}")
    check("C2 every fact re-read from its source file", pr, f"{len(facts['facts'])} facts")

    # C3 tex values
    ms = macros(body)
    pr = []
    for name, fid, val, s, e in ms:
        if fid not in fresh_vals:
            pr.append(f"\\{name}{{{fid}}}: no such fact")
        elif fresh_vals[fid] is None or val != esc(fresh_vals[fid]):
            pr.append(f"\\{name}{{{fid}}}: tex {val!r}, source {fresh_vals[fid]!r}")
    check("C3 every number, quote and label in the .tex equals its source", pr, f"{len(ms)} values")

    # C4 labels in the frozen vocabulary
    vocab = set(w for v in spec["vocab"].values() for w in v["words"])
    pr = []
    for name, fid, val, s, e in ms:
        if name in ("lab", "labsb"):
            fv = fresh_vals.get(fid) or ""
            if fv in vocab:                 # a frozen sentence may itself hold "; " (dr4_outcome_map.py's label words)
                continue
            for piece in fv.split("; "):
                if piece not in vocab and piece.split(": ", 1)[-1] not in vocab:
                    pr.append(f"{fid}: {piece!r} is not a frozen label")
    check("C4 every label is a frozen scorer's word (ledger_spec.json vocabulary)", pr)

    # C5 self-built only beside every LFL1 label
    fmap = {f["id"]: f for f in facts["facts"]}
    pr = []
    for name, fid, val, s, e in ms:
        if name not in ("lab", "labsb"):
            continue
        f = fmap.get(fid, {})
        is_lfl = "lfl1" in f.get("src", "") or (f.get("kind") == "ledger" and (f["row"] in ("MW21", "MW22") or
                 "lfl1" in [r for r in ledger["rows"] if r["id"] == f["row"]][0]["fields"][f["idx"]]["source"]))
        if is_lfl and name != "labsb":
            pr.append(f"{fid}: a like-for-like label without 'self-built only'")
        if not is_lfl and name == "labsb":
            pr.append(f"{fid}: 'self-built only' on a label that is not LFL1's")
    if "\\newcommand{\\labsb}[2]{\\textbf{#2} (self-built only)}" not in tex:
        pr.append("the \\labsb macro does not print 'self-built only'")
    check("C5 'self-built only' beside every like-for-like label", pr)

    # C6 no hand-typed numbers
    own = strip_macros(body, keep_values=False)
    own = re.sub(r"(?m)(?<!\\)%.*$", "", own)
    own = re.sub(r"\^\{?\d+\}?", "^", own)          # exponents in math notation (chi^2) are notation, not numbers
    pr = []
    for m in re.finditer(r"[A-Za-z0-9_./:+\-\\]*\d[A-Za-z0-9_./:+\-\\]*", own):
        t = m.group(0).strip(".:-")
        if re.search(r"[A-Za-z]", t) or re.fullmatch(r"\d{4}-\d{2}-\d{2}", t) or t in ("1/2",):
            continue
        pr.append(f"bare number {t!r}: ...{own[max(0, m.start() - 40):m.end() + 20]!r}")
    check("C6 no number typed into the note outside the fact macros", pr)

    # C7 forbidden wording
    sup = []
    for m in re.finditer(r"\\superseded\{", body):
        inner, end = group_after(body, m.end() - 1)
        sup.append((m.start(), end))
    body_wo_sup = body
    for s, e in sorted(sup, reverse=True):
        body_wo_sup = body_wo_sup[:s] + " SUPERSEDED " + body_wo_sup[e:]
    rendered = strip_macros(body_wo_sup, keep_values=True)
    own_text = re.sub(r"(?m)%.*$", "", strip_macros(body_wo_sup, keep_values=False))
    caps = sorted(w for w in vocab if re.fullmatch(r"[A-Z][A-Z _()-]+[A-Z)]", w) and len(w) > 3)
    zen = json.load(open(os.path.join(HERE, "DR4RES1.zenodo.json"), encoding="utf-8"))
    pr = forbidden(rendered, "note", own_text, caps)
    if not sup or not all(LFC_RE.search(strip_macros(body[s:e], True)) for s, e in sup):
        pr.append("the superseded like-for-like sentence is not marked \\superseded where it appears (or is absent)")
    pr += forbidden(zen["metadata"]["description"], "Zenodo description")
    check("C7 no forbidden wording; no verdict word of the note's own", pr)

    # C8 leaks
    pr = []
    for nm, txt in ((os.path.basename(a.tex), tex), ("DR4RES1_facts.json", open(os.path.join(HERE, "DR4RES1_facts.json")).read()),
                    ("DR4RES1.zenodo.json (description and title)", zen["metadata"]["description"] + zen["metadata"]["title"]),
                    ("DR4RES1_archive_manifest.json", open(os.path.join(HERE, "DR4RES1_archive_manifest.json")).read()),
                    ("compile.txt", open(os.path.join(HERE, "compile.txt")).read()), ("compile_MUTATE.txt", open(os.path.join(HERE, "compile_MUTATE.txt")).read())):
        pr += leak_problems(nm, txt)
    zb = open(os.path.join(HERE, man["zip"]), "rb").read()
    z = zipfile.ZipFile(io.BytesIO(zb))
    for n in z.namelist():
        pr += leak_problems("archive member " + n, z.read(n).decode("utf-8", errors="replace"))
        if n.startswith("/") or ".." in n.split("/"):
            pr.append(f"archive member {n}: absolute or parent path")
    check("C8 no home path, e-mail, token or personal communication (note, metadata, manifest, compile outputs, every member)", pr,
          f"{len(z.namelist())} members")

    # C9 archive integrity
    pr = []
    if hashlib.sha256(zb).hexdigest() != man["sha256"] or len(zb) != man["zip_bytes"]:
        pr.append("the zip is not the manifest's")
    names = set(z.namelist())
    if names != set(m["path"] for m in man["files"]) or len(names) != man["count"]:
        pr.append("the zip's member list is not the manifest's")
    for m in man["files"]:
        if m["path"] not in names:
            continue
        b = z.read(m["path"])
        disk = os.path.join(ROOT, m["path"])
        if hashlib.sha256(b).hexdigest() != m["sha256"] or len(b) != m["bytes"]:
            pr.append(f"{m['path']}: zip copy differs from the manifest")
        if not os.path.isfile(disk) or hashlib.sha256(open(disk, "rb").read()).hexdigest() != m["sha256"]:
            pr.append(f"{m['path']}: the file on disk changed since the build (rebuild)")
    check("C9 archive: zip = manifest = files on disk", pr, f"{len(man['files'])} members")

    # C10 PARTIAL mark
    pr = []
    first = body.split("\\section", 1)[0]
    has_banner = "\\partialbanner{" in first
    if bool(missing_now) != has_banner:
        pr.append(f"required files missing now: {len(missing_now)}; first-page PARTIAL mark present: {has_banner}")
    if body.count("\\partialbanner{") > (1 if missing_now else 0):
        pr.append("PARTIAL mark outside the first page or repeated")
    if (man["status"] == "PARTIAL") != bool(missing_now) or sorted(m["path"] for m in man["missing"]) != sorted(missing_now):
        pr.append(f"manifest status {man['status']} / missing list does not match the files now ({len(missing_now)} missing)")
    if zen["metadata"]["title"].startswith("[PARTIAL BUILD") != bool(missing_now):
        pr.append("Zenodo title's PARTIAL mark does not match")
    check("C10 PARTIAL mark present exactly when a required file is missing", pr,
          f"{len(missing_now)} missing now" + (": " + ", ".join(os.path.basename(x) for x in missing_now) if missing_now else ""))

    # C11 Lean
    pr = []
    lean = open(os.path.join(HERE, "DR4RES1.lean"), encoding="utf-8").read()
    leanm = open(os.path.join(HERE, "DR4RES1_MUTATE.lean"), encoding="utf-8").read()
    lits = re.findall(r"/- fact (\S+) -/ \((\S+) : ℝ\)", lean)
    for fid, lit in lits:
        fv = fresh_vals.get(fid)
        try:
            if fv is None or float(lit) != float(fv.lstrip("+")):
                pr.append(f"Lean literal {lit} for {fid}, source {fv!r}")
        except ValueError:
            pr.append(f"Lean literal {lit} for {fid} is not a number")
    stmts = re.findall(r"(?m)^    (.*) := by", lean)
    for st in stmts:
        bare = re.sub(r"/- fact \S+ -/ \(\S+ : ℝ\)", "F", st)
        for t in re.findall(r"(?<![A-Za-z_.])\d+(?:\.\d+)?(?![A-Za-z_])", bare):
            if t not in ("0", "1", "2", "0.005", "0.00005") and not re.fullmatch(r"0\.0+15", t):
                pr.append(f"unmarked number {t} in a Lean statement")
    names = re.findall(r"(?m)^theorem (\S+) :", lean)
    if names != facts["lean_theorems"] or re.findall(r"(?m)^theorem (\S+) :", leanm) != names:
        pr.append("theorem lists of the certificate, its twin and the facts file differ")
    for st, stm in zip(stmts, re.findall(r"(?m)^    (.*) := by", leanm)):
        if stm != f"¬ ({st})":
            pr.append("a twin statement is not the negation of the certified one")
            break
    c = open(os.path.join(HERE, "compile.txt")).read().strip().splitlines()
    if not c or c[-1] != "exit 0" or any("error" in l for l in c):
        pr.append("compile.txt does not end with exit 0 or holds an error")
    if hashlib.sha256(lean.encode()).hexdigest() != man["lean_sha256"]:
        pr.append("DR4RES1.lean is not the file compiled at build")
    cm = open(os.path.join(HERE, "compile_MUTATE.txt")).read()
    if cm.strip().splitlines()[-1] == "exit 0":
        pr.append("the twin compiled")
    lines = leanm.splitlines()
    starts = [i + 1 for i, l in enumerate(lines) if l.startswith("theorem ")]
    errs = [int(x) for x in re.findall(r"DR4RES1_MUTATE\.lean:(\d+):\d+: error", cm)]
    for i, s in enumerate(starts):
        e = starts[i + 1] if i + 1 < len(starts) else len(lines) + 1
        if not any(s <= x < e for x in errs):
            pr.append(f"twin theorem {names[i] if i < len(names) else s} has no error")
    if hashlib.sha256(leanm.encode()).hexdigest() != man["lean_mutate_sha256"]:
        pr.append("DR4RES1_MUTATE.lean is not the file compiled at build")
    check("C11 Lean certificate: literals = facts, compiled exit 0; every twin theorem fails", pr,
          f"{len(names)} theorems, {len(lits)} marked literals")

    # C12 PDF from this tex
    pr = []
    pdfp = os.path.join(HERE, man["pdf"])
    if not os.path.isfile(pdfp) or hashlib.sha256(open(pdfp, "rb").read()).hexdigest() != man["pdf_sha256"]:
        pr.append("the PDF is not the one recorded at build")
    if hashlib.sha256(tex.encode()).hexdigest() != man["tex_sha256"]:
        pr.append("the .tex is not the one the PDF was built from")
    check("C12 the PDF is built from this .tex", pr)

    # C13 Zenodo metadata
    pr = []
    base = json.load(open(os.path.join(ROOT, "closure_2026_11_28/LFL1_like_for_like_milky_way/DR4OC1_v1_2.zenodo.json")))["metadata"]
    md = zen["metadata"]
    for k in ("creators", "license", "keywords"):
        if md.get(k) != base.get(k):
            pr.append(f"{k} differs from DR4OC1 v1.2's")
    dois = {x["identifier"] for x in md.get("related_identifiers", [])}
    for fid in [x for x in fresh_vals if x.startswith("reg.") and x.endswith(".doi")]:
        if fresh_vals[fid] not in dois:
            pr.append(f"registration {fresh_vals[fid]} not cited")
    for k in ("upload_type", "publication_type", "title", "description", "version"):
        if not md.get(k):
            pr.append(f"{k} empty")
    # numbers in the description must be fact values
    vals = set(v for v in fresh_vals.values() if v)
    dtext = re.sub(r"<[^>]+>", " ", md["description"])
    dtext = re.sub(r"\d{4}-\d{2}-\d{2}", " ", dtext).replace("1/2", " ")
    for t in re.findall(r"(?<![A-Za-z0-9.+-])[-+]?\d+(?:\.\d+)?(?![A-Za-z0-9])", dtext):
        if t not in vals and t.lstrip("+") not in vals:
            pr.append(f"number {t} in the description is not a fact value")
    check("C13 Zenodo metadata (creators, licence, keywords as DR4OC1 v1.2; registrations cited; numbers are facts)", pr)

    # C14 consistency between sources
    pr = []
    for foot in ("canonical", "alt"):
        for q in ("P2_slope_15_22", "P2_slope_15_27.5", "P2_V20", "P2_Vc_R0"):
            a1, b1 = fresh_vals.get(f"mw.det.{foot}.{q}.lab"), fresh_vals.get(f"mw.mwb1.{foot}.common.{q}")
            if a1 != b1:
                pr.append(f"{foot} {q}: detail file {a1!r}, scorer's printed label {b1!r}")
        if fresh_vals.get(f"mw.det.{foot}.vec.lab") != fresh_vals.get(f"mw.mwb1.{foot}.common.P2_vector"):
            pr.append(f"{foot} vector: detail label differs from the scorer's")
        if fresh_vals.get(f"mw.lfl1.{foot}.vec.lab") != fresh_vals.get(f"mw.lfl1.{foot}.common.vector"):
            pr.append(f"{foot} LFL1 vector: per-analysis label differs from COMMON")
    check("C14 the detail file's labels equal the scorers' printed labels", pr)

    # C15 figures (version 2.0)
    c15(facts, body, a.fig_dir)
    # C16 wording rules of version 2.0
    roles = {f["id"]: f["role"] for f in facts["facts"]}
    c16(body, fresh_vals, zen, roles)

    # --final
    if a.final:
        pr = []
        if man["status"] != "FINAL" or missing_now:
            pr.append(f"status {man['status']}; {len(missing_now)} required files missing")
        nh = []
        for m in man["files"]:
            data = open(os.path.join(ROOT, m["path"]), "rb").read()
            blob = hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()
            r = subprocess.run(["git", "-C", ROOT, "rev-parse", "--verify", "-q", "HEAD:" + m["path"]], capture_output=True, text=True)
            if r.stdout.strip() != blob:
                nh.append(m["path"])
        if nh:
            pr.append(f"{len(nh)} archive members differ from the committed copy at HEAD (commit them, then rebuild): " + ", ".join(nh[:8]))
        if not facts["wide_binaries_present"]:
            pr.append("the wide-binary part was not generated")
        check("F1 final: status FINAL, nothing missing, every member committed", pr)

    bad = [n for n, ok in RESULTS if not ok]
    print(f"AUDIT: {'PASS' if not bad else 'FAIL'} ({len(RESULTS) - len(bad)} of {len(RESULTS)} checks pass"
          + (f"; failed: {', '.join(b.split(' ')[0] for b in bad)}" if bad else "") + f"; {len(facts['facts'])} facts, {len(ms)} values in the note"
          + (f"; PARTIAL: {len(missing_now)} required files missing" if missing_now else "") + ")")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
