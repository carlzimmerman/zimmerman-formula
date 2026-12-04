#!/usr/bin/env python3
"""DR4FIRST1 deposit kit, step 2: audit (FROZEN_CRITERIA.md section 5). Own code: imports nothing of the kit; reads the
note source, the Lean files and logs, the PDF, the archive and its manifest, the metadata, the lanes' result files (at HEAD
and at the cited origin/main commits), the published records' manifests and note sources, and the ledger.

  python3 -I -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_audit.py          -> DR4FIRST1_audit.out, "AUDIT: PASS (n of n checks pass)"
  python3 -I -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_audit.py --twin   -> DR4FIRST1_audit_MUTATE.out, "k of k twins bite"

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import copy, glob, hashlib, io, json, os, re, subprocess, sys, zipfile
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
TEX = "DR4FIRST1_gaia_dr4_first_measurements_2026.tex"; PDF = TEX.replace(".tex", ".pdf"); ZIP = "DR4FIRST1_archive_2026.zip"
HOMEMARK = "/" + "Users" + "/"
LEDGER = "closure_2026_12_03/DR4LED2_lane_ledger/LEDGER_2026-12-03_v2.md"
SCAN = "closure_2026_12_03/DR4LIT2_post_release_scan/SCAN.md"
RECORDS = [("closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_archive_manifest.json", "closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_gaia_dr4_results_2026.tex"),
           ("closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_archive_manifest.json", "closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_dr4_excess_anatomy_2026.tex")]
HEADLINE_TOKEN = {"DR4CS1": "1.0525"}
WHITE = set("DR4 DR3 DR5 LCDM RUWE NSS SB2 RV PM AU kAU ESA TAP DOI PDF LEAN NO WORD SI I II".split())
ALLOWED_SENTENCES = ["says that data confirm, support, rule out or close anything"]   # the fixed banner (a negation), removed before the check
FORBID = [r"\bconfirm", r"\bsupport", r"\brule[sd]?\s+out\b", r"\bclose[sd]?\s+(the|it|this|that)\b", r"\bfavou?r", r"\bprove", r"\bevidence for\b",
          r"\bdiscover", r"\bdetect", r"\bsignal of\b", r"\bfirst\b", r"\bwe were\b", r"\bpriority\b"]
HALF = {Fr(5, 10 ** k) for k in range(1, 8)}; STRUCT = {Fr(0), Fr(1), Fr(-1), Fr(2), Fr(100)}

def git(*a, binary=False):
    r = subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True)
    if r.returncode != 0: return None
    return r.stdout if binary else r.stdout.decode()
def norm(t): return " ".join(t.replace("**", "").replace("`", "").split())
UNESC = [("\\textbackslash{}", "\\"), ("\\textasciicircum{}", "^"), ("\\textasciitilde{}", "~"), ("\\textless{}", "<"), ("\\textgreater{}", ">"),
         ("\\textbar{}", "|"), ("\\{", "{"), ("\\}", "}"), ("\\$", "$"), ("\\&", "&"), ("\\#", "#"), ("\\_", "_"), ("\\%", "%")]
def unesc(t):
    out = ""; i = 0
    while i < len(t):
        for a, b in UNESC:
            if t.startswith(a, i): out += b; i += len(a); break
        else: out += t[i]; i += 1
    return out
def macro_spans(t, name):
    """(start, end, inner) of every \\name{...} with escaped braces skipped."""
    out = []; i = 0; tag = "\\" + name + "{"
    while True:
        s = t.find(tag, i)
        if s < 0: return out
        j = s + len(tag); depth = 1
        while depth:
            if t[j] == "\\" and t[j + 1] in "{}": j += 2; continue
            if t[j] == "{": depth += 1
            elif t[j] == "}": depth -= 1
            j += 1
        out.append((s, j, t[s + len(tag):j - 1])); i = j
def strip_macros(t, names):
    for n in names:
        for s, e, _ in reversed(macro_spans(t, n)): t = t[:s] + " " + t[e:]
    return t
def free_text(block):
    t = strip_macros(block, ("q", "meta"))
    t = re.sub(r"%%[^\n]*", " ", t)
    t = re.sub(r"\\(begin|end)\{itemize\}|\\setlength\\itemsep\{0pt\}|\\item|\\noindent|\\medskip|\\\\", " ", t)
    t = re.sub(r"\\(textbf|subsection\*|section\*)\{", " ", t).replace("}", " ")
    return unesc(t)
NUM = r"(?<![A-Za-z0-9_.])[+-]?\d+(?:,\d{3})*(?:\.\d+)?(?![A-Za-z0-9_]|\.\d)"
def nums(t): return [m.group(0) for m in re.finditer(NUM, t)]
def mantissas(t): return [m.group(1) for m in re.finditer(r"(?<![A-Za-z0-9_.])([+-]?\d+\.\d+)e[+-]?\d+(?![A-Za-z0-9_])", t)]
def numval(s): return Fr(s.replace("+", "").replace(",", ""))
def in_file(numstr, ftext):
    n = numstr.lstrip("+-"); return re.search(r"(?<![\d.])" + re.escape(n) + r"(?![\d])", ftext) is not None
def caps(t): return re.findall(r"(?<![A-Za-z0-9_])[A-Z]{2,}(?![A-Za-z0-9_])", t)
def capsphr(t): return re.findall(r"[A-Z]{2,}(?:[ -][A-Z]{2,})+", t)

def load():
    import fitz
    d = fitz.open(os.path.join(HERE, PDF))
    zb = {}
    with zipfile.ZipFile(os.path.join(HERE, ZIP)) as z:
        for n in z.namelist(): zb[n] = z.read(n)
    return dict(tex=open(os.path.join(HERE, TEX)).read(), lean=open(os.path.join(HERE, "DR4FIRST1.lean")).read(),
                mut=open(os.path.join(HERE, "DR4FIRST1_MUTATE.lean")).read(), c=open(os.path.join(HERE, "compile.txt")).read(),
                cm=open(os.path.join(HERE, "compile_MUTATE.txt")).read(), pdf=" ".join(" ".join(p.get_text() for p in d).split()),
                meta=json.load(open(os.path.join(HERE, "DR4FIRST1.zenodo.json"))), man=json.load(open(os.path.join(HERE, "DR4FIRST1_archive_manifest.json"))),
                zip=zb, build=open(os.path.join(HERE, "DR4FIRST1_build.out")).read(), crit=open(os.path.join(HERE, "FROZEN_CRITERIA.md")).read())

def expected_covered(crit):
    sec1 = crit.split("## 1.")[1].split("## 2.")[0]
    outids = set(re.findall(r"\b([A-Z][A-Z0-9]*\d[A-Z0-9]*)\b", sec1.split("out of scope")[1])) | {"CODEX"}
    dep = os.path.join(ROOT, "closure_2026_12_03/DR4FIRST1_first_measurements_kit/DEPARTURES.md")   # departure D1
    if os.path.isfile(dep): outids |= {x for ln in open(dep) if ln.strip().startswith("- OUT:") for x in ln.split(":", 1)[1].split()}
    recs = []
    for man, tex in RECORDS:
        m = json.load(open(os.path.join(ROOT, man)))
        mem = {f["path"]: f["sha256"] for f in m["files"]} if isinstance(m, dict) and "files" in m else m
        recs.append((mem, open(os.path.join(ROOT, tex)).read()))
    cov = set()
    for res in glob.glob(os.path.join(ROOT, "closure_2026_12_0[23]", "*", "RESULT.md")):
        rel = os.path.relpath(res, ROOT); lid = rel.split("/")[1].split("_")[0]
        if lid in outids or git("cat-file", "-e", f"HEAD:{rel}") is None: continue
        sha = hashlib.sha256(git("show", f"HEAD:{rel}", binary=True)).hexdigest(); dep = False
        for mem, tex in recs:
            named = re.search(r"(?<![A-Za-z0-9])" + re.escape(lid) + r"(?![A-Za-z0-9])", tex) or (HEADLINE_TOKEN.get(lid) and HEADLINE_TOKEN[lid] in tex)
            if mem.get(rel) == sha and named: dep = True
        if not dep: cov.add(lid)
    return cov

def ledger_part():
    led = open(os.path.join(ROOT, LEDGER)).read(); out = {}
    for blk in led.split("\n### ")[1:]:
        fm = re.search(r"- Folder: `([^`]+)`", blk); cm = re.search(r"- Class: (.+)", blk)
        if fm and cm: out.setdefault(fm.group(1).rstrip("/"), cm.group(1).strip())
    return out

def audit(A):
    out = []
    def chk(name, ok, msg=""): out.append((name, bool(ok), msg))
    tex = A["tex"]
    lanes = [(m.group(1), m.group(2), m.group(3), m.group(4), m.start()) for m in
             re.finditer(r"%%BEGIN LANE (\S+) PART (I|II) FILE (\S+)\n(.*?)%%END LANE \1", tex, re.S)]
    p1s = tex.find("%%BEGIN PAGEONE"); p1e = tex.find("%%END PAGEONE"); page1 = tex[p1s:p1e]
    sI = tex.find("\\section*{Part I."); sII = tex.find("\\section*{Part II."); sEnd = tex.find("\\section*{Certificate")
    chk("C0 note has a page one, Part I, Part II and lane sections", lanes and p1s >= 0 and 0 < sI < sII < sEnd, f"{len(lanes)} lanes")
    files = {}; bad_a = []; bad_b = []
    metas = {}
    for lid, part, rel, block, pos in lanes:
        head = git("show", f"HEAD:{rel}"); files[lid] = norm(head or "")
        mt = " ".join(unesc(x[2]) for x in macro_spans(block, "meta")); metas[lid] = mt
        last = re.search(r"last changed in ([0-9a-f]{7,40}) ", mt)
        at = norm(git("show", f"{last.group(1)}:{rel}") or "") if last else ""
        for _, _, inner in macro_spans(block, "q"):
            qt = norm(unesc(inner))
            if qt not in files[lid]: bad_b.append(f"{lid}: {qt[:50]}")
            if qt not in at: bad_a.append(f"{lid}: {qt[:50]}")
    scan = norm(open(os.path.join(ROOT, SCAN)).read())
    bad_a += [f"page one: {norm(unesc(x[2]))[:50]}" for x in macro_spans(page1, "q") if norm(unesc(x[2])) not in scan]
    chk("C1 (a) every quote is verbatim in the cited result file at the cited origin/main commit (and page one's in the scan)", not bad_a, "; ".join(bad_a[:3]))
    chk("C2 (b) every quote is verbatim in the result file at HEAD", not bad_b, "; ".join(bad_b[:3]))
    bn, bc = [], []
    for lid, part, rel, block, pos in lanes:
        ft = free_text(block); ftext = files[lid]
        bn += [f"{lid}:{n}" for n in nums(ft) if not in_file(n, ftext)]
        bc += [f"{lid}:{c}" for c in caps(ft) if c not in WHITE and not re.search(r"(?<![A-Za-z0-9_])" + c + r"(?![A-Za-z0-9_])", ftext)]
    chk("C3 (c) every free-text number and capital token is in the section's result file (or the fixed list)", not bn and not bc, "; ".join((bn + bc)[:5]))
    fb = []
    for nm, blk in [("page one", page1)] + [(l[0], l[3]) for l in lanes] + [("closing", tex[sEnd:])]:
        ft = free_text(blk)
        for s in ALLOWED_SENTENCES: ft = re.sub(re.escape(s), " ", ft, flags=re.I)
        fb += [f"{nm}:{p}" for p in FORBID if re.search(p, ft, re.I)]
    md = A["meta"]["metadata"]; dtxt = re.sub(r"<[^>]+>", " ", md["description"])
    for s in ALLOWED_SENTENCES: dtxt = re.sub(re.escape(s), " ", dtxt, flags=re.I)
    fb += [f"metadata:{p}" for p in FORBID if re.search(p, dtxt, re.I)]
    fb += [f"metadata title:{p}" for p in FORBID[:-3] if re.search(p, md["title"], re.I) and p != r"\bfirst\b"]
    chk("C4 (d) no forbidden wording outside verbatim quotes (note and metadata)", not fb, "; ".join(fb[:5]))
    lp = ledger_part(); bp = []
    for lid, part, rel, block, pos in lanes:
        want = "I" if lp.get(os.path.dirname(rel)) == "REGISTERED" else "II"
        where = "I" if sI < pos < sII else ("II" if sII < pos < sEnd else "?")
        if part != want or where != want: bp.append(f"{lid} marked {part} placed {where} expected {want}")
    chk("C5 (e) Part I holds exactly the REGISTERED lanes, Part II the rest", not bp, "; ".join(bp[:3]))
    bf = []
    for lid, part, rel, block, pos in lanes:
        mt = metas[lid]; crit = re.search(r"Criteria (\S+) added in ([0-9a-f]+) (\d{4}-\d{2}-\d{2})", mt)
        add = re.search(r"result added in ([0-9a-f]+) (\d{4}-\d{2}-\d{2})", mt); last = re.search(r"last changed in ([0-9a-f]+) (\d{4}-\d{2}-\d{2})", mt)
        if not (crit and add and last): bf.append(f"{lid}: commit line incomplete"); continue
        for path, h, d in ((crit.group(1), crit.group(2), crit.group(3)), (rel, add.group(1), add.group(2)), (rel, last.group(1), last.group(2))):
            anc = "HEAD" if ("LOCAL ONLY" in mt and h == last.group(1)) else "origin/main"
            ok = git("cat-file", "-e", h + "^{commit}") is not None and subprocess.run(["git", "-C", ROOT, "merge-base", "--is-ancestor", h, anc]).returncode == 0
            ok = ok and (git("show", "-s", "--format=%cs", h) or "").strip() == d and path in (git("show", "--name-only", "--format=", h) or "").split()
            if not ok: bf.append(f"{lid}: {h} {d} {path}")
        local = "LOCAL ONLY" in mt
        ref = "HEAD" if local else "origin/main"
        lo = (git("log", ref, "-1", "--format=%h", "--", rel) or "").strip()
        if not lo or not lo.startswith(last.group(1)[:7]) and not last.group(1).startswith(lo): bf.append(f"{lid}: last change on {ref} is {lo}")
        if local and git("show", f"origin/main:{rel}", binary=True) == git("show", f"HEAD:{rel}", binary=True): bf.append(f"{lid}: marked LOCAL ONLY but equal on origin/main")
    chk("C6 (f) every cited commit exists, is on origin/main (or, marked LOCAL ONLY, on HEAD), touches the path, carries the printed date", not bf, "; ".join(bf[:3]))
    bs = []
    for lid, part, rel, block, pos in lanes:
        m = re.search(r"sha256 ([0-9a-f]{64})", metas[lid]); hb = git("show", f"HEAD:{rel}", binary=True)
        if not m or hb is None or hashlib.sha256(hb).hexdigest() != m.group(1): bs.append(lid)
    chk("C7 (g) every printed sha256 equals the result file at HEAD", not bs, ", ".join(bs))
    exp = expected_covered(A["crit"]); got = {l[0] for l in lanes}
    chk("C8 (h) the note's lanes equal the in-scope lanes no published record holds (recomputed here)", exp == got, f"only expected {sorted(exp - got)}; only in note {sorted(got - exp)}")
    # (i) Lean
    printed = {}
    for lid, part, rel, block, pos in lanes:
        printed[lid] = ({numval(n) for _, _, inner in macro_spans(block, "q") for n in nums(unesc(inner)) + mantissas(unesc(inner))}
                        | {numval(n) for n in nums(free_text(block))})
        printed[lid] |= {abs(v) for v in printed[lid]}          # a printed -x also prints the magnitude x (squared forms use it)
    bl = []; th = re.findall(r"-- lane (\S+?):[^\n]*\ntheorem (\S+) :\n    ([^\n]+) := by", A["lean"])
    for lid, nm, st in th:
        for n in re.findall(r"(?<![A-Za-z0-9_.])-?\d+(?:\.\d+)?(?![A-Za-z0-9_])", st):
            v = Fr(n)
            if v not in printed.get(lid, set()) and v not in HALF and v not in STRUCT: bl.append(f"{nm}:{n}")
    mth = re.findall(r"theorem (\S+) :\n    ¬ \(([^\n]+)\) := by", A["mut"])
    pair_ok = len(th) == len(mth) and all(a[1] == b[0] and a[2] == b[1] for a, b in zip(th, mth))
    mlines = A["mut"].splitlines(); starts = [i + 1 for i, l in enumerate(mlines) if l.startswith("theorem ")]
    errl = sorted({int(m.group(1)) for m in re.finditer(r"DR4FIRST1_MUTATE\.lean:(\d+):\d+: error", A["cm"])})
    hit = sum(1 for j, s in enumerate(starts) if any(s <= e < (starts[j + 1] if j + 1 < len(starts) else 10 ** 9) for e in errl))
    ok_c = A["c"].strip().endswith("exit 0") and "error" not in A["c"] and "sorry" not in A["lean"] and "axiom" not in A["lean"].split("-/", 1)[1]
    chk("C9 (i) Lean literals are printed numbers of their lane (or half units, 0, 1, -1, 2, 100); certificate compiles, no sorry or axiom; mutant fails on every theorem",
        th and not bl and pair_ok and ok_c and hit == len(starts) == len(th) and not A["cm"].strip().endswith("exit 0"),
        f"{len(th)} theorems; mutant errors on {hit}; bad literals {bl[:4]}")
    bw = []
    pdfn = A["pdf"]
    for a, b in (("\ufb01", "fi"), ("\ufb02", "fl"), ("\ufb00", "ff"), ("\ufb03", "ffi"), ("\ufb04", "ffl"), ("\u201c", "\""), ("\u201d", "\""), ("\u2019", "'")):
        pdfn = pdfn.replace(a, b)
    for lid, part, rel, block, pos in lanes:
        wi = block.find("The lane's word."); wb = block[wi:block.find("\\end{itemize}", wi)]
        for _, _, inner in macro_spans(wb, "q"):
            bw += [f"{lid}:{p}" for p in capsphr(norm(unesc(inner))) if p not in pdfn]
    chk("C10 (j) the PDF text holds every section's word (each capital phrase) and the title", not bw and "Gaia DR4: first measurements, registered and post hoc" in pdfn, "; ".join(bw[:4]))
    zman = {n.split("/", 1)[1]: hashlib.sha256(b).hexdigest() for n, b in A["zip"].items()}
    nh = [k for k, v in A["man"].items() if hashlib.sha256(git("show", f"HEAD:{k}", binary=True) or b"x").hexdigest() != v]
    chk("C11 (k) archive = manifest, and every member equals its committed copy at HEAD", zman == A["man"] and not nh, f"{len(zman)} files; not at HEAD {nh[:4]}")
    blobs = {"tex": tex, "pdf": A["pdf"], "meta": json.dumps(A["meta"])}
    blobs.update({f"zip:{n}": b.decode("utf-8", "replace") for n, b in A["zip"].items()})
    hits = []
    for k, b in blobs.items():
        if HOMEMARK in b: hits.append(f"{k}: home path")
        if re.search(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+\.[A-Za-z]{2,}", b): hits.append(f"{k}: e-mail address")
        if re.search(r"(?i)(access_token|api[_-]?key|bearer|token)\s*[:=]\s*['\"][A-Za-z0-9]{20,}", b): hits.append(f"{k}: token string")
    chk("C12 (l) no home path, e-mail address or token string (note, PDF, metadata, archive)", not hits, "; ".join(hits[:4]))
    rel_ids = {r["identifier"] for r in md.get("related_identifiers", [])}
    x1 = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1.zenodo.json")))["metadata"]
    okm = ({"10.5281/zenodo.24763220", "10.5281/zenodo.24764103", "10.5281/zenodo.24764094", "10.5281/zenodo.24798824"} <= rel_ids
           and "not a new version" in A["meta"]["built_from"]["record"] and md["creators"] == x1["creators"] and md["license"] == x1["license"]
           and "AI-assisted" in md["description"] and "FITTED" in md["description"] and "never pooled" in md["description"]
           and "Adopts nothing." in md["description"] and md["title"] == "Gaia DR4: first measurements, registered and post hoc")
    chk("C13 (m) metadata: new standalone record, creators and licence as DR4XA1's, related records, banner", okm)
    chk("C14 the build ended BUILD: FINAL", A["build"].strip().splitlines()[-1] == "BUILD: FINAL")
    return out

def report(res, tag):
    lines = [f"  [{'PASS' if ok else 'FAIL'}] {n}" + (f"  ({m})" if m else "") for n, ok, m in res]
    npass = sum(ok for _, ok, _ in res); return lines, npass == len(res), f"{tag}: {'PASS' if npass == len(res) else 'FAIL'} ({npass} of {len(res)} checks pass)"

if __name__ == "__main__":
    A = load()
    if "--twin" not in sys.argv:
        lines, ok, last = report(audit(A), "AUDIT")
        txt = "\n".join(["DR4FIRST1 deposit audit"] + lines + [last]); print(txt)
        open(os.path.join(HERE, "DR4FIRST1_audit.out"), "w").write(txt + "\n"); sys.exit(0 if ok else 1)
    TW = []
    B = copy.deepcopy(A); B["tex"] = B["tex"].replace("g\\_R = 2.668 +- 0.120e-10", "g\\_R = 2.669 +- 0.120e-10", 1); TW.append(("T1 an altered number inside a quote", B))
    B = copy.deepcopy(A); B["tex"] = B["tex"].replace("is PREDICTED HALO PREFERRED on both footings", "is FORM B PREFERRED on both footings", 1); TW.append(("T2 an altered word", B))
    B = copy.deepcopy(A)
    m = re.search(r"%%BEGIN LANE DR4UG1 PART II FILE \S+\n.*?%%END LANE DR4UG1\n", B["tex"], re.S); blk = m.group(0)
    t = B["tex"].replace(blk, ""); i = t.find("\\section*{Part II."); B["tex"] = t[:i] + blk.replace("PART II", "PART I") + t[i:]
    TW.append(("T3 a moved label (a Part II section moved into Part I)", B))
    B = copy.deepcopy(A); B["tex"] = B["tex"].replace("\\textbf{Method.} For each mass class", "\\textbf{Method.} The data support a boost. For each mass class", 1); TW.append(("T4 a forbidden word in free text", B))
    B = copy.deepcopy(A); B["lean"] = B["lean"].replace("((2.668 : ℝ)", "((2.678 : ℝ)", 1); B["mut"] = B["mut"].replace("((2.668 : ℝ)", "((2.678 : ℝ)", 1); TW.append(("T5 a Lean literal off its printed number", B))
    B = copy.deepcopy(A); hh = git("rev-parse", "--short=10", "origin/main~5").strip()
    B["tex"] = re.sub(r"(%%BEGIN LANE QAC1 .*?result added in )([0-9a-f]+)", lambda mm: mm.group(1) + hh, B["tex"], count=1, flags=re.S); TW.append(("T6 a wrong commit hash", B))
    B = copy.deepcopy(A); B["tex"] = B["tex"].replace("\\textbf{Method.} For each mass class", "\\textbf{Method.} About 7.25 sigma. For each mass class", 1); TW.append(("T7 a free-text number not in the result file", B))
    out = ["DR4FIRST1 deposit audit twins"]; nb = 0
    for name, B in TW:
        res = audit(B); _, ok, last = report(res, "twin"); nb += (not ok)
        failed = [n.split(" ")[0] for n, o, _ in res if not o]
        out.append(f"  {name}: {'BITES' if not ok else 'DOES NOT BITE'} ({last}; failing {', '.join(failed)})")
    out.append(f"{nb} of {len(TW)} twins bite"); print("\n".join(out))
    open(os.path.join(HERE, "DR4FIRST1_audit_MUTATE.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if nb == len(TW) else 1)
