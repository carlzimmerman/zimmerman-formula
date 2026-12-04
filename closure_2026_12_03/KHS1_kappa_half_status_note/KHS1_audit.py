#!/usr/bin/env python3
"""KHS1 deposit kit, step 2: audit (and, with --twin, the planted errors that must make it fail).

  python3 -I -B closure_2026_12_03/KHS1_kappa_half_status_note/KHS1_audit.py          -> KHS1_audit.out, last line "AUDIT: PASS (n of n checks pass)"
  python3 -I -B closure_2026_12_03/KHS1_kappa_half_status_note/KHS1_audit.py --twin   -> each twin must fail at least one check; "k of k twins bite"

Checks (FROZEN_CRITERIA.md section 4): A1 build FINAL; A2 facts re-read in a fresh process equal KHS1_facts.json; A3 every
archived source file committed at HEAD and unchanged on disk; A4 every Lean literal equals its fact; A5 certificate
compiles, mutant fails on every theorem; A6 page one carries the banner, the four lane words and the open premise; A7 no
forbidden string in note, PDF text, metadata, archive; A8 archive = manifest; A9 metadata: new standalone record, related
DOIs, banner, every summary figure consistent with the facts. Added (DEPARTURES.md D1): A10 every decimal number printed
in the PDF text appears in a cited source file (or is a page number, date or section number).
A status note, information only. kappa = 1/2 and 5.41 FITTED. Adopts nothing.
"""
import copy, hashlib, io, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PDF = "KHS1_kappa_half_status_2026.pdf"; TEX = PDF.replace(".pdf", ".tex"); ZIP = "KHS1_archive_2026.zip"
FORBID = ("/" "Users/", "cold dark matter", "cdm-like", "jwst_cycle", "proposal folder", "favour lcdm", "favours lcdm", "rules out lcdm",
          "confirms the framework", "supports the framework", "we adopt", "is adopted here", "kappa is derived", "derives kappa = 1/2",
          "kappa = 1/2 is derived", "is now derived", "explains kappa")
KIT_DIR = "closure_2026_12_03/KHS1_kappa_half_status_note/"

def head_sha(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True)
    return hashlib.sha256(r.stdout).hexdigest() if r.returncode == 0 else None

def load():
    import fitz
    d = fitz.open(os.path.join(HERE, PDF))
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "KHS1_sources.py")], capture_output=True, text=True, cwd=ROOT)
    fresh = json.loads(r.stdout) if r.returncode == 0 else {}
    man = json.load(open(os.path.join(HERE, "KHS1_archive_manifest.json")))
    spec_src = {}
    import importlib.util
    sp = importlib.util.spec_from_file_location("khs1src_a", os.path.join(HERE, "KHS1_sources.py")); S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
    srctext = "\n".join(open(os.path.join(ROOT, rel), encoding="utf-8").read() for rel in S.SOURCES)
    return dict(F=json.load(open(os.path.join(HERE, "KHS1_facts.json"))), fresh=fresh, lean=open(os.path.join(HERE, "KHS1.lean")).read(),
                mut=open(os.path.join(HERE, "KHS1_MUTATE.lean")).read(), c=open(os.path.join(HERE, "compile.txt")).read(),
                cm=open(os.path.join(HERE, "compile_MUTATE.txt")).read(), tex=open(os.path.join(HERE, TEX)).read(),
                p1=" ".join(d[0].get_text().split()), pdftext=" ".join(" ".join(p.get_text() for p in d).split()),
                meta=json.load(open(os.path.join(HERE, "KHS1.zenodo.json"))), build=open(os.path.join(HERE, "KHS1_build.out")).read(),
                man=man, head={k: head_sha(k) for k in man},
                disk={k: hashlib.sha256(open(os.path.join(ROOT, k), "rb").read()).hexdigest() for k in man},
                zip=open(os.path.join(HERE, ZIP), "rb").read(), src=srctext)

def audit(A):
    out = []
    def chk(name, ok, msg=""): out.append((name, bool(ok), msg))
    F = A["F"]; g = lambda k: float(F[k])
    chk("A1 build ends BUILD: FINAL", A["build"].strip().splitlines()[-1] == "BUILD: FINAL")
    lane_keys = [k for k in F if not k.startswith("rule.")]
    bad = [k for k in lane_keys if A["fresh"].get(k) != F[k]]
    chk("A2 facts re-read in a fresh process from the lanes' files equal KHS1_facts.json", A["fresh"] and not bad, f"{len(lane_keys)} facts; differ {bad[:5]}")
    src = [k for k in A["man"] if not k.startswith(KIT_DIR)]
    nc = [k for k in src if A["head"][k] is None or A["head"][k] != A["disk"][k] or A["disk"][k] != A["man"][k]]
    chk("A3 every archived source file is committed at HEAD and unchanged on disk", src and not nc, f"{len(src)} files; not clean {nc[:5]}")
    lits = re.findall(r"/- fact ([^ ]+) -/ \(([^ ]+) : ℝ\)", A["lean"])
    bad4 = [k for k, v in lits if k not in F or abs(float(v) - g(k)) > 1e-12 * max(1.0, abs(g(k)))]
    chk("A4 every Lean literal equals its fact", lits and not bad4, f"{len(lits)} literals; bad {bad4[:5]}")
    nth = A["lean"].count("\ntheorem "); lines = A["mut"].splitlines()
    starts = [i + 1 for i, l in enumerate(lines) if l.startswith("theorem ")] + [len(lines) + 1]
    errl = {int(m.group(1)) for m in re.finditer(r"KHS1_MUTATE\.lean:(\d+):\d+: error", A["cm"])}
    hit = sum(any(starts[j] <= e < starts[j + 1] for e in errl) for j in range(len(starts) - 1))
    chk("A5 certificate compiles (no error, no sorry); mutant fails on every theorem", A["c"].strip().endswith("exit 0") and "error" not in A["c"]
        and "sorry" not in A["c"] and not A["cm"].strip().endswith("exit 0") and hit == nth == A["mut"].count("\ntheorem ") and nth > 0,
        f"{nth} theorems; mutant theorems with an error {hit}")
    need1 = ["A status note, information only", "not blind", "PROVISIONAL", "No registered word changes", F["kfp1.word"], F["kvr1.word"],
             F["kav1.word"], F["kme1.word_engine"], F["kme1.word_lean"], F["kfp1.premise_name"], "equivalent", "stays FITTED",
             "never pooled", "rule 6 and P9 stay ADOPTED", "adopts nothing"]
    miss = [s for s in need1 if s not in A["p1"]]
    chk("A6 page one: banner, the four lane words, the open premise", not miss, f"missing {miss}")
    blobs = {"tex": A["tex"], "pdf": A["pdftext"], "meta": json.dumps(A["meta"])}
    with zipfile.ZipFile(io.BytesIO(A["zip"])) as z:
        zb = {n: z.read(n) for n in z.namelist()}
    hits = [f"{k}:{s}" for k, b in blobs.items() for s in FORBID if s in b.lower()]
    hits += [f"zip:{n}:{s}" for n, b in zb.items() for s in FORBID[:1] if s.encode() in b]
    chk("A7 no forbidden string (home path, 'cold dark matter', derived / favour / adopt) in note, PDF text, metadata; no home path in the archive",
        not hits, ", ".join(hits[:5]))
    zman = {n.split("/", 1)[1]: hashlib.sha256(b).hexdigest() for n, b in zb.items()}
    chk("A8 archive = manifest", zman == A["man"], f"{len(zman)} files")
    md = A["meta"]["metadata"]; rel = {r["identifier"] for r in md.get("related_identifiers", [])}; d = md["description"]
    figs = [f"{int(g('kfp1.n_theorems'))} theorems", F["kfp1.premise_name"], f"from {g('kfp1.range_lo'):.4f} to {g('kfp1.range_hi'):.4f}",
            f"of {int(g('kvr1.n_rules'))} physical rules", f"the {int(g('kvr1.n_det'))} independent determinate",
            f"from {g('kvr1.R01.kappa.c'):.4f} to {g('kvr1.R07.kappa.c'):.4f}", f"give {g('kav1.rar.c'):.3f} and {g('kav1.exp.c'):.3f}",
            f"of {int(g('kme1.n_consistent'))} consistent", f"the {int(g('kme1.n_half_consistent'))} that give 1/2",
            F["kfp1.word"], F["kvr1.word"], F["kav1.word"], F["kme1.word_engine"], F["kme1.word_lean"], F["pas.doi"], F["kbc.doi"]]
    badf = [s for s in figs if s not in d]
    chk("A9 metadata: PAS and the kappa-branch closure note related; new standalone record; banner; every summary figure consistent with the facts",
        {F["pas.doi"], F["kbc.doi"]} <= rel and "not a new version" in A["meta"]["built_from"]["record"]
        and "not blind" in d and "No registered word changes" in d and d.rstrip("</p>").endswith("Adopts nothing.")
        and md["creators"] and md["license"] == "cc-by-4.0" and not badf, f"figures not in the summary {badf}")
    # A10: every decimal printed in the PDF appears in a cited source file (as printed, or with trailing zeros dropped)
    srcnums = set(re.findall(r"\d+\.\d+", A["src"].replace(",", "")))
    srcnums |= {x.rstrip("0").rstrip(".") for x in srcnums}
    dec = sorted(set(re.findall(r"(?<![\w.])\d+\.\d+(?![\w.])", A["pdftext"].replace(",", ""))))
    missing = [x for x in dec if x not in srcnums and x.rstrip("0").rstrip(".") not in srcnums]
    chk("A10 every decimal printed in the PDF appears in a cited source file", dec and not missing, f"{len(dec)} decimals; not found {missing[:8]}")
    return out

def report(res, tag):
    lines = [f"  [{'PASS' if ok else 'FAIL'}] {n}" + (f"  ({m})" if m else "") for n, ok, m in res]
    npass = sum(ok for _, ok, _ in res); return lines, npass == len(res), f"{tag}: {'PASS' if npass == len(res) else 'FAIL'} ({npass} of {len(res)} checks pass)"

A = load()
if "--twin" not in sys.argv:
    lines, ok, last = report(audit(A), "AUDIT")
    txt = "\n".join(["KHS1 deposit audit"] + lines + [last]); print(txt)
    open(os.path.join(HERE, "KHS1_audit.out"), "w").write(txt + "\n"); sys.exit(0 if ok else 1)
TW = []
B = copy.deepcopy(A); B["F"]["kvr1.R01.kappa.c"] = B["F"]["kvr1.R01.kappa.c"] + 0.01; TW.append(("T-a a fact moved off its lane file", B))
B = copy.deepcopy(A); B["p1"] = B["p1"].replace("not blind", "blind"); TW.append(("T-b the not-blind banner dropped from page one", B))
B = copy.deepcopy(A); B["tex"] += "\nThus kappa = 1/2 is derived.\n"; TW.append(("T-c forbidden wording in the note", B))
B = copy.deepcopy(A); B["meta"]["metadata"]["related_identifiers"] = B["meta"]["metadata"]["related_identifiers"][1:]; TW.append(("T-d PAS missing from related works", B))
k0 = next(k for k in A["man"] if not k.startswith(KIT_DIR)); B = copy.deepcopy(A); B["disk"][k0] = "0" * 64; TW.append(("T-e a lane file edited after its commit", B))
B = copy.deepcopy(A); B["lean"] = re.sub(r"(/- fact kfp1\.R5\.kappa -/ \()([^ ]+)", lambda m: m.group(1) + "0.5", B["lean"], count=1); TW.append(("T-f a Lean literal off its fact", B))
B = copy.deepcopy(A); B["meta"]["metadata"]["description"] = B["meta"]["metadata"]["description"].replace("cold dark energy is", "cold dark matter is"); TW.append(("T-g 'cold dark matter' in the metadata", B))
B = copy.deepcopy(A); B["meta"]["metadata"]["description"] = B["meta"]["metadata"]["description"].replace("of 538 consistent", "of 583 consistent"); TW.append(("T-h a summary figure off the facts", B))
B = copy.deepcopy(A); B["pdftext"] += " 0.6180"; TW.append(("T-i a decimal in the PDF found in no source file", B))
B = copy.deepcopy(A); B["p1"] = B["p1"].replace(A["F"]["kfp1.premise_name"], "the premise"); TW.append(("T-j the open premise's name dropped from page one", B))
out = ["KHS1 deposit audit twins"]; nb = 0
for name, B in TW:
    _, ok, last = report(audit(B), "twin"); nb += (not ok); out.append(f"  {name}: {'BITES' if not ok else 'DOES NOT BITE'} ({last})")
out.append(f"{nb} of {len(TW)} twins bite"); print("\n".join(out))
open(os.path.join(HERE, "KHS1_audit_MUTATE.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if nb == len(TW) else 1)
