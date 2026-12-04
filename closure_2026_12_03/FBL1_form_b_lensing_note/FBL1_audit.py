#!/usr/bin/env python3
"""FBL1 deposit kit, step 2: audit (and, with --twin, the planted errors that must make it fail).

  python3 -I -B closure_2026_12_03/FBL1_form_b_lensing_note/FBL1_audit.py          -> FBL1_audit.out, last line "AUDIT: PASS (n of n checks pass)"
  python3 -I -B closure_2026_12_03/FBL1_form_b_lensing_note/FBL1_audit.py --twin   -> each twin must fail at least one check; "k of k twins bite"

Checks (FROZEN_CRITERIA.md section 4): A1 build FINAL; A2 facts re-read in a fresh process equal FBL1_facts.json; A3 every
archived lane file committed at HEAD and unchanged on disk; A4 every Lean literal equals its fact; A5 certificate compiles,
mutant fails on every theorem; A6 page one carries the banner, both words and the current 0.5-1.1 Mpc figure; A7 no
forbidden string in note, PDF text, metadata, archive; A8 archive = manifest; A9 metadata: new standalone record, related
DOIs, banner, and every rounded figure in its summary consistent with the facts.
A negative result, information only. kappa = 1/2 and 5.41 FITTED. Adopts nothing.
"""
import copy, hashlib, io, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PDF = "FBL1_form_b_lensing_2026.pdf"; TEX = PDF.replace(".pdf", ".tex"); ZIP = "FBL1_archive_2026.zip"
FORBID = ("/" "Users/", "cold dark matter", "cdm-like", "jwst_cycle", "proposal folder", "favour lcdm", "favours lcdm", "rules out lcdm",
          "confirms the framework", "supports the framework", "we adopt", "is adopted here")
KIT_DIR = "closure_2026_12_03/FBL1_form_b_lensing_note/"

def head_sha(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True)
    return hashlib.sha256(r.stdout).hexdigest() if r.returncode == 0 else None

def load():
    import fitz
    d = fitz.open(os.path.join(HERE, PDF))
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "FBL1_sources.py")], capture_output=True, text=True, cwd=ROOT)
    fresh = json.loads(r.stdout) if r.returncode == 0 else {}
    man = json.load(open(os.path.join(HERE, "FBL1_archive_manifest.json")))
    return dict(F=json.load(open(os.path.join(HERE, "FBL1_facts.json"))), fresh=fresh, lean=open(os.path.join(HERE, "FBL1.lean")).read(),
                mut=open(os.path.join(HERE, "FBL1_MUTATE.lean")).read(), c=open(os.path.join(HERE, "compile.txt")).read(),
                cm=open(os.path.join(HERE, "compile_MUTATE.txt")).read(), tex=open(os.path.join(HERE, TEX)).read(),
                p1=" ".join(d[0].get_text().split()), pdftext=" ".join(" ".join(p.get_text() for p in d).split()),
                meta=json.load(open(os.path.join(HERE, "FBL1.zenodo.json"))), build=open(os.path.join(HERE, "FBL1_build.out")).read(),
                man=man, head={k: head_sha(k) for k in man},
                disk={k: hashlib.sha256(open(os.path.join(ROOT, k), "rb").read()).hexdigest() for k in man},
                zip=open(os.path.join(HERE, ZIP), "rb").read())

def audit(A):
    out = []
    def chk(name, ok, msg=""): out.append((name, bool(ok), msg))
    F = A["F"]; g = lambda k: float(F[k])
    chk("A1 build ends BUILD: FINAL", A["build"].strip().splitlines()[-1] == "BUILD: FINAL")
    lane_keys = [k for k in F if not k.startswith("rule.")]
    bad = [k for k in lane_keys if A["fresh"].get(k) != F[k]]
    chk("A2 facts re-read in a fresh process from the lanes' files equal FBL1_facts.json", A["fresh"] and not bad, f"{len(lane_keys)} facts; differ {bad[:5]}")
    src = [k for k in A["man"] if not k.startswith(KIT_DIR)]
    nc = [k for k in src if A["head"][k] is None or A["head"][k] != A["disk"][k] or A["disk"][k] != A["man"][k]]
    chk("A3 every archived lane file is committed at HEAD and unchanged on disk", src and not nc, f"{len(src)} files; not clean {nc[:5]}")
    lits = re.findall(r"/- fact ([^ ]+) -/ \(([^ ]+) : ℝ\)", A["lean"])
    bad4 = [k for k, v in lits if k not in F or abs(float(v) - g(k)) > 1e-12 * max(1.0, abs(g(k)))]
    chk("A4 every Lean literal equals its fact", lits and not bad4, f"{len(lits)} literals; bad {bad4[:5]}")
    nth = A["lean"].count("\ntheorem "); lines = A["mut"].splitlines()
    starts = [i + 1 for i, l in enumerate(lines) if l.startswith("theorem ")] + [len(lines) + 1]
    errl = {int(m.group(1)) for m in re.finditer(r"FBL1_MUTATE\.lean:(\d+):\d+: error", A["cm"])}
    hit = sum(any(starts[j] <= e < starts[j + 1] for e in errl) for j in range(len(starts) - 1))
    chk("A5 certificate compiles (no error, no sorry); mutant fails on every theorem", A["c"].strip().endswith("exit 0") and "error" not in A["c"]
        and "sorry" not in A["c"] and not A["cm"].strip().endswith("exit 0") and hit == nth == A["mut"].count("\ntheorem ") and nth > 0,
        f"{nth} theorems; mutant theorems with an error {hit}")
    need1 = ["A negative result, information only", "none is blind", "POST HOC", "No registered word changes", "FAILS / FAILS",
             f"{g('iso1.c.g05'):+.3f}", f"{g('iso1.a.g05'):+.3f}", f"{g('rtg13.z0.c'):.2f}", "ONE NUMBER CANNOT FIT KIDS",
             "G11a FAILS EVEN AT THE UPPER BOUND", "FITTED", "never pooled", "rule 6 and P9 stay ADOPTED", "adopts nothing"]
    miss = [s for s in need1 if s not in A["p1"]]
    chk("A6 page one: banner, both words, the current 0.5-1.1 Mpc figure, the repair words", not miss, f"missing {miss}")
    blobs = {"tex": A["tex"], "pdf": A["pdftext"], "meta": json.dumps(A["meta"])}
    with zipfile.ZipFile(io.BytesIO(A["zip"])) as z:
        zb = {n: z.read(n) for n in z.namelist()}
    hits = [f"{k}:{s}" for k, b in blobs.items() for s in FORBID if s in b.lower()]
    hits += [f"zip:{n}:{s}" for n, b in zb.items() for s in FORBID[:1] if s.encode() in b]
    chk("A7 no forbidden string (home path, 'cold dark matter', favour / rule out, adopt) in note, PDF text, metadata; no home path in the archive",
        not hits, ", ".join(hits[:5]))
    zman = {n.split("/", 1)[1]: hashlib.sha256(b).hexdigest() for n, b in zb.items()}
    chk("A8 archive = manifest", zman == A["man"], f"{len(zman)} files")
    md = A["meta"]["metadata"]; rel = {r["identifier"] for r in md.get("related_identifiers", [])}; d = md["description"]
    lo05, hi05 = min(g("iso1.c.g05"), g("iso1.a.g05")), max(g("iso1.c.g05"), g("iso1.a.g05"))
    lo13, hi13 = min(g("iso1.c.g13"), g("iso1.a.g13")), max(g("iso1.c.g13"), g("iso1.a.g13"))
    sig = [g(f"iso1.{f}.{k}_sig") for f in "ca" for k in ("g05", "g13")]
    zg = [g(k) for k in F if k.startswith("rtg13.shiftgen.")]
    bud = [g(f"osk1.budget.{f}.{t}") for f in "ca" for t in ("TA", "TB")]
    chis = [g("iso1.c.chi2"), g("iso1.a.chi2")]
    figs = [("0.18 dex", round(lo05, 2) == 0.18 == round(hi05, 2)), ("0.27 dex", round(lo13, 2) == 0.27 == round(hi13, 2)),
            ("(6-8 sigma)", 6 <= min(sig) and max(sig) <= 8), (f"Z = {g('rtg13.z0.c'):.2f}", True),
            (f"Z {min(zg):.2f}-{max(zg):.2f}", True),
            ("18-31 %", round(min(bud)) == 18 and round(max(bud)) == 31), ("196-199", round(min(chis)) == 196 and round(max(chis)) == 199),
            (f"only {g('rtg13.widen_margin_lo'):.2f}-{g('rtg13.widen_margin_hi'):.2f} in Z", True),
            (f"mu_K = 1e{int(g('p9.muK_exp'))} per Mpc", True)]
    badf = [s for s, ok in figs if s not in d or not ok]
    chk("A9 metadata: PAPER72 v1.8 and CLS1 related; new standalone record; banner; every summary figure consistent with the facts",
        {"10.5281/zenodo.24667539", "10.5281/zenodo.24764103"} <= rel and "not a new version" in A["meta"]["built_from"]["record"]
        and "none is blind" in d and "No registered word changes" in d and d.rstrip("</p>").endswith("Adopts nothing.")
        and md["creators"] and md["license"] == "cc-by-4.0" and not badf, f"figures not consistent {badf}")
    return out

def report(res, tag):
    lines = [f"  [{'PASS' if ok else 'FAIL'}] {n}" + (f"  ({m})" if m else "") for n, ok, m in res]
    npass = sum(ok for _, ok, _ in res); return lines, npass == len(res), f"{tag}: {'PASS' if npass == len(res) else 'FAIL'} ({npass} of {len(res)} checks pass)"

A = load()
if "--twin" not in sys.argv:
    lines, ok, last = report(audit(A), "AUDIT")
    txt = "\n".join(["FBL1 deposit audit"] + lines + [last]); print(txt)
    open(os.path.join(HERE, "FBL1_audit.out"), "w").write(txt + "\n"); sys.exit(0 if ok else 1)
TW = []
B = copy.deepcopy(A); B["F"]["iso1.c.g05"] = B["F"]["iso1.c.g05"] + 0.01; TW.append(("T-a a fact moved off its lane file", B))
B = copy.deepcopy(A); B["p1"] = B["p1"].replace("none is blind", "all are blind"); TW.append(("T-b the not-blind banner dropped from page one", B))
B = copy.deepcopy(A); B["tex"] += "\nThe data favour LCDM.\n"; TW.append(("T-c forbidden wording in the note", B))
B = copy.deepcopy(A); B["meta"]["metadata"]["related_identifiers"] = B["meta"]["metadata"]["related_identifiers"][1:]; TW.append(("T-d PAPER72 missing from related works", B))
k0 = next(k for k in A["man"] if not k.startswith(KIT_DIR)); B = copy.deepcopy(A); B["disk"][k0] = "0" * 64; TW.append(("T-e a lane file edited after its commit", B))
B = copy.deepcopy(A); B["lean"] = re.sub(r"(/- fact iso1\.c\.g05_sig -/ \()([^ ]+)", lambda m: m.group(1) + "1.9", B["lean"], count=1); TW.append(("T-f a Lean literal off its fact", B))
B = copy.deepcopy(A); B["meta"]["metadata"]["description"] = B["meta"]["metadata"]["description"].replace("cold dark energy outside", "cold dark matter outside"); TW.append(("T-g 'cold dark matter' in the metadata", B))
B = copy.deepcopy(A); B["meta"]["metadata"]["description"] = B["meta"]["metadata"]["description"].replace("18-31 %", "8-31 %"); TW.append(("T-h a summary figure off the facts", B))
out = ["FBL1 deposit audit twins"]; nb = 0
for name, B in TW:
    _, ok, last = report(audit(B), "twin"); nb += (not ok); out.append(f"  {name}: {'BITES' if not ok else 'DOES NOT BITE'} ({last})")
out.append(f"{nb} of {len(TW)} twins bite"); print("\n".join(out))
open(os.path.join(HERE, "FBL1_audit_MUTATE.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if nb == len(TW) else 1)
