#!/usr/bin/env python3
"""DR4XA1 deposit kit, step 2: audit (and, with --twin, the twins that must make it fail).

  python3 -I -B closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_audit.py          -> DR4XA1_audit.out, last line "AUDIT: PASS (n of n checks pass)"
  python3 -I -B closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_audit.py --twin   -> each twin must fail at least one check; "k of k twins bite"

Checks: the facts re-read in a fresh process from the lanes' committed outputs; every source file committed at HEAD and
unchanged on disk; every Lean literal against the facts; the compile logs; page one's statements and the POST HOC banner
(PDF text); the archive against its manifest and against HEAD; the metadata (related DOIs, new standalone record, banner);
no home path and no private proposal folder anywhere. POST HOC, information only. kappa = 1/2 FITTED. Adopts nothing.
"""
import copy, hashlib, io, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); ROOT = os.path.abspath(os.path.join(LANE, "..", ".."))
PDF = "DR4XA1_dr4_excess_anatomy_2026.pdf"; TEX = PDF.replace(".pdf", ".tex"); ZIP = "DR4XA1_archive_2026.zip"
FORBID = ("/Users/", "jwst_cycle", "cycle6_proposal", "cycle7_proposal", "proposal folder")

def head_sha(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True)
    return hashlib.sha256(r.stdout).hexdigest() if r.returncode == 0 else None

def load():
    import fitz
    d = fitz.open(os.path.join(HERE, PDF))
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "DR4XA1_sources.py")], capture_output=True, text=True, cwd=ROOT)
    fresh = json.loads(r.stdout) if r.returncode == 0 else {}
    man = json.load(open(os.path.join(HERE, "DR4XA1_archive_manifest.json")))
    return dict(F=json.load(open(os.path.join(HERE, "DR4XA1_facts.json"))), fresh=fresh, lean=open(os.path.join(HERE, "DR4XA1.lean")).read(),
                mut=open(os.path.join(HERE, "DR4XA1_MUTATE.lean")).read(), c=open(os.path.join(HERE, "compile.txt")).read(),
                cm=open(os.path.join(HERE, "compile_MUTATE.txt")).read(), tex=open(os.path.join(HERE, TEX)).read(),
                p1=" ".join(d[0].get_text().split()), pdftext=" ".join(" ".join(p.get_text() for p in d).split()),
                meta=json.load(open(os.path.join(HERE, "DR4XA1.zenodo.json"))), build=open(os.path.join(HERE, "DR4XA1_build.out")).read(),
                man=man, head={k: head_sha(k) for k in man},
                disk={k: hashlib.sha256(open(os.path.join(ROOT, k), "rb").read()).hexdigest() for k in man},
                zip=open(os.path.join(HERE, ZIP), "rb").read())

def audit(A):
    out = []
    def chk(name, ok, msg=""): out.append((name, bool(ok), msg))
    F = A["F"]
    chk("A1 build ends BUILD: FINAL", A["build"].strip().splitlines()[-1] == "BUILD: FINAL")
    lane_keys = [k for k in F if not k.startswith("rule.")]
    bad = [k for k in lane_keys if A["fresh"].get(k) != F[k]]
    chk("A2 facts re-read in a fresh process from the lanes' outputs equal DR4XA1_facts.json", A["fresh"] and not bad, f"{len(lane_keys)} facts; differ {bad[:5]}")
    src = [k for k in A["man"] if "DR4XA1_excess_anatomy_note" not in k]
    nc = [k for k in src if A["head"][k] is None or A["head"][k] != A["disk"][k] or A["disk"][k] != A["man"][k]]
    chk("A3 every archived lane file is committed at HEAD and unchanged on disk", src and not nc, f"{len(src)} files; not clean {nc[:5]}")
    lits = re.findall(r"/- fact ([^ ]+) -/ \(([^ ]+) : ℝ\)", A["lean"]); bad4 = [k for k, v in lits if k not in F or abs(float(v) - float(F[k])) > 1e-12 * max(1.0, abs(float(F[k])))]
    chk("A4 every Lean literal equals its fact", lits and not bad4, f"{len(lits)} literals; bad {bad4[:5]}")
    nth = A["lean"].count("\ntheorem ")
    chk("A5 certificate compiles; mutant fails on every theorem", A["c"].strip().endswith("exit 0") and "error" not in A["c"]
        and not A["cm"].strip().endswith("exit 0") and A["cm"].count("error") >= nth == A["mut"].count("\ntheorem ") and nth > 0, f"{nth} theorems")
    need1 = ["POST HOC, information only", "No registered word changes", "NO WORD", "UNDECIDED", f"{F['reg.gamma.c']:.4f}", f"{F['cs1.gamma.c']:.4f}",
             f"{F['sx1.close.val']:+.4f}", "Newtonian", "fainter star", "not yet separable from companions", "FITTED", "never pooled", "adopts nothing"]
    miss = [s for s in need1 if s not in A["p1"]]
    chk("A6 page one carries the POST HOC banner, the registered UNDECIDED, the close-pool excess and the open rise", not miss, f"missing {miss}")
    blobs = {"tex": A["tex"], "pdf": A["pdftext"], "meta": json.dumps(A["meta"])}
    with zipfile.ZipFile(io.BytesIO(A["zip"])) as z:
        zb = {n: z.read(n) for n in z.namelist()}
    hits = [f"{k}:{s}" for k, b in blobs.items() for s in FORBID if s in b] + [f"zip:{n}:{s}" for n, b in zb.items() for s in FORBID if s.encode() in b]
    chk("A7 no home path and no private proposal folder (note, PDF text, metadata, archive)", not hits, ", ".join(hits[:5]))
    zman = {n.split("/", 1)[1]: hashlib.sha256(b).hexdigest() for n, b in zb.items()}
    chk("A8 archive = manifest", zman == A["man"], f"{len(zman)} files")
    md = A["meta"]["metadata"]; rel = {r["identifier"] for r in md.get("related_identifiers", [])}
    chk("A9 metadata: results record, closure statement and DR5 prereg related; new standalone record; banner",
        {"10.5281/zenodo.24763220", "10.5281/zenodo.24764103", "10.5281/zenodo.24764094"} <= rel
        and "not a new version" in A["meta"]["built_from"]["record"] and "POST HOC" in md["description"] and "No registered word changes" in md["description"]
        and md["description"].rstrip("</p>").endswith("Adopts nothing.") and md["creators"] and md["license"] == "cc-by-4.0")
    return out

def report(res, tag):
    lines = [f"  [{'PASS' if ok else 'FAIL'}] {n}" + (f"  ({m})" if m else "") for n, ok, m in res]
    npass = sum(ok for _, ok, _ in res); return lines, npass == len(res), f"{tag}: {'PASS' if npass == len(res) else 'FAIL'} ({npass} of {len(res)} checks pass)"

A = load()
if "--twin" not in sys.argv:
    lines, ok, last = report(audit(A), "AUDIT")
    txt = "\n".join(["DR4XA1 deposit audit"] + lines + [last]); print(txt)
    open(os.path.join(HERE, "DR4XA1_audit.out"), "w").write(txt + "\n"); sys.exit(0 if ok else 1)
TW = []
B = copy.deepcopy(A); B["F"]["sx1.close.val"] = B["F"]["sx1.close.val"] + 0.01; TW.append(("T-a a fact moved off its lane output", B))
B = copy.deepcopy(A); B["p1"] = B["p1"].replace("POST HOC, information only", "PRE-REGISTERED"); TW.append(("T-b the POST HOC banner dropped from page one", B))
B = copy.deepcopy(A); B["meta"]["metadata"]["description"] += "<p>/Users/someone</p>"; TW.append(("T-c a home path in the metadata", B))
B = copy.deepcopy(A); B["meta"]["metadata"]["related_identifiers"] = B["meta"]["metadata"]["related_identifiers"][1:]; TW.append(("T-d the results record missing from related works", B))
k0 = next(iter(B["man"])); B = copy.deepcopy(A); B["disk"][k0] = "0" * 64; TW.append(("T-e a source file edited after its commit", B))
B = copy.deepcopy(A); B["lean"] = re.sub(r"(/- fact sx1\.close\.val -/ \()([^ ]+)", lambda m: m.group(1) + "0.9", B["lean"], count=1); TW.append(("T-f a Lean literal off its fact", B))
out = ["DR4XA1 deposit audit twins"]; nb = 0
for name, B in TW:
    _, ok, last = report(audit(B), "twin"); nb += (not ok); out.append(f"  {name}: {'BITES' if not ok else 'DOES NOT BITE'} ({last})")
out.append(f"{nb} of {len(TW)} twins bite"); print("\n".join(out))
open(os.path.join(HERE, "DR4XA1_audit_MUTATE.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if nb == len(TW) else 1)
