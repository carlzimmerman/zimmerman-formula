#!/usr/bin/env python3
"""L189Z1 deposit kit, step 2: audit (and, with --twin, the twins that must make it fail).

  python3 -I -B closure_2026_12_03/L189Z1_highz_btfr_zero_point/deposit/L189Z1_audit.py          -> L189Z1_audit.out, last line "AUDIT: PASS (n of n checks pass)"
  python3 -I -B closure_2026_12_03/L189Z1_highz_btfr_zero_point/deposit/L189Z1_audit.py --twin   -> each twin must fail at least one check; last line "k of k twins bite"

Checks the facts against the lane's outputs (re-derived here, not copied from the build), every Lean literal against the
facts, the compile logs, the note's page-one statements (from the PDF's own text), the archive against its manifest and the
committed lane files, the metadata (related DOIs, new standalone record), and the absence of home paths and of any mention
of private proposal folders. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
"""
import copy, hashlib, io, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); ROOT = os.path.abspath(os.path.join(LANE, "..", ".."))
LANE_REL = os.path.relpath(LANE, ROOT)
PDF = "L189Z1_highz_btfr_zero_point_2026.pdf"; TEX = PDF.replace(".pdf", ".tex"); ZIP = "L189Z1_archive_2026.zip"
FORBID = ("/Users/", "jwst_cycle", "cycle6_proposal", "cycle7_proposal", "proposal folder")

def load():
    import fitz
    d = fitz.open(os.path.join(HERE, PDF))
    return dict(F=json.load(open(os.path.join(HERE, "L189Z1_facts.json"))), R=json.load(open(os.path.join(LANE, "l189z1.json"))),
                CK=json.load(open(os.path.join(LANE, "l189z1_check.json"))), lean=open(os.path.join(HERE, "L189Z1.lean")).read(),
                mut=open(os.path.join(HERE, "L189Z1_MUTATE.lean")).read(), c=open(os.path.join(HERE, "compile.txt")).read(),
                cm=open(os.path.join(HERE, "compile_MUTATE.txt")).read(), tex=open(os.path.join(HERE, TEX)).read(),
                p1=" ".join(d[0].get_text().split()), pdftext=" ".join(" ".join(p.get_text() for p in d).split()),
                meta=json.load(open(os.path.join(HERE, "L189Z1.zenodo.json"))), build=open(os.path.join(HERE, "L189Z1_build.out")).read(),
                man=json.load(open(os.path.join(HERE, "L189Z1_archive_manifest.json"))), zip=open(os.path.join(HERE, ZIP), "rb").read())

def audit(A):
    out = []
    def chk(name, ok, msg=""): out.append((name, bool(ok), msg))
    F, R = A["F"], A["R"]
    chk("A1 build ends BUILD: FINAL", A["build"].strip().splitlines()[-1] == "BUILD: FINAL")
    # A2 facts re-derived from the lane's outputs
    bad = []
    for ft in ("canonical", "alt"):
        for cs in ("Lambda", "DESI-mid", "DESI-hi"):
            w = R["words"][f"{ft}|{cs}"]
            for k, v, nd in (("DBmax", w["Delta_B_max"], 4), ("gap", w["gap_lcdm"], 3), ("gapH", w["gap_hubble"], 3)):
                if abs(F[f"w.{ft}.{cs}.{k}"] - v) > 0.6 * 10 ** -nd: bad.append(f"w.{ft}.{cs}.{k}")
            if F[f"w.{ft}.{cs}.word"] != w["word_lcdm"]: bad.append(f"w.{ft}.{cs}.word")
        if abs(F[f"g.{ft}.9.0_8"] - R["grid"][f"2.5|{ft}"]["9.0|8"]["Lambda"]["Delta"]) > 6e-5: bad.append(f"g.{ft}")
        if abs(F[f"t2.{ft}"] - R["twin_T2"][ft]["Delta"]) > 6e-4: bad.append(f"t2.{ft}")
    for i, d in enumerate(("m", "0", "p")):
        if abs(F[f"kl.dm14_{d}"] - R["rivals"]["2.5"]["dm14_1e12"][i]) > 6e-4: bad.append(f"kl.dm14_{d}")
    if abs(F["kl.lo"] - R["rivals"]["2.5"]["lcdm_lo"]) > 6e-4 or abs(F["kl.hi"] - R["rivals"]["2.5"]["lcdm_hi"]) > 6e-4: bad.append("kl")
    if F["kl.passed"] is not False or F["rule.lcdm_lo_used"] != 0.23: bad.append("kl.rule")
    if abs(F["check.worst"] - A["CK"]["worst_dex"]) > 0.06 * A["CK"]["worst_dex"] + 1e-30: bad.append("check.worst")
    chk("A2 facts re-derived from l189z1.json / l189z1_check.json", not bad, ", ".join(bad))
    # A3 Lean literals equal facts
    lits = re.findall(r"/- fact ([^ ]+) -/ \(([^ ]+) : ℝ\)", A["lean"]); bad3 = []
    for k, v in lits:
        if k not in F or abs(float(v) - float(F[k])) > 1e-12 * max(1.0, abs(float(F[k]))) + (1e-18 if abs(float(F[k])) < 1e-6 else 0): bad3.append(k)
    chk("A3 every Lean literal equals its fact", lits and not bad3, f"{len(lits)} literals; bad {bad3[:5]}")
    nth = A["lean"].count("\ntheorem ")
    chk("A4 certificate compiles; mutant fails on every theorem", A["c"].strip().endswith("exit 0") and "error" not in A["c"]
        and not A["cm"].strip().endswith("exit 0") and A["cm"].count("error") >= nth == A["mut"].count("\ntheorem ") and nth > 0, f"{nth} theorems")
    p1 = A["p1"]
    need1 = ["DOES NOT SEPARATE", f"{F['w.canonical.Lambda.gap']:.3f} / {F['w.alt.Lambda.gap']:.3f}", "beyond its own third caustic",
             "K-L FAILS", f"+{F['kl.lo']:.3f} to +{F['kl.hi']:.3f}", "not PAPER14", "+0.23 to +0.46", "gap of 0.23 dex", "FITTED", "never pooled", "ADOPTED", "adopts nothing"]
    miss = [s for s in need1 if s not in p1]
    chk("A5 page one states the Lambda word (0.161 / 0.191, beyond R_3, targets 0.23) and the K-L FAIL (+0.096 to +0.580)", not miss, f"missing {miss}")
    blobs = {"tex": A["tex"], "pdf": A["pdftext"], "meta": json.dumps(A["meta"])}
    with zipfile.ZipFile(io.BytesIO(A["zip"])) as z:
        names = z.namelist(); zb = {n: z.read(n) for n in names}
    hits = [f"{k}:{s}" for k, b in blobs.items() for s in FORBID if s in b] + [f"zip:{n}:{s}" for n, b in zb.items() for s in FORBID if s.encode() in b]
    chk("A6 no home path and no private proposal folder anywhere (note, PDF text, metadata, archive)", not hits, ", ".join(hits[:5]))
    zman = {n.split("/", 1)[1]: hashlib.sha256(b).hexdigest() for n, b in zb.items()}
    committed = {}
    for fn in A["man"]:
        r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{LANE_REL}/{fn}"], capture_output=True)
        committed[fn] = hashlib.sha256(r.stdout).hexdigest() if r.returncode == 0 else None
    chk("A7 archive = manifest = the lane files committed at HEAD", zman == A["man"] and all(committed[k] == v for k, v in A["man"].items()),
        f"{len(zman)} files; uncommitted or different: {[k for k, v in A['man'].items() if committed[k] != v]}")
    md = A["meta"]["metadata"]; rel = {r["identifier"] for r in md.get("related_identifiers", [])}
    chk("A8 metadata: PAPER14 v2 and the frozen test related; new standalone record; required statements",
        {"10.5281/zenodo.22961490", "10.5281/zenodo.22563139"} <= rel and "new version" not in A["meta"]["built_from"]["record"].replace("not a new version", "")
        and "DOES NOT SEPARATE" in md["description"] and "K-L FAILS" in md["description"] and "+0.096 to +0.580" in md["description"]
        and md["description"].rstrip("</p>").endswith("Adopts nothing.") and md["creators"] and md["license"] == "cc-by-4.0")
    chk("A9 the note's tables match the facts (PDF text)", all(s in A["pdftext"] for s in (
        f"{F['w.canonical.Lambda.gap']:.3f} DOES NOT SEPARATE", f"{F['w.alt.DESI-mid.gap']:.3f} SEPARATES AT 0.10 ONLY", "10 of 11 checks pass")))
    return out

def report(res, tag):
    lines = [f"  [{'PASS' if ok else 'FAIL'}] {n}" + (f"  ({m})" if m else "") for n, ok, m in res]
    npass = sum(ok for _, ok, _ in res); return lines, npass == len(res), f"{tag}: {'PASS' if npass == len(res) else 'FAIL'} ({npass} of {len(res)} checks pass)"

A = load()
if "--twin" not in sys.argv:
    lines, ok, last = report(audit(A), "AUDIT")
    txt = "\n".join(["L189Z1 deposit audit"] + lines + [last]); print(txt)
    open(os.path.join(HERE, "L189Z1_audit.out"), "w").write(txt + "\n"); sys.exit(0 if ok else 1)
TW = []
B = copy.deepcopy(A); B["F"]["w.canonical.Lambda.gap"] = 0.261; TW.append(("T-a a fact moved (canonical Lambda gap 0.161 -> 0.261)", B))
B = copy.deepcopy(A); B["p1"] = B["p1"].replace("K-L FAILS", "K-L"); TW.append(("T-b the K-L FAIL dropped from page one", B))
B = copy.deepcopy(A); B["meta"]["metadata"]["description"] += "<p>/Users/someone</p>"; TW.append(("T-c a home path in the metadata", B))
B = copy.deepcopy(A); B["meta"]["metadata"]["related_identifiers"] = B["meta"]["metadata"]["related_identifiers"][1:]; TW.append(("T-d PAPER14 v2 missing from related works", B))
B = copy.deepcopy(A); B["lean"] = B["lean"].replace("(0.161 : ℝ)", "(0.171 : ℝ)", 1); TW.append(("T-e a Lean literal off its fact", B))
out = ["L189Z1 deposit audit twins"]; nb = 0
for name, B in TW:
    _, ok, last = report(audit(B), "twin"); nb += (not ok); out.append(f"  {name}: {'BITES' if not ok else 'DOES NOT BITE'} ({last})")
out.append(f"{nb} of {len(TW)} twins bite"); print("\n".join(out))
open(os.path.join(HERE, "L189Z1_audit_MUTATE.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if nb == len(TW) else 1)
