#!/usr/bin/env python3
"""DR4FIRST1 inventory: every DR4 lane of closure_2026_12_02/ and closure_2026_12_03/, whether a published record already
holds it (FROZEN_CRITERIA.md section 2), with the proof (manifest key and sha256, note-source token), and the origin/main
commits and dates of its criteria and result files. Writes INVENTORY.md and DR4FIRST1_inventory.json. Reads only; no network.

  python3 -I -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_inventory.py

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import glob, hashlib, json, os, re, subprocess

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
LEDGER = "closure_2026_12_03/DR4LED2_lane_ledger/LEDGER_2026-12-03_v2.md"
RELEASE = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/"

def git(*a):
    r = subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True, text=True); return r.stdout.strip() if r.returncode == 0 else None
def gitb(*a):
    r = subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True); return r.stdout if r.returncode == 0 else None
def sha_head(rel):
    b = gitb("show", f"HEAD:{rel}"); return hashlib.sha256(b).hexdigest() if b is not None else None
def md5(rel): return hashlib.md5(open(os.path.join(ROOT, rel), "rb").read()).hexdigest()

# ---- published records (receipt with a DOI); archive manifests and note sources
D2 = "closure_2026_12_02/DR4RES1_results_deposit/"; X3 = "closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/"
RECORDS = []
r = json.load(open(os.path.join(ROOT, D2 + "DR4RES1_record_v2_0.json")))
m = json.load(open(os.path.join(ROOT, D2 + "DR4RES1_archive_manifest.json")))
zmd5 = [f["md5"] for f in r["files"] if f["name"] == "DR4RES1_archive_2026.zip"][0]
RECORDS.append(dict(rec="DR4RES1 v2.0", doi=r["doi"], receipt=D2 + "DR4RES1_record_v2_0.json", manifest=D2 + "DR4RES1_archive_manifest.json",
                    members={f["path"]: f["sha256"] for f in m["files"]}, tex=D2 + "DR4RES1_gaia_dr4_results_2026.tex",
                    zip_md5_equal=(md5(D2 + "DR4RES1_archive_2026.zip") == zmd5)))
r = json.load(open(os.path.join(ROOT, X3 + "DR4XA1_record.json")))
m = json.load(open(os.path.join(ROOT, X3 + "DR4XA1_archive_manifest.json")))
zmd5 = [f["md5"] for f in r["files"] if f["name"] == "DR4XA1_archive_2026.zip"][0]
RECORDS.append(dict(rec="DR4XA1", doi=r["doi"], receipt=X3 + "DR4XA1_record.json", manifest=X3 + "DR4XA1_archive_manifest.json",
                    members=m, tex=X3 + "DR4XA1_dr4_excess_anatomy_2026.tex", zip_md5_equal=(md5(X3 + "DR4XA1_archive_2026.zip") == zmd5)))
for rec, receipt, tex in (("CLS1", "closure_2026_12_02/CLS1_closure_statement_deposit/CLS1_record.json", "closure_2026_12_02/CLS1_closure_statement_deposit/CLS1_closure_statement_gaia_dr4_2026-12-02.tex"),
                          ("DR5PRE1", "closure_2026_12_02/DR5PRE1_dr5_prereg_deposit/DR5PRE1_record.json", "closure_2026_12_02/DR5PRE1_dr5_prereg_deposit/DR5PRE1_preregistration_dr5_clean_subset_2026-12-02.tex"),
                          ("ARA2", "closure_2026_12_03/ARA2_bare_law_relativistic_action/ARA2_publish_record.json", "closure_2026_12_03/ARA2_bare_law_relativistic_action/paper/ARA2_paper.tex"),
                          ("L189Z1", "closure_2026_12_03/L189Z1_highz_btfr_zero_point/deposit/L189Z1_record.json", "closure_2026_12_03/L189Z1_highz_btfr_zero_point/deposit/L189Z1_highz_btfr_zero_point_2026.tex"),
                          ("PAS", "closure_2026_12_02/paper_premise_a_steradian/DEPOSIT_RECORD.md", "closure_2026_12_02/paper_premise_a_steradian/PAS_premise_a_is_a_unit_2026_v1_0.tex")):
    txt = open(os.path.join(ROOT, receipt)).read(); doi = re.search(r"10\.5281/zenodo\.\d+", txt).group(0)
    RECORDS.append(dict(rec=rec, doi=doi, receipt=receipt, manifest=None, members={}, tex=tex, zip_md5_equal=None))
for R in RECORDS: R["tex_text"] = open(os.path.join(ROOT, R["tex"])).read()

# ---- ledger classes
led = open(os.path.join(ROOT, LEDGER)).read()
CLASS = {}
for blk in led.split("\n### ")[1:]:
    fm = re.search(r"- Folder: `([^`]+)`", blk); cm = re.search(r"- Class: (.+)", blk)
    if fm and cm: CLASS.setdefault(fm.group(1).rstrip("/"), cm.group(1).strip())

OUT = {  # FROZEN_CRITERIA.md section 1
    "theory, action or premise lane (no DR4 rows)": "ARA1 ARA3 ARA4 ARA6 AZT1 FBR1 ISO1 JSS1 KAV1 KFP1 KME1 KVR1 LNG1 LNG2 LSR1 RPS1 RTG10 RTG13 STF1 STF2 L189Z1 OORT1",
    "KiDS galaxy-lensing lane (no DR4 rows; landed after the criteria, departure D1)": "CRL1 OSK1",
    "fit of the framework's own parameter": "KAP1",
    "re-scoring of predictions on other lanes' numbers": "DR4HIS1 DR4HIS2",
    "combination of other lanes' numbers": "DR4MJ1",
    "forward model, forecast, target list, ledger or process record": "DR4TR1 DR4TS1 DR5F1 DR4TGT1 DR4LED2 DR4PAR1 DR4SF1",
}
OUTMAP = {lid: why for why, ids in OUT.items() for lid in ids.split()}
TOKEN = {"DR4CS1": "1.0525"}

def commits(rel):
    add = git("log", "origin/main", "--diff-filter=A", "--format=%h %cs", "--", rel)
    last = git("log", "origin/main", "-1", "--format=%h %cs", "--", rel)
    add = add.splitlines()[-1] if add else None
    on_origin = gitb("show", f"origin/main:{rel}") == gitb("show", f"HEAD:{rel}") and add is not None
    ladd = git("log", "--diff-filter=A", "--format=%h %cs", "--", rel); ladd = ladd.splitlines()[-1] if ladd else None
    llast = git("log", "-1", "--format=%h %cs", "--", rel)
    return dict(add=add, last=last, on_origin=on_origin, local_add=ladd, local_last=llast)

def deposited(lid, rel):
    proof = []; status = "NOT DEPOSITED"; s = sha_head(rel)
    for R in RECORDS:
        mem = R["members"].get(rel)
        tok = lid if re.search(r"(?<![A-Za-z0-9])" + re.escape(lid) + r"(?![A-Za-z0-9])", R["tex_text"]) else (TOKEN.get(lid) if TOKEN.get(lid) and TOKEN[lid] in R["tex_text"] else None)
        if mem is not None:
            if mem == s and tok:
                return "DEPOSITED (note and archive)", [f"{R['rec']} ({R['doi']}): `{R['manifest']}` holds `{rel}` with sha256 {mem[:16]}... = HEAD; note source `{R['tex']}` prints `{tok}`"]
            if mem == s:
                status = "ARCHIVE ONLY"; proof.append(f"{R['rec']} ({R['doi']}): `{R['manifest']}` holds `{rel}` with sha256 {mem[:16]}... = HEAD; note source `{R['tex']}` prints neither `{lid}` nor a headline token")
            else:
                status = "CHANGED SINCE DEPOSIT"; proof.append(f"{R['rec']}: `{R['manifest']}` holds `{rel}` with sha256 {mem[:16]}... != HEAD {s[:16]}...")
        elif tok:
            proof.append(f"{R['rec']} ({R['doi']}): note source `{R['tex']}` prints `{tok}` but its archive does not hold `{rel}`")
    if not proof: proof = ["no published archive holds the result file; no published note source names " + lid]
    return status, proof

rows = []
for res in sorted(glob.glob(os.path.join(ROOT, "closure_2026_12_0[23]", "*", "RESULT.md"))):
    rel = os.path.relpath(res, ROOT); folder = os.path.dirname(rel); lid = folder.split("/")[1].split("_")[0]
    if git("ls-files", "--error-unmatch", rel) is None:
        rows.append(dict(id=lid, folder=folder, result=rel, scope="OUT: no committed RESULT.md", status="-", proof=[])); continue
    crit = folder + "/FROZEN_CRITERIA.md"
    row = dict(id=lid, folder=folder, result=rel, sha256=sha_head(rel), ledger_class=CLASS.get(folder, "not in the ledger"),
               result_commits=commits(rel), criteria=crit if os.path.isfile(os.path.join(ROOT, crit)) else None)
    if row["criteria"]: row["criteria_commits"] = commits(crit)
    if lid in OUTMAP: row["scope"] = "OUT: " + OUTMAP[lid]
    else: row["scope"] = "IN: DR4 measurement lane"
    row["status"], row["proof"] = deposited(lid, rel)
    if row["scope"].startswith("OUT"):
        row["status"] = "not assessed (out of scope)"; row["proof"] = []
    first = open(res).read()[:1500]
    if row["ledger_class"] == "not in the ledger":
        row["part"] = "II" if re.search(r"POST HOC|[Ii]nformation only", first) else "UNPLACED"
    else:
        row["part"] = "I" if row["ledger_class"] == "REGISTERED" else "II"
    row["covered"] = row["scope"].startswith("IN") and row["status"] in ("ARCHIVE ONLY", "CHANGED SINCE DEPOSIT", "NOT DEPOSITED")
    rows.append(row)
for lid, fn, tok in (("REL-WB", "RESULT_WIDE_BINARIES_2026-12-02.md", "1.1375"), ("REL-R", "RESULT_WIDE_BINARIES_2026-12-02.md", "1.1033"),
                     ("REL-MW", "milky_way/RESULT_MILKY_WAY_2026-12-02.md", "7.72")):
    rel = RELEASE + fn; R = RECORDS[0]; mem = R["members"].get(rel)
    ok = mem == sha_head(rel) and tok in R["tex_text"]
    rows.append(dict(id=lid, folder=os.path.dirname(rel), result=rel, sha256=sha_head(rel), ledger_class="REGISTERED", scope="IN: DR4 measurement lane",
                     status="DEPOSITED (note and archive)" if ok else "CHECK BY HAND", covered=False, part="I", result_commits=commits(rel),
                     proof=[f"{R['rec']} ({R['doi']}): `{R['manifest']}` holds `{rel}` sha256 {'= HEAD' if mem == sha_head(rel) else 'NOT = HEAD'}; note source prints `{tok}`: {tok in R['tex_text']}"]))

COV = [x for x in rows if x.get("covered")]
json.dump(dict(records=[{k: v for k, v in R.items() if k not in ("members", "tex_text")} for R in RECORDS], lanes=rows,
               covered=[x["id"] for x in COV]), open(os.path.join(HERE, "DR4FIRST1_inventory.json"), "w"), indent=1)

L = ["# DR4FIRST1 INVENTORY: every Gaia DR4 lane of 2-3 December 2026 and whether a published record holds it", "",
     "Generated by `DR4FIRST1_inventory.py` (read-only; rules in `FROZEN_CRITERIA.md` sections 1-2). A lane is DEPOSITED when its",
     "RESULT.md is in a published record's archive manifest at the sha256 of HEAD AND that record's note source names the lane",
     "or prints its headline token. Commit hashes are origin/main commits with commit dates. kappa = 1/2 and 5.41 FITTED.",
     "Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.", "", "## Published records read", ""]
for R in RECORDS:
    L.append(f"- {R['rec']}: DOI {R['doi']} (receipt `{R['receipt']}`); archive manifest `{R['manifest'] or 'none (note only)'}`"
             + (f", archive md5 equal to the receipt's: {R['zip_md5_equal']}" if R["zip_md5_equal"] is not None else "") + f"; note source `{R['tex']}`")
def sect(title, sel):
    L.extend(["", f"## {title}", ""])
    for x in sel:
        rc = x.get("result_commits", {}); cc = x.get("criteria_commits", {})
        L.append(f"### {x['id']}  ({x['status']}; {x['scope']}; ledger class: {x.get('ledger_class', '-')}"
                 + (f"; note part {x['part']}" if x.get("covered") else "") + ")")
        L.append(f"- result `{x['result']}`" + (f" sha256 {x['sha256']}" if x.get("sha256") else ""))
        if rc: L.append(f"- result added {rc.get('add')}, last changed {rc.get('last')} (origin/main); HEAD copy on origin/main: {rc.get('on_origin')}")
        if cc: L.append(f"- criteria `{x['criteria']}` added {cc.get('add')} (origin/main)")
        for p in x["proof"]: L.append(f"- proof: {p}")
sect("Covered by the DR4FIRST1 note (in scope, not deposited)", COV)
sect("Already deposited (in scope)", [x for x in rows if x["scope"].startswith("IN") and x["status"].startswith("DEPOSITED")])
sect("Out of scope (FROZEN_CRITERIA.md section 1)", [x for x in rows if x["scope"].startswith("OUT")])
odd = [x for x in rows if x["scope"].startswith("IN") and not x.get("covered") and not x["status"].startswith("DEPOSITED")]
if odd: sect("Needs a person (status not settled by the rule)", odd)
L.extend(["", f"Covered: {len(COV)} lanes ({', '.join(x['id'] for x in COV)}).", ""])
open(os.path.join(HERE, "INVENTORY.md"), "w").write("\n".join(L) + "\n")
print(f"inventory: {len(rows)} rows; covered {len(COV)}: {' '.join(x['id'] for x in COV)}")
for x in rows: print(f"  {x['id']:8s} {x['status']:28s} {x['scope'][:40]:40s} part {x.get('part', '-')}")
