#!/usr/bin/env python3
"""ARA2 deposit kit (owner decision 2026-12-02l; FROZEN_CRITERIA section 6). The Gaia DR4 wide-binary fit carried NO
registered label when this was written.

  python3 -B ara2_publish.py --check     gates only: no network, the token is not read; writes ARA2.zenodo.json and the manifest
  python3 -B ara2_publish.py --publish   gates, the owner's go file, then a NEW Zenodo record (never a version of
                                         10.5281/zenodo.24760341); reads the token where the owner keeps it, never prints it
  add --resume <deposition id> to finish a draft that a failed run left behind

Gates, in order (any failure refuses and contacts nothing):
  G1 build: the PDF exists, its TeX build log has no error, and its sha256 equals the manifest written at --check
  G2 audit: ara2_audit.py exits 0
  G3 twins: every planted error is caught (derivation T1, T2a, T2b; solver T3b; audit AT1-AT3; ARA1 TA1-TB3); the
     far-boundary twin T3 is reported as not biting (DEPARTURES.md D1)
  G4 Lean: lean/compile.txt ends 'exit 0' and lean/compile_MUTATE.txt ends 'exit 1'
  G5 checks: ara2_derive.py, q2_aqual_new.py and ara2_verify_si.py outputs end in their PASS lines
  G6 files: no home path or e-mail address in the PDF, the TeX or the metadata
  G7 (publish only) the owner's go file OWNER_GO_ARA2_PUBLISH.md exists, written after the owner's yes in the session
     chat, quoting those words
HTTP helpers and token() are imported read-only from the earlier deposit kit, as the DR4RES1 kit does.
"""
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PDF = os.path.join(HERE, "paper", "ARA2_paper.pdf")
TEXF = os.path.join(HERE, "paper", "ARA2_paper.tex")
META = os.path.join(HERE, "ARA2.zenodo.json")
MAN = os.path.join(HERE, "ARA2_manifest.json")
GO = os.path.join(HERE, "OWNER_GO_ARA2_PUBLISH.md")
RECORD = os.path.join(HERE, "ARA2_publish_record.json")
CREATORS_FROM = os.path.join(ROOT, "closure_2026_11_28/LFL1_like_for_like_milky_way/DR4OC1_v1_2.zenodo.json")
HELP = os.path.join(ROOT, "closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_zenodo_publish.py")


def refuse(msg):
    sys.exit("REFUSED: " + msg + " -- Zenodo not contacted, token not read")


def last_line(path):
    lines = [l for l in open(path, encoding="utf-8").read().splitlines() if l.strip()]
    return lines[-1] if lines else ""


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def metadata():
    F = json.load(open(os.path.join(HERE, "ara2_facts.json")))
    src = json.load(open(CREATORS_FROM))["metadata"]
    # 2026-12-03: title and description brought into line with the revised paper (title and page one of 017c535938);
    # the label sentence quotes the paper's page one (registered label UNDECIDED on both footings).
    desc = (
        "<p><b>This construction fails.</b> One covariant action (general relativity plus a preferred foliation, the "
        "khronon, whose acceleration enters one function) whose slow weak-field limit, for a system at rest in the clock "
        "field, is exactly the wide-binary law registered before Gaia DR4 (Arm A: one-field AQUAL with "
        "nu = 1/(1 - exp(-sqrt y)), no length), with a0 = (1/2) c sqrt(G rho_Lambda), kappa = 1/2 FITTED. For a Sun at rest "
        f"its Solar-System external-field quadrupole is {F['Q2_canonical_p']} s^-2 (canonical) and {F['Q2_alt_p']} s^-2 (alt), "
        f"{F['park_canonical_p']}x and {F['park_alt_p']}x the Park et al. 2026 two-sigma bound: FAILS. For the real Sun and "
        "real wide binaries, which move through the clock field at more than 220 km/s, its own equations strip the effect "
        "and both go Newtonian. Carried by this clock, the kernel violates the clock-inertia condition (a ghost or tachyon): "
        "FAILS. It also fails the CMB without a cold component, leaves clusters short, and its clock constraint acts "
        "instantaneously. It recovers general relativity at high acceleration, sends gravitational waves at c, bends light "
        "by the same potential that moves matter and has no dark-matter particle.</p>"
        "<p>Written on 2 December 2026, the night Gaia DR4's first wide-binary number came in "
        f"({F['g_can']} +- {F['s_can']} canonical, {F['g_alt']} +- {F['s_alt']} alt, statistical error; "
        "DOI 10.5281/zenodo.24760341). The registered label is UNDECIDED on both footings: with the systematic error added "
        "the fit sits +2.19 / +2.75 standard errors from Newton and 0.38 / 0.60 below the bare law's floor, so the "
        "registered test excludes neither. The adopted theory of the research record remains form B unless its owner "
        "decides otherwise. The paper adopts nothing and does not say that the data support the theory. AI-assisted "
        "research programme; not peer reviewed. Footings never pooled.</p>")
    return {"metadata": {
        "upload_type": "publication", "publication_type": "workingpaper", "language": "eng",
        "title": ("The Bare a0 Law Made Relativistic: One Action, Which Fails the Solar System at Rest, Goes Newtonian in "
                  "Motion and Is Unhealthy"),
        "version": "1.0", "creators": src["creators"], "description": desc,
        "keywords": ["modified gravity", "MOND", "khronon", "AQUAL", "wide binaries", "Gaia DR4", "Cassini quadrupole",
                     "negative results"],
        "license": src["license"],
        "related_identifiers": [{"identifier": "10.5281/zenodo.24760341", "relation": "references",
                                 "resource_type": "publication-workingpaper"}]},
        "built_from": {"creators_keywords_license": os.path.relpath(CREATORS_FROM, ROOT)}}


def gates(publish):
    log = open(os.path.join(HERE, "paper", "ARA2_paper_build.txt")).read()
    if not os.path.isfile(PDF) or "error:" in log.lower():
        refuse("G1 build")
    if publish:
        if not os.path.isfile(MAN) or json.load(open(MAN))["pdf_sha256"] != sha(PDF):
            refuse("G1 the PDF is not the one the --check run recorded")
    print("G1 build passed")
    r = subprocess.run([sys.executable, "-B", os.path.join(HERE, "ara2_audit.py")], capture_output=True, text=True)
    if r.returncode != 0:
        refuse("G2 audit: " + (r.stdout.strip().splitlines() or ["?"])[-1])
    print("G2 audit passed")
    tw = {
        "ara2_derive_TWIN_T1.out": "check(s) FAIL", "ara2_derive_TWIN_T2a.out": "check(s) FAIL",
        "ara2_derive_TWIN_T2b.out": "check(s) FAIL", "q2_aqual_new_TWIN_T3B.out": "controls FAIL",
        "twins/audit_twins_summary.out": "every audit twin is caught",
    }
    for f, want in tw.items():
        if want not in last_line(os.path.join(HERE, f)):
            refuse(f"G3 twin {f}")
    if "every twin is caught" not in last_line(os.path.join(ROOT, "closure_2026_12_03/ARA1_arm_a_relativistic_inventory/twins/twins_summary.out")):
        refuse("G3 ARA1 twins")
    print("G3 twins passed (T3 on the far boundary did not bite; reported in DEPARTURES.md D1)")
    if last_line(os.path.join(HERE, "lean", "compile.txt")) != "exit 0" or last_line(os.path.join(HERE, "lean", "compile_MUTATE.txt")) != "exit 1":
        refuse("G4 Lean")
    print("G4 Lean passed")
    for f, want in (("ara2_derive.out", "all checks PASS"), ("q2_aqual_new.out", "controls PASS"),
                    ("ara2_verify_si.out", "every independent check PASS")):
        if want not in last_line(os.path.join(HERE, f)):
            refuse(f"G5 {f}")
    print("G5 checks passed")
    meta = metadata()
    on_disk = json.loads(json.dumps(meta))
    on_disk["metadata"]["creators"] = "copied in memory at publish time from " + meta["built_from"]["creators_keywords_license"]
    json.dump(on_disk, open(META, "w"), indent=1, ensure_ascii=False)          # no personal name in the repository
    home = os.path.expanduser("~").encode()
    for p in (PDF, TEXF):
        b = open(p, "rb").read()
        if ("/" + "Users" + "/").encode() in b or home in b or re.search(rb"[\w.]+@[\w-]+\.(com|org|net|edu)", b):
            refuse(f"G6 {p}")
    mb = json.dumps(meta["metadata"]["description"]).encode()
    if ("/" + "Users" + "/").encode() in mb or home in mb:
        refuse("G6 metadata")
    print("G6 files passed")
    if publish:
        if not os.path.isfile(GO):
            refuse("G7 the owner's go file is missing: ask the owner in the session chat first")
        print("G7 owner's go file present")
    else:
        json.dump({"pdf": os.path.relpath(PDF, ROOT), "pdf_sha256": sha(PDF), "tex_sha256": sha(TEXF),
                   "facts_sha256": sha(os.path.join(HERE, "ara2_facts.json"))}, open(MAN, "w"), indent=1)
        print("manifest written")
    return meta["metadata"]


def helpers():
    spec = importlib.util.spec_from_file_location("dr4rec1_pub", HELP)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def publish(meta):
    if os.path.isfile(RECORD):
        refuse("ARA2_publish_record.json exists: already published")
    P = helpers()
    req, BASE = P.req, P.BASE
    tok = P.token()                                   # read where the owner keeps it; never printed
    fn = os.path.basename(PDF)
    local = {fn: (hashlib.md5(open(PDF, "rb").read()).hexdigest(), os.path.getsize(PDF))}
    if "--resume" in sys.argv:
        dep_id = sys.argv[sys.argv.index("--resume") + 1]
        st, dep = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
    else:
        st, dep = req("POST", f"{BASE}/deposit/depositions", tok, data={})
        if st not in (200, 201):
            sys.exit(f"create failed [{st}]")
        dep_id = dep["id"]
    print(f"draft {dep_id} (a new record); rerun with --resume {dep_id} if anything below fails")

    def server_files():
        s, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if s == 200 else {}
    if server_files().get(fn) != local[fn]:
        st, _ = req("PUT", f"{dep['links']['bucket']}/{fn}", tok, raw=open(PDF, "rb").read(), ctype="application/octet-stream", tries=1)
        if server_files().get(fn) != local[fn]:
            sys.exit(f"upload of {fn} not confirmed (PUT {st}); rerun with --resume {dep_id}")
    if server_files() != local:
        sys.exit(f"draft files {server_files()} are not exactly {local}; refusing to publish")
    print(f"read back (draft): {fn} md5 {local[fn][0]}, {local[fn][1]} bytes, equal")
    st, _ = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201):
        sys.exit(f"metadata failed [{st}]; rerun with --resume {dep_id}")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        vst, vd = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if vst == 200 and vd.get("submitted"):
            pub = vd
        else:
            sys.exit(f"NOT published [{st}]; rerun with --resume {dep_id}")
    after = server_files()
    print("read back (published): " + ("equal" if after == local else f"DIFFERS {after}"))
    doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    json.dump(dict(record="ARA2 paper (decision 2026-12-02l)", deposition_id=int(dep_id), doi=doi,
                   concept_recid=pub.get("conceptrecid"), concept_doi=pub.get("conceptdoi"),
                   files=[dict(name=fn, md5=local[fn][0], bytes=local[fn][1])]), open(RECORD, "w"), indent=1)
    print(f"PUBLISHED  DOI = {doi}  deposition {dep_id}; wrote ARA2_publish_record.json")


if __name__ == "__main__":
    if "--check" in sys.argv:
        gates(False)
        print("RESULT: every gate passed (check mode; nothing sent)")
    elif "--publish" in sys.argv:
        publish(gates(True))
    else:
        sys.exit(__doc__)
