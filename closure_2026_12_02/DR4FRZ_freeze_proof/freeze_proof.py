#!/usr/bin/env python3
"""DR4FRZ freeze proof: mechanical provenance checks of the Gaia DR4 frozen set.

Run from anywhere:  python3 -I -B closure_2026_12_02/DR4FRZ_freeze_proof/freeze_proof.py [--zenodo]

Read-only on the repository. Imports no module of the record. Git commands used are read-only
(ls-files, status, diff, log, rev-parse, hash-object, show, cat-file). The optional --zenodo flag makes
anonymous GET requests to https://zenodo.org/api/records/<id> (no Authorization header, generic
User-Agent, 3 s between requests, one retry) and stores only the fields needed here (no creator names)
in zenodo_records.json. Without the flag the stored file is read back.

Release instant: 2026-12-02T11:00:00Z (ESA, Gaia DR4).
"""
import datetime as dt
import glob
import hashlib
import io
import json
import os
import re
import subprocess
import sys
import time
import urllib.request
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
os.chdir(ROOT)
RELEASE = dt.datetime(2026, 12, 2, 11, 0, 0, tzinfo=dt.timezone.utc)
ORIGIN = "origin/main"
OUT_JSON = os.path.join(HERE, "freeze_proof.json")
ZEN_JSON = os.path.join(HERE, "zenodo_records.json")
HEX64 = re.compile(r"\b[0-9a-f]{64}\b")

PREP = "prep_2026/gaia_dr4_prep"
READY = PREP + "/dr4_ready_1"
CFG = "campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring"
VARS = {"$PREP": PREP, "$READY": READY, "$CFG": CFG}

LANES = [
    "dr4_push_2026_11_05/DP1_nss_off_rung", "dr4_push_2026_11_05/DP2_n_forecast_triples",
    "dr4_push_2026_11_05/DP3_release_day", "dr4_push_2026_11_05/DP4_parallel_q1",
    "dr4_push_2026_11_05/DP5_dr4_fetchers", "dr4_push_2026_11_05/DP6_cut12_wiring",
    "dr4_push_2026_11_05/DP7_seed_mean_check", "dr4_push_2026_11_05/DP8_release_path_wiring",
    "closure_2026_11_24/MWB1_milky_way_dr4_scorer", "closure_2026_11_25/SB1_self_built_dr4_curve",
    "closure_2026_11_25/DR4BR1_outcome_branch_registry", "closure_2026_11_28/LFL1_like_for_like_milky_way",
    "closure_2026_11_28/DR4LP1_last_predata_items", "closure_2026_12_01/SPM1_sb1_dr4_pm_fetch",
    "closure_2026_12_01/SMF1_sb1_mwb1_measurement_file", "closure_2026_12_01/VET1_dr4_information_vetoes",
    CFG, "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions",
    "campaign_fresh_gravity/CFG740_sealed_wb_slope2", "cq_lanes_2026_11_04/CQ2_v3s_dr4_seal",
    "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4", "finish_2026_11_04/FN6_powerlaw_screening",
    "rebuild_2026_10_22/S3_v3_mw_seals", "doors_push_2026_10_22/D2_wide_binary_fork",
]
LANE_PATTERNS = ["FROZEN_CRITERIA*.md", "AMENDMENT_A*.md", "GATE_SEAL.md", "SEALED_*", "SEAL_CRITERIA.md",
                 "PREDICTIONS.md", "PREDICTIONS_HASH.txt", "TEMPLATES_SHA256.txt", "DRAFT_NOT_FILED.md"]
# scorers / release-path scripts named in the task or pinned by the criteria
SCRIPTS = [
    "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py",
    "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py",
    "closure_2026_11_25/SB1_self_built_dr4_curve/sb1_curve.py",
    "closure_2026_11_25/SB1_self_built_dr4_curve/sb1_curve_a2.py",
    "closure_2026_11_25/SB1_self_built_dr4_curve/sb1_a2_check.py",
    "closure_2026_11_25/DR4BR1_outcome_branch_registry/dr4br1_name.py",
    "closure_2026_11_25/DR4BR1_outcome_branch_registry/dr4br1_results.json",
    "closure_2026_11_28/DR4LP1_last_predata_items/dr4lp1_name_stopped.py",
    "dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py",
    "dr4_push_2026_11_05/DP3_release_day/dr4_release_day.sh",
    "dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md",
    "dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md",
    "dr4_push_2026_11_05/DP3_release_day/dp3_r_inmemory.py",
    "dr4_push_2026_11_05/DP3_release_day/dp3_sigma_sys.py",
    "dr4_push_2026_11_05/DP5_dr4_fetchers/fetch_extract_dr4.py",
    "dr4_push_2026_11_05/DP5_dr4_fetchers/fetch_nss_dr4.py",
    "closure_2026_12_01/SPM1_sb1_dr4_pm_fetch/spm1_fetch_pm.py",
    "closure_2026_12_01/SPM1_sb1_dr4_pm_fetch/spm1_t2_curve_check.py",
    "closure_2026_12_01/SMF1_sb1_mwb1_measurement_file/smf1_build.py",
    "closure_2026_12_01/VET1_dr4_information_vetoes/vet1_rows.py",
    "closure_2026_12_01/VET1_dr4_information_vetoes/vet1_fetch.py",
    "closure_2026_12_01/VET1_dr4_information_vetoes/vet1_spec_dr4.json",
    "closure_2026_11_25/SBP1_seal_paper/SBP1_lcdm_inputs.json",
    "closure_2026_11_25/SBP1_seal_paper/SBP1_lcdm_predicted.json",
    "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json",
    "campaign_fresh_gravity/CFG740_sealed_wb_slope2/cfg740_predictions.json",
    PREP + "/RELEASE_DAY_CHECKLIST.md",
]

# Deposits: local records. Others are checked against Zenodo only (+ basename match to repo files).
DEPOSITS = [
    dict(key="DR4REC1 v1.0", rid=24248715, dir="closure_2026_11_15/DR4REC1_gaia_dr4_predata_record",
         zjson="DR4REC1_gaia_dr4_predata_record_2026.zenodo.json", out=None,
         zips=[("DR4REC1_archive_manifest.json", "DR4REC1_gaia_dr4_predata_archive_2026.zip")]),
    dict(key="DR4REC1 v1.1", rid=24517096, dir="closure_2026_11_24/DR4REC1_v1_1_fallback_note",
         zjson="DR4REC1_v1_1.zenodo.json", out="publish_2026-11-24.out", zips=[]),
    dict(key="DR4OC1 v1.0", rid=24540577, dir="closure_2026_11_25/DR4OC1_outcome_complete_paper",
         zjson="DR4OC1.zenodo.json", out="publish_2026-11-25.out",
         zips=[("DR4OC1_archive_manifest.json", "DR4OC1_archive_2026.zip")]),
    dict(key="DR4OC1 v1.1", rid=24640777, dir="closure_2026_11_28/DR4LP1_last_predata_items",
         zjson="DR4OC1_v1_1.zenodo.json", out="publish_v1_1_2026-11-28.out", zips=[]),
    dict(key="DR4OC1 v1.2", rid=24641587, dir="closure_2026_11_28/LFL1_like_for_like_milky_way",
         zjson="DR4OC1_v1_2.zenodo.json", out="publish_v1_2_2026-11-28.out",
         zips=[("LFL1_lane_manifest.json", "LFL1_lane_2026.zip")]),
    dict(key="SBP1 v1.0", rid=24547878, dir="closure_2026_11_25/SBP1_seal_paper",
         zjson="SBP1.zenodo.json", out="publish_2026-11-25.out",
         zips=[("SBP1_archive_manifest.json", "SBP1_archive_2026.zip")]),
    dict(key="SBP1 v1.1", rid=24548133, dir="closure_2026_11_25/SBP1_seal_paper",
         zjson="SBP1_v1_1.zenodo.json", out="publish_v1_1_2026-11-25.out",
         zips=[("SBP1_v1_1_archive_manifest.json", "SBP1_v1_1_archive_2026.zip")]),
    dict(key="SBP1 v1.2", rid=24548465, dir="closure_2026_11_25/SBP1_seal_paper",
         zjson="SBP1_v1_2.zenodo.json", out="publish_v1_2_2026-11-25.out",
         zips=[("SBP1_v1_2_archive_manifest.json", "SBP1_v1_2_archive_2026.zip")]),
]
# DOIs that README.md / STANDING.md mention on a line with "DR4" or "Gaia" and that have no local
# publish record above (Zenodo-only check).
OTHER_RIDS = [21702746, 21937976, 21966646, 22559892, 22563139, 22699828, 23142564, 24249046]
RENAMES = {"SB1_AMENDMENT_A2.md": "closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md"}

LOG = []


def say(s=""):
    LOG.append(s)
    print(s)


def git(*args, ok=(0,)):
    p = subprocess.run(["git", *args], capture_output=True)
    if p.returncode not in ok:
        return None
    return p.stdout


def gits(*args, ok=(0,)):
    b = git(*args, ok=ok)
    return None if b is None else b.decode("utf-8", "replace").strip()


def sha256f(path):
    try:
        with open(path, "rb") as f:
            return hashlib.sha256(f.read()).hexdigest()
    except OSError:
        return None


def md5f(path):
    try:
        with open(path, "rb") as f:
            return hashlib.md5(f.read()).hexdigest()
    except OSError:
        return None


def parse_t(s):
    return dt.datetime.fromisoformat(s) if s else None


TRACKED = set(gits("ls-files").splitlines())
BYBASE = {}
for p in TRACKED:
    BYBASE.setdefault(os.path.basename(p), []).append(p)


# ---------------------------------------------------------------- Part 1: inventory
def inventory():
    items = {}  # path -> set of reasons

    def add(p, why):
        items.setdefault(os.path.normpath(p), set()).add(why)

    sh = open("dr4_push_2026_11_05/DP3_release_day/dr4_release_day.sh").read()
    block = re.search(r'HASHES="\n(.*?)\n"', sh, re.S).group(1)
    pins = []
    for line in block.splitlines():
        m = re.match(r"^([0-9a-f]{64}) (\S+)$", line.strip())
        if not m:
            continue
        path = m.group(2)
        for k, v in VARS.items():
            path = path.replace(k, v)
        add(path, "HASHES pin")
        pins.append(dict(path=os.path.normpath(path), want=m.group(1), source="dr4_release_day.sh HASHES"))
    n_hashes = len(pins)
    add(PREP + "/PREREGISTRATION_DR4.md", "preregistration")
    for i in range(1, 23):
        add(f"{PREP}/AMENDMENT{i}_HASH.txt", "amendment chain")
    for p in glob.glob(PREP + "/OWNER_DECISION_*.md") + glob.glob(PREP + "/NOTE_*.md"):
        add(p, "owner decision / note")
    add("campaign_fresh_gravity/OWNER_DECISION_2026-10-21_DR4_KILL_LINE.md", "owner decision / note")
    for lane in LANES:
        for pat in LANE_PATTERNS:
            for p in glob.glob(os.path.join(lane, pat)):
                if "release_2026_12_02" in p or os.path.isdir(p):
                    continue
                add(p, "lane criteria / seal")
        for p in glob.glob(os.path.join(lane, "SEALED_*.json")):
            add(p, "lane criteria / seal")
    for p in SCRIPTS:
        add(p, "scorer / release-path file")
    return items, pins, n_hashes


def stated_pins(items):
    """Hashes stated in the record's own text that name a file: returns list of dicts."""
    pins = []

    def resolve(name, base):
        for k, v in VARS.items():
            name = name.replace(k, v)
        name = name.strip("`'\",;:()")
        cands = [os.path.normpath(os.path.join(base, name)), os.path.normpath(name)]
        for c in cands:
            if os.path.isfile(c):
                return c
        return None

    for path in sorted(items):
        if not os.path.isfile(path) or path.endswith((".zip", ".pdf")):
            continue
        base = os.path.dirname(path)
        try:
            text = open(path, encoding="utf-8", errors="replace").read()
        except OSError:
            continue
        for ln, line in enumerate(text.splitlines(), 1):
            m = re.match(r"^\s*([0-9a-f]{64})\s+\*?(\S+)\s*$", line)
            if m and not path.endswith("dr4_release_day.sh"):
                tgt = resolve(m.group(2), base)
                pins.append(dict(path=tgt or m.group(2), want=m.group(1), source=f"{path}:{ln}", resolved=bool(tgt)))
            for m in re.finditer(r'"([\w./-]+\.\w+)"\s*:\s*"([0-9a-f]{64})"', line):
                tgt = resolve(m.group(1), base)
                pins.append(dict(path=tgt or m.group(1), want=m.group(2), source=f"{path}:{ln}", resolved=bool(tgt)))
        if path.endswith("TEMPLATES_SHA256.txt"):
            pins.append(dict(path=os.path.join(base, "dr4br1_results.json"), want=text.split()[0],
                             source=path + ":1 (read by dr4br1_name.py)", resolved=True))
    # prose pins located by hand (file and line verified when this script was written)
    prose = [
        ("campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json",
         "f8bea44f44c8117ddd395c08e476315a774aabce7289a36c4e506c6f11ccf4b9",
         "closure_2026_11_24/MWB1_milky_way_dr4_scorer/FROZEN_CRITERIA.md:12 and mwb1_score.py:28"),
        (PREP + "/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md",
         "f060081b6fe77b3555539f178026cf4192040d917626525750e2fc86951da667",
         "closure_2026_11_24/MWB1_milky_way_dr4_scorer/FROZEN_CRITERIA.md:13 and mwb1_score.py:29"),
        ("closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py",
         "661cc415916148558b59ecbcf371cb5e79f9b86228614ce4702bef7ee962f6dd",
         "closure_2026_12_01/SMF1_sb1_mwb1_measurement_file/FROZEN_CRITERIA.md:36"),
        ("closure_2026_11_25/SB1_self_built_dr4_curve/sb1_curve_a2.py",
         "4b431be25cfdf0e84a4327b8faf38b35d69234ff1fc45fed66640d52a337ecfa",
         "closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md:137"),
        ("closure_2026_11_25/SB1_self_built_dr4_curve/sb1_curve.py",
         "2a8f29f9e7c8f587414664858544603d1300d5dd4e78254c04e82753b741db34",
         "closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md:16"),
        (CFG + "/FROZEN_CRITERIA.md", "558e03f0b87e52aae77a069cea7c1d8ef765b2bbeb8002c028c8357722b3fffb",
         CFG + "/ID_NOTE_2026-10-16.md:7 and ID_NOTE_2026-10-18.md:7"),
        (PREP + "/wide_binary_pipeline.py", "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9",
         "closure_2026_12_01/VET1_dr4_information_vetoes/vet1_rows.py:43 (PIPE_SHA)"),
        (PREP + "/PREREGISTRATION_DR4.md", "20677265fdace8e13c93c5b16b5d37255c203b4e4458b4cea8b5ed6d1d7f9388",
         PREP + "/AMENDMENT22_HASH.txt:5 (after Amendment 22)"),
    ]
    for p, w, s in prose:
        pins.append(dict(path=p, want=w, source=s, resolved=os.path.isfile(p)))
    return pins


def file_status(path):
    r = dict(path=path, exists=os.path.isfile(path))
    r["sha256"] = sha256f(path)
    r["tracked"] = path in TRACKED
    st = gits("status", "--short", "--", path)
    r["git_status"] = st or ""
    r["wt_equals_commit"] = r["tracked"] and st == "" and git("diff", "--quiet", "--", path, ok=(0,)) is not None
    lc = gits("log", "-1", "--format=%h %cI", "--", path)
    r["local_last"] = lc or None
    oc = gits("log", "-1", "--format=%h %cI", ORIGIN, "--", path)
    r["origin_last"] = oc or None
    of = gits("log", "--reverse", "--format=%h %cI", ORIGIN, "--", path)
    r["origin_first"] = of.splitlines()[0] if of else None
    ob = gits("rev-parse", "--verify", "--quiet", f"{ORIGIN}:{path}", ok=(0, 1))
    r["origin_blob"] = ob or None
    r["local_blob"] = gits("hash-object", "--", path) if r["exists"] else None
    r["blob_equal_origin"] = bool(ob) and ob == r["local_blob"]
    post = gits("log", f"--since={RELEASE.isoformat()}", "--format=%h %cI", ORIGIN, "--", path)
    r["origin_commits_after_release"] = post.splitlines() if post else []
    postl = gits("log", f"--since={RELEASE.isoformat()}", "--format=%h %cI", "--", path)
    r["local_commits_after_release"] = postl.splitlines() if postl else []
    # diff size of post-release changes on origin
    if r["origin_commits_after_release"] and r["origin_first"]:
        first_post = r["origin_commits_after_release"][-1].split()[0]
        parent = gits("rev-parse", "--verify", "--quiet", first_post + "^")
        prev_blob = gits("rev-parse", "--verify", "--quiet", f"{parent}:{path}", ok=(0, 1, 128)) if parent else None
        ns = gits("diff", "--numstat", f"{parent}", ORIGIN, "--", path) if parent else None
        r["post_release_numstat"] = ns
        r["existed_before_release_on_origin"] = bool(prev_blob)
    return r


def classify(r, pin_bad):
    if not r["exists"]:
        return "MISSING"
    if pin_bad:
        return "HASH MISMATCH"
    if not r["origin_blob"]:
        return "NOT ON ORIGIN"
    if r["origin_commits_after_release"]:
        return "CHANGED AFTER RELEASE"
    if not r["wt_equals_commit"] or not r["blob_equal_origin"]:
        return "WORKING COPY DIFFERS"
    t = parse_t(r["origin_last"].split()[1]) if r["origin_last"] else None
    if t and t < RELEASE:
        return "FROZEN BEFORE RELEASE"
    return "CHANGED AFTER RELEASE"


def amendment_chain():
    path = PREP + "/PREREGISTRATION_DR4.md"
    hist = {}
    order = []
    for line in gits("log", "--reverse", "--format=%H %cI", ORIGIN, "--", path).splitlines():
        c, t = line.split()
        blob = git("show", f"{c}:{path}")
        h = hashlib.sha256(blob).hexdigest() if blob is not None else None
        order.append((c[:10], t, h))
        hist.setdefault(h, (c[:10], t))
    local_hist = {}
    for line in gits("log", "--reverse", "--format=%H %cI", "--", path).splitlines():
        c, t = line.split()
        blob = git("show", f"{c}:{path}")
        if blob is not None:
            local_hist.setdefault(hashlib.sha256(blob).hexdigest(), (c[:10], t))
    rows = []
    for i in range(1, 23):
        f = f"{PREP}/AMENDMENT{i}_HASH.txt"
        before = after = None
        asof = None
        for line in open(f, encoding="utf-8").read().splitlines():
            m = HEX64.search(line)
            if not m:
                continue
            if "before" in line.lower():
                before = m.group(0)
            elif "as of the Amendment 6" in line:
                asof = m.group(0)
            else:
                after = after or m.group(0)
        rows.append(dict(n=i, before=before, after=after, asof=asof,
                         after_on_origin=hist.get(after), after_in_local=local_hist.get(after),
                         asof_on_origin=hist.get(asof) if asof else None))
    links = []
    for a, b in zip(rows, rows[1:]):
        if b["before"]:
            links.append(dict(n=b["n"], ok=(a["after"] == b["before"]) or (a["after"] is None and a["asof"] == b["before"])))
    today = sha256f(path)
    recorded = {r["after"] for r in rows} | {r["asof"] for r in rows if r["asof"]}
    unrecorded = [o for o in order if o[2] not in recorded]
    return dict(rows=rows, links=links, today=today, last_after=rows[-1]["after"],
                last_matches_today=rows[-1]["after"] == today, history=order, unrecorded_versions=unrecorded)


# ---------------------------------------------------------------- Part 2: deposits
def zenodo_fetch(rids):
    recs, reqs = {}, []
    for rid in rids:
        url = f"https://zenodo.org/api/records/{rid}"
        data = None
        for attempt in (1, 2):
            t0 = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "provenance-check/1.0",
                                                           "Accept": "application/json"})
                with urllib.request.urlopen(req, timeout=30) as resp:
                    code = resp.status
                    data = json.loads(resp.read().decode("utf-8"))
                reqs.append(dict(url=url, utc=t0, status=code, attempt=attempt))
                break
            except Exception as e:  # noqa: BLE001
                code = getattr(e, "code", None)
                reqs.append(dict(url=url, utc=t0, status=code, error=type(e).__name__, attempt=attempt))
                time.sleep(10)
        if data is not None:
            md = data.get("metadata", {})
            recs[str(rid)] = dict(
                id=data.get("id"), doi=data.get("doi"), conceptdoi=data.get("conceptdoi"),
                created=data.get("created"), modified=data.get("modified"), updated=data.get("updated"),
                status=data.get("status"), state=data.get("state"), submitted=data.get("submitted"),
                publication_date=md.get("publication_date"), title=md.get("title"), version=md.get("version"),
                files=[dict(key=f.get("key") or f.get("filename"), size=f.get("size") or f.get("filesize"),
                            checksum=f.get("checksum")) for f in (data.get("files") or [])])
        time.sleep(3)
    return recs, reqs


def local_deposit_files(d):
    """name -> (bytes, md5) as recorded at publish time, from zenodo.json 'deposited' and the publish .out."""
    recs = {}
    zj = os.path.join(d["dir"], d["zjson"])
    if os.path.isfile(zj):
        dep = json.load(open(zj)).get("deposited", {}) or {}
        for f in dep.get("files", []) or []:
            recs[f["name"]] = dict(bytes=f.get("bytes"), md5=f.get("md5"), src="zenodo.json deposited")
    if d.get("out"):
        po = os.path.join(d["dir"], d["out"])
        if os.path.isfile(po):
            for line in open(po, encoding="utf-8", errors="replace"):
                m = re.match(r"uploaded (\S+) \((\d+) bytes, md5 ([0-9a-f]{32})\)", line.strip())
                if m:
                    prev = recs.get(m.group(1))
                    recs[m.group(1)] = dict(bytes=int(m.group(2)), md5=m.group(3), src="publish .out",
                                            agrees_with_zenodo_json=(None if prev is None else prev["md5"] == m.group(3)))
    return recs


def find_local(name, ddir):
    cands = []
    if name in RENAMES:
        cands.append(RENAMES[name])
    p = os.path.join(ddir, name)
    if os.path.isfile(p):
        cands.append(p)
    for q in BYBASE.get(name, []):
        if q not in cands:
            cands.append(q)
    return cands


def check_zip(ddir, manifest, zipname):
    mpath, zpath = os.path.join(ddir, manifest), os.path.join(ddir, zipname)
    res = dict(manifest=mpath, zip=zpath, zip_present=os.path.isfile(zpath), manifest_present=os.path.isfile(mpath))
    if not (res["zip_present"] and res["manifest_present"]):
        return res
    man = json.load(open(mpath))
    files = man.get("files", [])
    res["manifest_count"] = man.get("count")
    res["manifest_zip_sha256"] = man.get("sha256") or man.get("zip_sha256")
    res["zip_sha256_today"] = sha256f(zpath)
    res["zip_md5_today"] = md5f(zpath)
    res["zip_sha_matches_manifest"] = res["manifest_zip_sha256"] in (None, res["zip_sha256_today"])
    z = zipfile.ZipFile(zpath)
    names = z.namelist()
    in_zip_bad, missing, repo_diff, repo_same, repo_missing = [], [], [], 0, []
    for e in files:
        p, want = e["path"], e["sha256"]
        member = next((n for n in names if n == p or n.endswith("/" + p)), None)
        if member is None:
            missing.append(p)
        else:
            got = hashlib.sha256(z.read(member)).hexdigest()
            if got != want:
                in_zip_bad.append(p)
        today = sha256f(p)
        if today is None:
            repo_missing.append(p)
        elif today == want:
            repo_same += 1
        else:
            repo_diff.append(p)
    res.update(entries=len(files), zip_members=len(names), members_mismatching_manifest=in_zip_bad,
               manifest_entries_absent_from_zip=missing, repo_files_equal_today=repo_same,
               repo_files_differ_today=repo_diff, repo_files_missing_today=repo_missing,
               manifest_by_path={e["path"]: e["sha256"] for e in files})
    return res


def main():
    fetch = "--zenodo" in sys.argv
    say("DR4FRZ freeze proof  (release instant 2026-12-02T11:00:00Z)")
    say(f"run at {dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')}; HEAD {gits('rev-parse', '--short=10', 'HEAD')}; "
        f"{ORIGIN} {gits('rev-parse', '--short=10', ORIGIN)} ({gits('log', '-1', '--format=%cI', ORIGIN)})")
    items, hash_pins, n_hashes = inventory()
    say(f"HASHES block entries parsed: {n_hashes}")
    pins = [dict(p, resolved=True) for p in hash_pins] + stated_pins(items)
    # dedupe pins
    seen, upins = set(), []
    for p in pins:
        k = (p["path"], p["want"], p["source"])
        if k not in seen:
            seen.add(k)
            upins.append(p)
    for p in upins:
        p["today"] = sha256f(p["path"]) if p.get("resolved") else None
        p["ok"] = p["today"] == p["want"] if p.get("resolved") else None
        if p.get("resolved"):
            items.setdefault(os.path.normpath(p["path"]), set()).add("pinned by a stated sha256")

    # ---- Part 1
    say("")
    say("== PART 1: inventory ==")
    rows = []
    for path in sorted(items):
        r = file_status(path)
        r["reasons"] = sorted(items[path])
        my = [p for p in upins if p.get("resolved") and os.path.normpath(p["path"]) == path]
        r["pins"] = [dict(source=p["source"], want=p["want"], ok=p["ok"]) for p in my]
        pin_bad = any(p["ok"] is False for p in my)
        r["class"] = classify(r, pin_bad)
        rows.append(r)
    counts = {}
    for r in rows:
        counts[r["class"]] = counts.get(r["class"], 0) + 1
    say(f"files: {len(rows)}; classes: {json.dumps(counts, sort_keys=True)}")
    for r in rows:
        pin = "" if not r["pins"] else (" pins " + ",".join("OK" if p["ok"] else "BAD" for p in r["pins"]))
        say(f"  [{r['class']}] {r['path']}  sha {str(r['sha256'])[:12]}  origin_last {r['origin_last']}  "
            f"blob_eq {r['blob_equal_origin']}  wt_clean {r['wt_equals_commit']}{pin}")
        if r["origin_commits_after_release"]:
            say(f"      origin commits after release: {r['origin_commits_after_release']}; "
                f"existed on origin before release: {r.get('existed_before_release_on_origin')}; numstat {r.get('post_release_numstat')!r}")
        if r["git_status"]:
            say(f"      git status: {r['git_status']}")
    say("")
    say("stated-hash pins (from the record's own text):")
    bad_pins = [p for p in upins if p["ok"] is False]
    unres = [p for p in upins if not p.get("resolved")]
    say(f"  pins: {len(upins)}; match today: {sum(1 for p in upins if p['ok'])}; differ: {len(bad_pins)}; unresolved names: {len(unres)}")
    for p in bad_pins:
        say(f"  DIFFERS {p['path']} stated {p['want'][:16]} today {str(p['today'])[:16]}  ({p['source']})")
    for p in unres:
        say(f"  UNRESOLVED name {p['path']} ({p['source']})")
    # scripts: where is today's hash stated anywhere in tracked text?
    say("")
    say("scorers / release-path files: where today's sha256 is stated in tracked files")
    script_pins = {}
    for s in SCRIPTS:
        h = sha256f(s)
        hits = gits("grep", "-l", "-F", h or "nohash", ok=(0, 1)) if h else ""
        hl = [x for x in (hits or "").splitlines() if not x.startswith("closure_2026_12_02/DR4FRZ")]
        script_pins[s] = dict(sha256=h, stated_in=hl)
        say(f"  {s}: {str(h)[:12]} stated in {len(hl)} file(s){': ' + ', '.join(hl[:6]) if hl else ''}")

    chain = amendment_chain()
    say("")
    say("== amendment chain (PREREGISTRATION_DR4.md) ==")
    for r in chain["rows"]:
        say(f"  A{r['n']:>2} before {str(r['before'])[:12]:12} after {str(r['after'])[:12]:12}"
            f"{' as-of-A6 ' + r['asof'][:12] if r['asof'] else ''}  after-digest first on origin at {r['after_on_origin']}")
    for l in chain["links"]:
        say(f"  link A{l['n']-1} after == A{l['n']} before: {l['ok']}")
    say(f"  A22 after == file today: {chain['last_matches_today']} (today {chain['today'][:16]})")
    say(f"  origin history versions of the file: {len(chain['history'])}; versions whose digest no amendment records: {len(chain['unrecorded_versions'])}")
    for o in chain["unrecorded_versions"]:
        say(f"     unrecorded: {o[0]} {o[1]} {o[2][:16]}")

    # ---- Part 2
    say("")
    say("== PART 2: Zenodo deposits ==")
    rids = [d["rid"] for d in DEPOSITS] + OTHER_RIDS
    if fetch:
        recs, reqs = zenodo_fetch(rids)
        json.dump(dict(records=recs, requests=reqs), open(ZEN_JSON, "w"), indent=1, sort_keys=True)
    elif os.path.isfile(ZEN_JSON):
        z = json.load(open(ZEN_JSON))
        recs, reqs = z["records"], z["requests"]
    else:
        recs, reqs = {}, []
    say(f"Zenodo requests made: {len(reqs)}; records obtained: {len(recs)}")
    deps = []
    manifest_index = {}  # path -> list of (deposit key, sha256)
    for d in DEPOSITS:
        loc = local_deposit_files(d)
        zr = recs.get(str(d["rid"]))
        zfiles = {f["key"]: f for f in (zr or {}).get("files", [])}
        frows = []
        names = sorted(set(loc) | set(zfiles))
        for n in names:
            rec_md5 = (loc.get(n) or {}).get("md5")
            zmd5 = (zfiles.get(n) or {}).get("checksum")
            zmd5 = zmd5.split(":", 1)[1] if zmd5 and ":" in zmd5 else zmd5
            cands = find_local(n, d["dir"])
            cmd5 = [(c, md5f(c)) for c in cands]
            target = zmd5 or rec_md5
            match = [c for c, m in cmd5 if m == target]
            frows.append(dict(name=n, recorded_md5=rec_md5, zenodo_md5=zmd5,
                              recorded_equals_zenodo=(None if not (rec_md5 and zmd5) else rec_md5 == zmd5),
                              local_candidates=[dict(path=c, md5=m) for c, m in cmd5],
                              local_identical=bool(match), local_identical_path=match[0] if match else None))
        zips = []
        for man, zp in d["zips"]:
            zres = check_zip(d["dir"], man, zp)
            for p, s in (zres.pop("manifest_by_path", None) or {}).items():
                manifest_index.setdefault(p, []).append((d["key"], s))
            zips.append(zres)
        pub = (zr or {}).get("created")
        before = parse_t(pub.replace("Z", "+00:00")) < RELEASE if pub else None
        row = dict(key=d["key"], rid=d["rid"], doi=f"10.5281/zenodo.{d['rid']}",
                   zenodo_created=(zr or {}).get("created"), zenodo_publication_date=(zr or {}).get("publication_date"),
                   zenodo_title=(zr or {}).get("title"), zenodo_version=(zr or {}).get("version"),
                   zenodo_status=(zr or {}).get("status"), published_before_release=before,
                   files=frows, zips=zips)
        deps.append(row)
        say(f"- {d['key']}  DOI {row['doi']}  Zenodo created {row['zenodo_created']}  pubdate {row['zenodo_publication_date']}  "
            f"version {row['zenodo_version']}  before release: {before}")
        for f in frows:
            say(f"    {f['name']}: recorded md5 {str(f['recorded_md5'])[:12]}  zenodo md5 {str(f['zenodo_md5'])[:12]}  "
                f"rec==zen {f['recorded_equals_zenodo']}  local identical {f['local_identical']} ({f['local_identical_path']})")
        for zr_ in zips:
            say(f"    zip {zr_['zip']}: present {zr_['zip_present']}; zip sha == manifest {zr_.get('zip_sha_matches_manifest')}; "
                f"entries {zr_.get('entries')}; members != manifest {len(zr_.get('members_mismatching_manifest', []))}; "
                f"absent from zip {len(zr_.get('manifest_entries_absent_from_zip', []))}; repo today equal {zr_.get('repo_files_equal_today')}, "
                f"differ {len(zr_.get('repo_files_differ_today', []))}, missing {len(zr_.get('repo_files_missing_today', []))}")
            for p in zr_.get("repo_files_differ_today", []) + zr_.get("repo_files_missing_today", []):
                say(f"        differs today: {p}  (last local commit {gits('log', '-1', '--format=%h %cI', '--', p)}; "
                    f"git status '{gits('status', '--short', '--', p)}')")
    others = []
    for rid in OTHER_RIDS:
        zr = recs.get(str(rid))
        frows = []
        for f in (zr or {}).get("files", []):
            zmd5 = f.get("checksum")
            zmd5 = zmd5.split(":", 1)[1] if zmd5 and ":" in zmd5 else zmd5
            cands = BYBASE.get(f["key"], [])
            match = [c for c in cands if md5f(c) == zmd5]
            frows.append(dict(name=f["key"], zenodo_md5=zmd5, local_candidates=cands, local_identical_path=match[0] if match else None))
        pub = (zr or {}).get("created")
        before = parse_t(pub.replace("Z", "+00:00")) < RELEASE if pub else None
        others.append(dict(rid=rid, doi=f"10.5281/zenodo.{rid}", zenodo_created=pub,
                           zenodo_publication_date=(zr or {}).get("publication_date"), title=(zr or {}).get("title"),
                           version=(zr or {}).get("version"), published_before_release=before, files=frows))
        say(f"- other {rid}: created {pub}  version {(zr or {}).get('version')}  before release {before}  title {(zr or {}).get('title')!r}")
        for f in frows:
            say(f"    {f['name']}: local same-name files {len(f['local_candidates'])}; identical copy: {f['local_identical_path']}")

    # inventory files vs deposit manifests
    say("")
    say("inventory files found inside deposit archives (sha256 at deposit vs today):")
    dep_cov = {}
    for r in rows:
        hits = manifest_index.get(r["path"], [])
        if hits:
            latest = hits[-1]
            dep_cov[r["path"]] = [dict(deposit=k, sha256=s, equal_today=(s == r["sha256"])) for k, s in hits]
            r["deposit_archives"] = dep_cov[r["path"]]
            eq = [h["equal_today"] for h in dep_cov[r["path"]]]
            if not eq[-1]:
                say(f"  DIFFERS from latest archived copy ({latest[0]}): {r['path']} [{r['class']}]  equal per deposit: {eq}")
    n_cov = len(dep_cov)
    n_eq = sum(1 for v in dep_cov.values() if v[-1]["equal_today"])
    say(f"  inventory files inside at least one deposit archive: {n_cov}; equal to the latest archived copy today: {n_eq}")
    for r in rows:
        r["in_deposit_archive"] = r["path"] in dep_cov
        r["equal_latest_deposit"] = dep_cov[r["path"]][-1]["equal_today"] if r["path"] in dep_cov else None

    say("")
    say("network requests:")
    for q in reqs:
        say(f"  GET {q['url']}  {q['utc']}  status {q.get('status')}{'  ' + q['error'] if q.get('error') else ''}")

    out = dict(release=RELEASE.isoformat(), head=gits("rev-parse", "HEAD"), origin=gits("rev-parse", ORIGIN),
               counts=counts, files=rows, pins=upins, script_pins=script_pins, amendment_chain=chain,
               deposits=deps, other_deposits=others, zenodo_requests=reqs)
    json.dump(out, open(OUT_JSON, "w"), indent=1, sort_keys=True, default=str)
    with open(os.path.join(HERE, "freeze_proof.out"), "w") as f:
        f.write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
