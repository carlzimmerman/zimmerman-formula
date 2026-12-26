#!/usr/bin/env python3
"""QW10_HI_ARCHIVE — archive scan: every FITS/cube/moment product in the repository, the astra corpora,
the Gault+2021 paper source, and the admissible-object inventory.

    python3 -I -B scripts/qw10_scan.py      -> qw10_scan.out, qw10_scan.json

Criteria: FROZEN_CRITERIA.md, committed alone at 660b4a4af9 before this script existed.
Read-only; no network; no record file edited; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import os, sys, json, gzip, math, csv, hashlib, subprocess, time, re
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(LANE)))
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
REL = lambda p: os.path.relpath(p, ROOT)
H = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()

# ---------------------------------------------------------------- scope (frozen, criteria section 2)
SKIP_DIRS = {".git", "node_modules", ".pytest_cache", ".ruff_cache", ".research-cache", "__pycache__"}
SKIP_SUBSTR = ("/site-packages/", "/.venv", "/casa/lib/", "/casa68/lib/", "/casa/share/", "/casa68/share/")
def in_scope(path_rel):
    if any(x in path_rel for x in SKIP_SUBSTR):
        return False
    return True

P("QW10_HI_ARCHIVE — deep archive scan for resolved 2-D HI of HUDs of the 105 and AGC 114905")
P("criteria FROZEN_CRITERIA.md committed alone at 660b4a4af9, before this script existed")
P("")

# ---------------------------------------------------------------- tracked set
tr = subprocess.run(["git", "-C", ROOT, "ls-files", "-z"], capture_output=True)
TRACKED = set(p.decode() for p in tr.stdout.split(b"\0") if p)
P(f"git index: {len(TRACKED)} tracked paths; the scan includes untracked and gitignored files and flags them")

# ---------------------------------------------------------------- FITS header parser (first blocks)
def fits_header(fn, maxblocks=12):
    op = gzip.open if fn.endswith(".gz") else open
    with op(fn, "rb") as f:
        buf = f.read(2880 * maxblocks)
    cards, d = [], {}
    for i in range(0, len(buf), 80):
        c = buf[i:i + 80]
        if len(c) < 80: break
        t = c.decode("latin-1").rstrip()
        cards.append(t)
        if t.startswith("END"): break
    for c in cards:
        if c[8:10] == "= ":
            d[c[:8].strip()] = c[10:].split("/")[0].strip().strip("'").strip()
    return d

SPECTRAL = ("FELO", "FREQ", "VELO", "VOPT", "VRAD", "VHEL")
def spectral(ctype3):
    return any(k in (ctype3 or "").upper() for k in SPECTRAL)

P("")
P("== 1. FITS INVENTORY, REPO-WIDE (header-only parse; spectral cube = >=3 axes with a spectral axis) ==")
fits_files, unreadable, cubes, nonspec = [], [], [], {}
for dp, dn, fn in os.walk(ROOT):
    dn[:] = [d for d in dn if d not in SKIP_DIRS]
    for f in fn:
        low = f.lower()
        if not (low.endswith(".fits") or low.endswith(".fits.gz") or low.endswith(".fit")): continue
        p = os.path.join(dp, f); rp = REL(p)
        if not in_scope("/" + rp): continue
        fits_files.append(rp)
        try: h = fits_header(p)
        except Exception as e:
            unreadable.append((rp, str(e)[:80])); continue
        try: nax = int(float(h.get("NAXIS", "0") or 0))
        except Exception: nax = 0
        if nax < 3: continue
        c3 = h.get("CTYPE3", "")
        rec = dict(path=rp, naxis=nax, n1=h.get("NAXIS1"), n2=h.get("NAXIS2"), n3=h.get("NAXIS3"),
                   n4=h.get("NAXIS4"), ctype3=c3, object=h.get("OBJECT"), bunit=h.get("BUNIT"),
                   bytes=os.path.getsize(p), tracked=rp in TRACKED)
        if spectral(c3): cubes.append(rec)
        else:
            key = (os.path.dirname(rp), c3, h.get("NAXIS3"))
            nonspec[key] = nonspec.get(key, 0) + 1
P(f"  FITS files in scope           : {len(fits_files)}")
P(f"  FITS parsed                   : {len(fits_files) - len(unreadable)}")
P(f"  FITS unreadable (listed)      : {len(unreadable)}")
# independent recount: a second walk, no header parse, same scope rules
n2 = 0
for dp, dn, fn in os.walk(ROOT):
    dn[:] = [d for d in dn if d not in SKIP_DIRS]
    for f in fn:
        low = f.lower()
        if not (low.endswith(".fits") or low.endswith(".fits.gz") or low.endswith(".fit")): continue
        rp = REL(os.path.join(dp, f))
        if in_scope("/" + rp): n2 += 1
P(f"  independent recount (2nd walk): {n2}  {'MATCHES' if n2 == len(fits_files) else 'DIFFERS'}")
for rp, e in unreadable[:20]: P(f"      UNREADABLE {rp} :: {e}")
P(f"  NAXIS >= 3, spectral axis     : {len(cubes)}")
P(f"  NAXIS >= 3, no spectral axis  : {sum(nonspec.values())} in {len(nonspec)} (dir, CTYPE3, NAXIS3) groups")
for k in sorted(nonspec, key=lambda x: -nonspec[x])[:8]:
    P(f"      {nonspec[k]:4d}  dir={k[0]}  CTYPE3={k[1]!r}  NAXIS3={k[2]}")
P("")
P("  every spectral cube found (path | NAXIS dims | CTYPE3 | OBJECT | BUNIT | MB | tracked):")
for c in sorted(cubes, key=lambda x: x["path"]):
    P(f"    {c['path']}\n        NAXIS {c['naxis']} {c['n1']}x{c['n2']}x{c['n3']}" + (f"x{c['n4']}" if c['n4'] else "")
      + f" | CTYPE3 {c['ctype3']!r} | OBJECT {c['object']!r} | BUNIT {c['bunit']!r} | {c['bytes']/1e6:.1f} MB"
      + f" | {'tracked' if c['tracked'] else 'UNTRACKED'}")

# ---------------------------------------------------------------- object resolution to the 105 / AGC 114905
P("")
P("== 2. WHICH SPECTRAL CUBES BELONG TO A HUD OF THE 105 OR TO AGC 114905 ==")
hcr1_csv = os.path.join(ROOT, "closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv")
H105 = [r["name"] for r in csv.DictReader(open(hcr1_csv))]
assert len(H105) == 105
ALIAS = {"HI1140+16": "AGC 219533"}          # the cube's FITS OBJECT is the survey alias; filename carries the AGC id
def resolve(c):
    cand = []
    o = (c["object"] or "").strip()
    if o in H105 or o == "AGC 114905": cand.append(("OBJECT", o))
    if o in ALIAS: cand.append(("OBJECT-alias", ALIAS[o]))
    tok = re.search(r"A(\d{5,6})\.cube\.fits$", os.path.basename(c["path"]))
    if tok:
        nm = "AGC " + tok.group(1)
        if nm in H105 or nm == "AGC 114905": cand.append(("filename", nm))
    for how, nm in cand:
        if nm in H105 or nm == "AGC 114905": return nm, how
    return None, None
HUD_CUBES, OTHER_CUBES = [], []
for c in sorted(cubes, key=lambda x: x["path"]):
    nm, how = resolve(c)
    c["resolved"], c["how"] = nm, how
    if nm: HUD_CUBES.append(c)
    else: OTHER_CUBES.append(c)
hubn = sorted({c["resolved"] for c in HUD_CUBES if c["resolved"] != "AGC 114905"})
P(f"  cubes resolving to a HUD of the 105 : {len(hubn)} distinct objects, {len([c for c in HUD_CUBES if c['resolved']!='AGC 114905'])} cube files")
P(f"      {hubn}")
P(f"  cubes resolving to AGC 114905       : {len([c for c in HUD_CUBES if c['resolved']=='AGC 114905'])} cube files (the companion row)")
P("  every other spectral cube, with why it is not a HUD cube (A1):")
for c in OTHER_CUBES:
    P(f"    {c['path']}  OBJECT {c['object']!r} -> not a row of HCR1's 105 and not AGC 114905 (A1 fails)")

# ---------------------------------------------------------------- archives & array products
P("")
P("== 3. ARCHIVES AND ARRAY PRODUCTS (member lists; .npz/.npy name and key screen) ==")
arch = []
for dp, dn, fn in os.walk(ROOT):
    dn[:] = [d for d in dn if d not in SKIP_DIRS]
    for f in fn:
        low = f.lower()
        p = os.path.join(dp, f); rp = REL(p)
        if not in_scope("/" + rp): continue
        if (low.endswith(".tar.gz") or low.endswith(".tgz") or low.endswith(".zip")) and os.path.getsize(p) > 1_000_000:
            members, fitsm = 0, []
            try:
                if low.endswith(".zip"):
                    import zipfile
                    with zipfile.ZipFile(p) as z:
                        names = z.namelist()
                else:
                    import tarfile
                    with tarfile.open(p) as t:
                        names = t.getnames()
                members = len(names)
                fitsm = [n for n in names if n.lower().endswith((".fits", ".fits.gz", ".fit"))]
            except Exception as e:
                arch.append(dict(path=rp, members=None, error=str(e)[:80], fits=[])); continue
            arch.append(dict(path=rp, members=members, error=None, fits=fitsm))
        elif low.endswith(".npz") or low.endswith(".npy"):
            if any(x in low for x in ("agc", "hud", "cube", "velfield", "velocity")):
                arch.append(dict(path=rp, members=None, error=None, fits=[], npz=True))
for a in sorted(arch, key=lambda x: x["path"]):
    if "npz" in a:
        P(f"  ARRAY {a['path']} (named cube/velocity/AGC/HUD)")
    elif a["error"]:
        P(f"  ARCHIVE {a['path']} :: UNREADABLE {a['error']}")
    else:
        P(f"  ARCHIVE {a['path']} :: {a['members']} members, {len(a['fits'])} FITS" +
          ((" -> " + ", ".join(a['fits'][:6]) + (" ..." if len(a['fits']) > 6 else "")) if a["fits"] else ""))
P("  (full-size reproductions of the same cubes inside an archive are not separate objects; each FITS")
P("   member is already counted once by the repo-wide inventory when it is unpacked on disk.)")

# ---------------------------------------------------------------- astra corpora
P("")
P("== 4. ASTRA CORPORA: TEXT SEARCH (files read, hits, snippets) ==")
CORPORA = ["astra_63_push", "astra_goal_2026_11_03", "astra_goal_2026_11_05", "deepseek_push/astra_spawn_ideas"]
TEXT_EXT = (".md", ".txt", ".csv", ".tsv", ".json", ".py", ".tex", ".lean", ".out", ".yml", ".yaml", ".log")
KEYS = ["AGC 114905", "AGC114905", "AGC 198596", "AGC198596", "HUD", "rotation curve", "tilted ring",
        "3D Barolo", "3DBarolo", "inclination", "TRGB", "cube", "moment-1", "moment 1"]
corpus_report = {}
for corp in CORPORA:
    base = os.path.join(ROOT, corp)
    if not os.path.isdir(base):
        P(f"  {corp}: ABSENT"); corpus_report[corp] = dict(files=0, text=0, hits={}, snippets=[]); continue
    files = text = skipped_bin = skipped_big = 0
    hits = {k: 0 for k in KEYS}
    snips = []
    for dp, dn, fn in os.walk(base):
        dn[:] = [d for d in dn if d not in SKIP_DIRS]
        for f in fn:
            p = os.path.join(dp, f); files += 1
            low = f.lower()
            if not low.endswith(TEXT_EXT): skipped_bin += 1; continue
            if os.path.getsize(p) > 16_000_000: skipped_big += 1; continue
            text += 1
            try: lines = open(p, errors="ignore").read().splitlines()
            except Exception: continue
            for i, ln in enumerate(lines, 1):
                for k in KEYS:
                    if k in ln:
                        hits[k] += 1
                        if len(snips) < 40 and (k in ("AGC 114905", "AGC114905", "AGC 198596", "AGC198596", "rotation curve", "TRGB")):
                            snips.append((REL(p), i, k, ln.strip()[:160]))
    P(f"  {corp}: files {files} (text read {text}; binary/non-text {skipped_bin}; >16 MB {skipped_big})")
    P("      " + " | ".join(f"{k}={hits[k]}" for k in KEYS if hits[k]))
    for s in snips[:12]:
        P(f"      {s[0]}:{s[1]} [{s[2]}] {s[3]}")
    corpus_report[corp] = dict(files=files, text=text, skipped_bin=skipped_bin, skipped_big=skipped_big,
                               hits=hits, snippets=snips)

# ---------------------------------------------------------------- Gault+2021 paper source on disk
P("")
P("== 5. GAULT+2021 PAPER SOURCE AND FIGURE SET (found on disk, raw/ of HRC1) ==")
G = os.path.join(ROOT, "closure_2026_12_07/HRC1_hud_resolved_curves/raw/2101.01753")
GTEX = os.path.join(G, "VLAHUDs.tex")
paper = dict(present=os.path.isfile(GTEX), tracked=False, obs_rows=[], incl_rows=[], hi_rows=[], quotes=[],
             sha256=None)
if paper["present"]:
    rp = REL(GTEX)
    paper["tracked"] = rp in TRACKED
    paper["sha256"] = H(GTEX)
    tex = open(GTEX, errors="ignore").read()
    # observation table rows: lines starting with a bare AGC id inside startdata blocks
    blocks = re.findall(r"\\startdata(.*?)\\enddata", tex, re.S)
    for b in blocks:
        rows = []
        for ln in b.strip().splitlines():
            m = re.match(r"\s*(\d{5,6})\s*&", ln)
            if m:
                rows.append((m.group(1), ln.strip()[:220]))
        if rows and "198596" in [r[0] for r in rows]:
            paper["obs_rows"] = rows
    for b in blocks:
        rows = []
        for ln in b.strip().splitlines():
            m = re.match(r"\s*(\d{5,6})(?:\\tablenotemark\{\*\})?\s*&", ln)
            if m and "$\\pm$" in ln:
                rows.append((m.group(1), ln.strip()[:220]))
        if len(rows) >= 10 and not paper["incl_rows"]:
            # choose the inclination table by its header text ('i_{0.1}')
            pass
    # inclination table: locate by label table:inclinations
    mi = tex.find("\\label{table:inclinations}")
    if mi >= 0:
        seg = tex[mi:mi + 4000]
        for ln in seg.splitlines():
            m = re.match(r"\s*(\d{5,6})(?:\\tablenotemark\{\*\})?\s*&", ln)
            if m:
                paper["incl_rows"].append((m.group(1), ln.strip()[:220]))
    # HI properties table: locate by label table:HIproperties
    mh = tex.find("\\label{table:HIproperties}")
    if mh >= 0:
        seg = tex[mh:mh + 5000]
        for ln in seg.splitlines():
            m = re.match(r"\s*(\d{5,6})\s*&", ln)
            if m:
                paper["hi_rows"].append((m.group(1), ln.strip()[:220]))
    for q in ["unable to recover an image of AGC~198596",
              "over 60\\% of the data had to be flagged",
              "our 11 sources",
              "we present resolved synthesis observations of 12"]:
        j = tex.find(q)
        if j >= 0:
            a = tex.rfind(".", max(0, j - 400), j); b = tex.find(".", j)
            paper["quotes"].append(tex[a + 1:b + 1].replace("\n", " ").strip()[:320])
    P(f"  source: {rp}  sha256 {paper['sha256'][:16]}  {'tracked' if paper['tracked'] else 'UNTRACKED (provenance only)'}")
    P(f"  observation table rows ({len(paper['obs_rows'])}): " + ", ".join(r[0] for r in paper["obs_rows"]))
    for r in paper["obs_rows"]:
        if r[0] == "198596": P(f"      AGC 198596 row: {r[1]}")
    P(f"  inclination-table rows ({len(paper['incl_rows'])}): " + ", ".join(r[0] for r in paper["incl_rows"]))
    for r in paper["incl_rows"]:
        P(f"      {r[1]}")
    P(f"  HI-properties rows ({len(paper['hi_rows'])}): " + ", ".join(r[0] for r in paper["hi_rows"]))
    for q in paper["quotes"]: P(f"  paper text: \"{q}\"")
    P("  NOTE: untracked paper text and figures are provenance, never a graded value (criteria section 4);")
    P("        no tabulated speed at a measured radius exists in it, so A4 is not met by the paper alone.")
else:
    P("  ABSENT: no VLAHUDs.tex on disk")

# ---------------------------------------------------------------- write
res = dict(criteria_commit="660b4a4af9", generated=time.strftime("%Y-%m-%dT%H:%M:%S"),
           fits_in_scope=len(fits_files), fits_recount=n2, fits_unreadable=len(unreadable), unreadable=unreadable,
           cubes=cubes, hud_cubes=HUD_CUBES, other_cubes=OTHER_CUBES, hud_objects=hubn,
           nonspectral=dict((str(k), v) for k, v in nonspec.items()),
           archives=arch, corpora=corpus_report, paper=paper, tracked_n=len(TRACKED),
           runtime_s=round(time.time() - T0, 1))
json.dump(res, open(os.path.join(LANE, "qw10_scan.json"), "w"), indent=1, default=str)
P("")
P(f"scan wrote qw10_scan.json; runtime {res['runtime_s']} s; network: NONE")
P("")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(LANE, "qw10_scan.out"), "w").write("\n".join(OUT) + "\n")
