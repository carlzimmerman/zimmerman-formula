#!/usr/bin/env python3
"""NGV13 check of the version 1.3 draft (errata only). Reads files, writes ngv13_check.out; no network.
  python3 -I -B ngv13_check.py          exit 0 only if every check passes
  python3 -I -B ngv13_check.py MUTATE   seven planted errors, in memory only; must exit 1, failing exactly the declared checks
Numbers: every number phrase of the additions is formed here from hnc1_check.json or found in CORRECTION.md; the phrases
are then taken out and only listed labels (versions, DOIs, H and C names, list numbers) may still hold a digit."""
import getpass, glob, hashlib, io, json, os, re, subprocess, sys, zipfile

MUT = "MUTATE" in sys.argv[1:]
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(H, "..", ".."))
OLD = os.path.join(ROOT, "closure_2026_11_28", "deposit_nogo1_v1_2"); STEM = "NOGO1_counted_once_halo_no_go"
LANE = "closure_2026_12_18/HNC1_halo_no_go_corrections"
OUT = os.path.join(H, "ngv13_check_MUTATE.out" if MUT else "ngv13_check.out")
lines, bad = [], []


def say(s): lines.append(s); print(s)
def check(k, ok, note=""):
    say(("PASS  " if ok else "FAIL  ") + k + ("  " + note if note else ""))
    if not ok: bad.append(k.split()[0])
def rb(*p): return open(os.path.join(*p), "rb").read()
def flat(s): return " ".join(s.split())
def md5(b): return hashlib.md5(b).hexdigest()


tex = rb(H, STEM + "_2026.tex").decode(); old = rb(OLD, STEM + "_2026.tex").decode()
rec = rb(H, STEM + "_2026.zenodo.json").decode(); pdf = os.path.join(H, STEM + "_2026.pdf")
J = json.loads(rb(ROOT, LANE, "hnc1_check.json")); COR = flat(rb(ROOT, LANE, "CORRECTION.md").decode())
zb = rb(H, STEM + "_supplement_2026.zip"); extra = b""
if MUT:
    def swap(s, a, b): assert a in s, a; return s.replace(a, b, 1)
    tex = swap(tex, "+0.00077", "-0.00077")                                         # K4: sign of the alt excess
    tex = swap(tex, "(NDT1).\n\\end{enumerate}", "(NDT1), by 0.42.\n\\end{enumerate}")  # K5: a number from nowhere
    tex = swap(tex, "The record has no mechanism", "The record has a mechanism")    # K1: an old sentence altered
    tex = swap(tex, "C5 uses H10.\\ngverr{3}", "C5 uses H10.")                      # K3: a mark lost
    rec = swap(rec, '"status": "READY"', '"status": "PUBLISHED"')                         # K8: the status
    rec = swap(rec, "0.693-1.000", "0.963-1.000")                                   # K6: a number of the description
    extra = b"/" + b"Users/x/notes"                                                 # K10: a home path

# --- the text
BLK = r"% NGV13 begin\n.*?% NGV13 end\n"
DATE = (r"\date{28 December 2026, version 1.3}", r"\date{29 November 2026, version 1.2}")
blocks = re.findall(BLK, tex, flags=re.S)
back = re.sub(r"\\ngverr\{[1-4]\}", "", re.sub(BLK, "", tex, flags=re.S)).replace(*DATE)
check("K1 the TeX without the additions is the published TeX, byte for byte", back.encode() == old.encode(),
      f"md5 {md5(back.encode())} / {md5(old.encode())}")
pin = {f["key"]: f["checksum"][4:] for f in json.loads(rb(OLD, "readback.json"))["files"]}
check("K2 the local version 1.2 PDF and supplement are those Zenodo served", all(md5(rb(OLD, k)) == v for k, v in pin.items()) and len(pin) == 2)
body = re.sub(BLK, "", tex, flags=re.S)
marks = [(int(m[1]), flat(re.sub(r"\\ngverr\{\d\}", "", body[:m.start()])[-60:])) for m in re.finditer(r"\\ngverr\{(\d)\}", body)]
need = [r"exactly $\mu_K$ at any density (L1).", "(the density cancels)", r"wavenumber is $\mu_K$ at any density.", "C5 uses H10.",
        "needs four exits at once: H5 or H12, H4 or H6, H8, and H10.", "no physics and no number.", r"exterior 5-28 \% of the law at 100 kpc",
        "route is closed, MBS1 D2).", "The logic is certified in Lean 4;", "written per retained baryon.",
        "no route meets its requirement.", "that the hypotheses, granted, close every route."]
fb = flat(body)
# from the wrong words to the next mark, no other sentence end may lie between (the lane's sentence ends at the mark)
def marked(w): i = fb.find(w); return i >= 0 and re.match(r"[^.]*(?:\.)?\\ngverr\{\d\}|[^.]*[.;]\\ngverr\{\d\}", fb[i + len(w) - 1:]) is not None
miss = [w for w in need if not marked(w)]
check("K3 every listed sentence carries its mark, twelve in all", not miss and len(marks) == 12,
      f"{len(marks)} marks, by error {[sum(m[0] == n for m in marks) for n in (1, 2, 3, 4)]}" + (f"; not marked: {miss}" if miss else ""))
strays = [m[0] for m in re.finditer(r"[^.]*(?:Jeans|5-28|four exits|C5 uses)[^.]*", fb) if "\\ngverr" not in fb[m.start():m.end() + 260]]
check("K3b no other sentence with Jeans, 5-28, four exits or 'C5 uses'", not strays, repr(strays) if strays else "")

# --- the numbers
C, A = "canonical", "alt"; c1 = J["C1"]["footings"]; c3 = J["C3"]["tested_key"]; c4 = J["C4"]
def pair(f, a, b, sep=" / "): return f.format(float(a)) + sep + f.format(float(b))
def rng(d): v = list(d.values()) if isinstance(d, dict) else d; return f"{min(v):.3f}-{max(v):.3f}"
supply = pair("{:.5f}", c1[C]["S"], c1[A]["S"])
short = pair("{:.2f}", c1[C]["shortfall_min"], c1[A]["shortfall_min"])   # 24.0971 / 32.43999..: a rounded margin, so never 'at least'
cells = sum(float(x["x_ta"]) >= 61 and float(c1[f]["S"]) <= 60 and float(x["shortfall"]) > 0 for f in (C, A) for x in c1[f]["cells"].values())
kids = rng(c4[C]["kids_100kpc"]) + " / " + rng(c4[A]["kids_100kpc"])
box = [supply + " $M_b$", "$-{:.5f}$ / $+{:.5f}$ $M_b$".format(-float(c1[C]["S_minus_X60"]), float(c1[A]["S_minus_X60"])),
       f"all {cells} recorded cells", f"in all {cells} cells", "the smallest margin is " + short + " $M_b$",
       "k_J/\\mu_K = {:.6f}$ at $Q = 1.01$".format(J["C2"]["ratio_at_Q_1p01"]), "{:.1e} dex".format(J["C2"]["dex_at_1e6_offset"]).replace("e-07", "e-7"),
       f"early $q$ at least {int(c3[C]['q_early_lower'])} / {int(c3[A]['q_early_lower'])}",
       f"up to about {round(c3[C]['q_galaxy_max'])} / {round(c3[A]['q_galaxy_max'])}",
       rng(c4[C]["old_100kpc"]) + " / " + rng(c4[A]["old_100kpc"]) + " of the law at 100 kpc", kids,
       "$\\log M_b$ {} to {}".format(*[list(c4[C]["old_100kpc"])[i] for i in (0, -1)])]
# phrase of the box -> the words of CORRECTION.md that carry it
cor = {"at most 59.5 $M_b$": "`hSupply : c.S ≤ 59.5`", "at least 60 $r_M$": "`hReach : 60 ≤ c.x`", "At exactly 60 $r_M$": "at exactly 60 r_M",
       "61 $r_M$ and 60 $M_b$": "(61 r_M, 60 M_b)", "retention of 0.0909": "retention of 0.0909", "\\sqrt{Q(Q+1)/2}": "k_J = mu_K sqrt(Q (Q + 1)/2)",
       "+0.78 / +0.89 dex": "+0.78 / +0.89 dex", "``5-28 \\%''": "5-28 %", "at most 1.727 $M_b$": "at most 1.727 M_b", "$\\log M_b$ 10.7 and 10.9": "log M_b 10.7 and 10.9"}
b = flat(blocks[1]) if len(blocks) == 2 else ""
check("K4 the box carries every number as read again from hnc1_check.json", all(p in b for p in box), repr([p for p in box if p not in b] or f"{len(box)} phrases"))
check("K4b the other numbers of the box stand in CORRECTION.md", all(p in b and w in COR for p, w in cor.items()), repr([p for p, w in cor.items() if p not in b or w not in COR] or f"{len(cor)} phrases"))
LABEL = (r"10\.5281/zenodo\.24651726|[Vv]ersion 1\.[23]|HNC1|NOGO1|CLA2|NDT1|\b[HC]\d{1,2}\b|closure_2026_12_18|\\ngverr\{\d\}|\\begin\{minipage\}\{0\.965"
         r"|\\setlength\{\\itemsep\}\{1pt\}|\\setlength\{\\parskip\}\{0pt\}|NGV13")
def rest(s, phrases):
    for p in sorted(phrases, key=len, reverse=True): s = s.replace(p, " ")
    return re.findall(r"\S*\d\S*", re.sub(LABEL, " ", s))
left = rest(b, box + list(cor)); check("K5 no number of the box is without a source", not left, repr(left) if left else "")

meta = json.loads(rec); m = meta["metadata"]; o = json.loads(rb(OLD, STEM + "_2026.zenodo.json"))
par = re.match(r"<p><strong>Version 1\.3: ERRATA ONLY.*?</p>", m["description"], re.S); par = par[0] if par else ""
want = [supply + " M_b", "the smallest margin is " + short + " M_b", f"in all {cells} recorded cells", kids]
wcor = {"at most 59.5 M_b": "`hSupply : c.S ≤ 59.5`", "reach 61 r_M, supply 60 M_b": "(61 r_M, 60 M_b)", "k_J = mu_K sqrt(Q (Q + 1)/2)": "k_J = mu_K sqrt(Q (Q + 1)/2)",
        '"5-28 %" of the law at 100 kpc': "5-28 %", "at most 1.727 M_b": "at most 1.727 M_b"}
left = rest(re.sub(r"\([1-4]\)", " ", par), want + list(wcor))
check("K6 the description's new paragraph: every number has the same source", all(p in par for p in want) and all(p in par and w in COR for p, w in wcor.items()) and not left,
      repr([p for p in want + list(wcor) if p not in par] + left or f"{len(want) + len(wcor)} phrases"))
notes = re.findall(r" <strong>\[corrected in version 1\.3, item (\d): [^\]]*\]</strong>", m["description"])
d0 = re.sub(r" <strong>\[corrected in version 1\.3, item \d: [^\]]*\]</strong>", "", m["description"][len(par):])
check("K7 the description without the paragraph and the marks is version 1.2's", d0 == o["metadata"]["description"] and sorted(notes) == ["1", "2", "3"], f"marks for items {notes}")
same = {k: v for k, v in m.items() if k not in ("description", "version", "publication_date")} == {k: v for k, v in o["metadata"].items() if k not in ("description", "version", "publication_date")}
check("K8 record: version 1.3, status READY, no deposited block, other fields as before", same and m["version"] == "1.3"
      and meta["prepared"]["status"] == "READY" and "deposited" not in meta)

# --- the supplement and the PDF
new, prev = zipfile.ZipFile(io.BytesIO(zb)), zipfile.ZipFile(os.path.join(OLD, STEM + "_supplement_2026.zip"))
np_, pp = {n: new.read(n) for n in new.namelist()}, {n: prev.read(n) for n in prev.namelist()}
lane = {f"{LANE}/{f}": rb(ROOT, LANE, f) for f in os.listdir(os.path.join(ROOT, LANE)) if not f.startswith((".", "__"))}
check("K9 supplement = version 1.2's files unchanged + HNC1's folder, under 5 MB", np_ == {**pp, **lane} and len(new.namelist()) == len(np_) and len(zb) < 5e6,
      f"{len(pp)} + {len(lane)} files, {len(zb)} bytes")
mail = re.compile(rb"[\w.+-]+@[\w-]+\.[A-Za-z][\w.]{1,}"); home = re.compile(rb"/" + rb"Users/|/" + rb"home/\w|C:" + rb"\\Users"); user = getpass.getuser().encode()
kit = {os.path.basename(p): rb(p) for p in glob.glob(os.path.join(H, "*")) if os.path.isfile(p) and not p.endswith((".zip", ".pdf")) and "check" not in os.path.basename(p).replace("ngv13_check.py", "")}
txt = subprocess.run(["pdftotext", pdf, "-"], capture_output=True).stdout
info = subprocess.run(["pdfinfo", pdf], capture_output=True).stdout
hits = [n for n, x in {**kit, **np_, "the PDF text": txt, "the PDF info": info, "planted": extra}.items() if mail.search(x) or home.search(x) or user in x]
check("K10 no e-mail address, home path or user name in the kit, the PDF or the supplement", not hits, repr(hits) if hits else f"{len(kit) + len(np_)} files")
pages = {i + 1: re.findall(r"\[E(\d)\]", p) for i, p in enumerate(txt.decode().split("\f"))}
n = sum(len(v) for v in pages.values())
check("K11 the PDF shows its version line, no draft mark, and all marks (12 in the text, 2 in the box) and is newer than the TeX", n == 14 and "version 1.3" in txt.decode() and "not deposited" not in txt.decode()
      and os.path.getmtime(pdf) >= os.path.getmtime(os.path.join(H, STEM + "_2026.tex")), "marks by page " + str({k: ["E" + x for x in v] for k, v in pages.items() if v}))
say(f"md5 TeX {md5(rb(H, STEM + '_2026.tex'))}  PDF {md5(rb(pdf))}  record {md5(rb(H, STEM + '_2026.zenodo.json'))}  supplement {md5(rb(H, STEM + '_supplement_2026.zip'))}")
if MUT:
    declared = {"K1", "K3", "K4", "K5", "K6", "K8", "K10"}
    say(f"failed {sorted(set(bad))}; " + ("TWIN: DETECTED, exactly the declared checks fail" if set(bad) == declared else f"TWIN: NOT AS DECLARED {sorted(declared)}"))
else: say("ALL CHECKS PASS" if not bad else f"{len(bad)} CHECK(S) FAILED")
say("kappa = 1/2 is FITTED. Adopts nothing. Footings never pooled.")
open(OUT, "w", encoding="utf-8").write("\n".join(lines) + "\n")
sys.exit(1 if bad else 0)
