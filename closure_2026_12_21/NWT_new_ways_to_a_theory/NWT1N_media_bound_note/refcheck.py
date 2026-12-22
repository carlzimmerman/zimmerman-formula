#!/usr/bin/env python3
"""NWT1N: compare every reference in media_response_bound_2026.tex with Crossref, arXiv, Zenodo or DataCite. Needs the network; ~20 s.
Checked: title, every author's surname in order, volume, first page or article number, year, and that each arXiv id belongs to the
same paper: same authors, and the same title or, where the journal changed the title, the same DOI in arXiv's own record. (An early
version skipped this where a journal record exists, and passed a wrong id.)
Sends only the DOI, arXiv id or Zenodo record number. NWT1N_MUTATE=1 spoils seven entries in memory (volume, page, author, title,
arXiv id, Zenodo number, figshare version): exactly those seven must be reported wrong."""
import json, os, re, sys, time, unicodedata, urllib.parse, urllib.request, xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); MUT = os.environ.get("NWT1N_MUTATE") == "1"
DOI = {"SMM21": "10.1002/adma.202103946", "SS06": "10.1088/0022-3727/39/6/032", "GS10": "10.1088/1367-2630/12/4/043046", "BLG11": "10.1088/1751-8113/44/14/145205",
       "GT00": "10.1002/1522-2616(200010)218:1<61::AID-MANA61>3.0.CO;2-D", "R94": "10.1086/174569", "K63": "10.1098/rstl.1863.0028",
       "NT99": "10.1046/j.1365-8711.1999.02101.x", "B07": "10.1088/0264-9381/24/14/001", "BLT09": "10.1103/PhysRevD.80.023524", "ZL10": "10.1088/0004-637X/712/1/130", "BB15": "10.1103/PhysRevD.91.103536",
       "BK15": "10.1103/PhysRevD.92.103510", "Mis22": "10.1088/1475-7516/2022/11/008", "BM84": "10.1086/162570", "Mil10": "10.1111/j.1365-2966.2009.16184.x", "SZ21": "10.1103/PhysRevLett.127.161302"}
ZEN = {"Z26": "1.21", "Ten26": "3", "Mar26": "2.0.2"}                         # entries whose source is a Zenodo record: the version cited
DCT = {"Dom26": ("10.5281/zenodo.25507591", ""), "Pro26": ("10.6084/m9.figshare.35352124.v4", "4")}   # entries read at DataCite: DOI, and the version if the record gives one
def get(u, n=4):
    for i in range(n):
        try: return urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "python-literature-check"}), timeout=25).read()
        except Exception as e:
            if getattr(e, "code", 0) == 404: return None                          # no such record: reported as a mismatch, not retried
            err = e; time.sleep(3 * (i + 1))
    raise SystemExit(f"no answer from {u.split('/')[2]}: {err}")
def plain(s):
    s = re.sub(r"\\l\{\}", "l", s); s = re.sub(r"\\['\"`^~=.](\{?)(\w)\}?", r"\2", s); s = re.sub(r"<[^>]*>|\\textbf|\\ |[~{}]", " ", s).replace("ł", "l").replace("Ł", "L")
    s = "".join(c for c in unicodedata.normalize("NFKD", s) if not unicodedata.combining(c)); return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()
tex = open(os.path.join(H, "media_response_bound_2026.tex"), encoding="utf-8").read()
bib = {k: " ".join(v.split()) for k, v in re.findall(r"\\bibitem\{(\w+)\}\s*(.*?)(?=\\bibitem|\\end\{thebib)", tex, flags=re.S)}
if MUT:
    for k, a, b in (("SMM21", "textbf{33}", "textbf{34}"), ("R94", " 296 ", " 269 "), ("ALSS26", "A.~Longo, ", ""), ("BB15", "bimetric extension", "bimetric theory"),
                    ("Mis22", "2103.16954", "2208.14308"), ("Ten26", "zenodo.25400254", "zenodo.25466771"), ("Pro26", "35352124.v4", "35352124.v3")):
        assert bib[k].count(a) == 1, (k, a); bib[k] = bib[k].replace(a, b)
cited = {c for g in re.findall(r"\\cite\{([^}]*)\}", tex) for c in g.split(",")}
out, bad = [], 0
def rec(ok, s):
    global bad
    bad += not ok; out.append(("ok    " if ok else "WRONG ") + s)
rec(cited == set(bib), f"{len(bib)} entries, all cited and all defined" + ("" if cited == set(bib) else f": {cited ^ set(bib)}"))
ax = {k: re.findall(r"arXiv:((?:[a-z-]+/)?[\d.]+\d)", v) for k, v in bib.items()}; ids = sorted({i for v in ax.values() for i in v})
with ThreadPoolExecutor(4) as ex:
    fa = ex.submit(get, "https://export.arxiv.org/api/query?max_results=60&id_list=" + ",".join(ids)); fz = {k: ex.submit(get, "https://zenodo.org/api/records/" + re.search(r"zenodo\.(\d+)", bib[k]).group(1)) for k in ZEN}
    fd = {k: ex.submit(get, "https://api.datacite.org/dois/" + urllib.parse.quote(re.search(r"doi:(10\.[^\s,]+)", bib[k]).group(1), safe="/")) for k in DCT}
    cr = {k: json.loads(b)["message"] for k, b in zip(DOI, ex.map(lambda d: get("https://api.crossref.org/works/" + urllib.parse.quote(d, safe="")), DOI.values()))}
A = "{http://www.w3.org/2005/Atom}"; arx = {}
for e in ET.fromstring(fa.result()).findall(A + "entry"):
    arx[re.sub(r"v\d+$", "", e.find(A + "id").text.split("/abs/")[1])] = (" ".join(e.find(A + "title").text.split()), [a.find(A + "name").text for a in e.findall(A + "author")], e.find(A + "published").text[:4], (e.findtext("{http://arxiv.org/schemas/atom}doi") or "").strip().lower())
def title_ok(entry, title):                                # every word of the source title, in order, inside the entry (mathematics aside)
    t = plain(re.sub(r"\$[^$]*\$", " ", re.sub(r"^[IVXLC]+\. ", "", title))); return bool(t) and t in plain(entry)   # Phil. Trans. numbers its papers in Roman figures
def names_ok(entry, surnames):
    head, pos = plain(entry.split("``")[0]), -1
    for s in surnames:
        i = head.find(plain(s), pos + 1)
        if i < 0: return False
        pos = i
    return len(re.findall(r",| and ", entry.split("``")[0].rstrip(", "))) + 1 == len(surnames)
for k, v in bib.items():
    if k in cr:
        m = cr[k]; t = m["title"][0]; sn = [a["family"] for a in m["author"]]; vol = m.get("volume", ""); pg = (m.get("article-number") or m.get("page") or "").split("-")[0]
        y = {str(m[f]["date-parts"][0][0]) for f in ("issued", "published-print", "published-online", "published") if f in m and m[f]["date-parts"][0][0]}
        if DOI[k].startswith("10.1088/1475-7516/"): vol = m["issue"]          # JCAP cites its monthly issue where others give a volume
        c = {"title": title_ok(v, t), "authors": names_ok(v, sn), "volume": not vol or f"\\textbf{{{vol.lstrip('0')}}}" in v or f"\\textbf{{{vol}}}" in v,
             "page": bool(pg) and re.search(rf"(?<!\d)0*{re.escape(pg.lstrip('0'))}(?!\d)", v.split("''")[-1]) is not None, "year": any(f"({x})" in v for x in y)}
        rec(all(c.values()), f"{k:7s} Crossref {DOI[k]}: {'; '.join(sn)}; {t[:90]}; vol {vol}; p {pg}; {'/'.join(sorted(y))}" + ("" if all(c.values()) else "  MISMATCH " + ", ".join(q for q in c if not c[q])))
    for i in ax[k]:
        if i not in arx: rec(False, f"{k:7s} arXiv {i}: not found"); continue
        t, au, y, adoi = arx[i]; same = not title_ok(v, t) and k in DOI and adoi == DOI[k].lower(); sn = [re.search(r"(?:Le )?\S+$", a).group(0) for a in au]; only = k not in cr
        c = {"authors": names_ok(v, sn), "title": title_ok(v, t) or same, "year": f"({y})" in v or not only}
        rec(all(c.values()), f"{k:7s} arXiv {i}: {'; '.join(sn)}; {t[:90]}; {y}" + (f" (the journal changed the title; arXiv gives the same DOI, {adoi})" if same else "") + ("" if all(c.values()) else "  MISMATCH " + ", ".join(q for q in c if not c[q])))
for k, ver in ZEN.items():
    z = json.loads(fz[k].result()); md = z["metadata"]; v = bib[k]; want = plain(re.sub(r"\$[^$]*\$", " ", v.split("``")[1].split("''")[0])); have = plain(md["title"])
    c = {"title": all(w in have.split() for w in want.split()) and len(want.split()) >= .6 * len(have.split()), "author": plain(md["creators"][0]["name"].split(",")[0]) in plain(v.split("``")[0]) and len(md["creators"]) == 1,
         "version": f"version {ver}," in v and re.match(rf"v?{re.escape(ver)}(?![\d.])", str(md.get("version", ""))) is not None, "year": f"({md['publication_date'][:4]})" in v, "doi": z["doi"] in v}
    rec(all(c.values()), f"{k:7s} Zenodo {z['doi']}: {md['creators'][0]['name'].split(',')[0]}; {md['title'][:120]}; version {md.get('version')}; {md['publication_date']}" + ("" if all(c.values()) else "  MISMATCH " + ", ".join(q for q in c if not c[q])))
for k, (doi, ver) in DCT.items():
    b = fd[k].result(); v = bib[k]
    if b is None: rec(False, f"{k:7s} DataCite: no such record"); continue
    a = json.loads(b)["data"]["attributes"]; sn = [c["name"].split(",")[0] if "," in c["name"] else c["name"].split()[-1] for c in a["creators"]]
    c = {"title": title_ok(v, a["titles"][0]["title"]), "authors": names_ok(v, sn), "version": (a.get("version") or "") == ver and ("version " not in v if not ver else doi.endswith(f".v{ver}")), "year": f"({a['publicationYear']})" in v, "doi": a["doi"].lower() == doi}
    rec(all(c.values()), f"{k:7s} DataCite {a['doi']}: {'; '.join(sn)}; {a['titles'][0]['title'][:120]}; version {a.get('version')}; {a['publicationYear']}; {a.get('publisher')}" + ("" if all(c.values()) else "  MISMATCH " + ", ".join(q for q in c if not c[q])))
rest = [k for k in bib if k not in cr and not ax[k] and k not in ZEN and k not in DCT]; rec(not rest, "every entry has a source record" + ("" if not rest else f": missing {rest}"))
out.append(f"{len(out) - bad}/{len(out)} ok; looked up {time.strftime('%Y-%m-%d')}"); s = "\n".join(out) + "\n"
open(os.path.join(H, "refcheck" + ("_MUTATE" if MUT else "") + ".out"), "w", encoding="utf-8").write(s); print(s); sys.exit(1 if bad else 0)
