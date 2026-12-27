"""WBM22: title, table description and columns of every table that holds one of the stars, so that it can be labelled (D5). Sends catalogue names only, one call at a time; resumable. Also asks for the rows after 50,000 of two tables that ended at exactly that number."""
from wbm22_lib import *
import sys
F = OUT / "titles.json"; T = json.load(open(F)) if F.exists() else {}
if len(sys.argv) > 1:
    for n in ("J/A+A/714/A124/table1", "J/MNRAS/506/2269/catalog"):
        r = rows(curl(URLS[0], ["-source=" + n, "-out=recno", "-out.max=5", "recno=50001..50005"], 100)); print("after 50,000:", n, None if r is None else len(r), flush=True)
    sys.exit()
for n in sorted({k.rsplit("/", 1)[0] for k in json.load(open(OUT / "numbered_hits.json"))} | {"J/A+A/670/A68", "J/A+A/691/A242", "J/AJ/153/104", "J/MNRAS/529/1802"}):
    if T.get(n): continue
    for t in range(3):
        x = curl(URLS[0], ["-source=" + n, "-meta.all", "-out.max=0"], 90)
        if "#Title:" in x: break
    else: print("OPEN", n, flush=True); continue
    o, k = dict(title=re.search(r"#Title: *(.*)", x)[1], tables={}), None
    for l in x.split("\n"):
        if l.startswith("#Name:"): k = l[6:].strip()
        elif l.startswith("#Title:") and k and k.count("/") > n.count("/"): o["tables"].setdefault(k, dict(title=l[7:].strip(), cols=[]))["title"] = l[7:].strip()
        elif l.startswith("#Column") and k: c = l.split("\t"); o["tables"].setdefault(k, dict(title="", cols=[]))["cols"].append((c[1], re.sub(r"\s*\[ucd=.*", "", c[3] if len(c) > 3 else "")))
    T[n] = o; json.dump(T, open(F, "w"), indent=1); print(n, "|", o["title"], flush=True)
print("finished", len(T))
