"""WBM22 step 1: which VizieR tables on double, spectroscopic or eclipsing stars carry Gaia numbers. No star is asked for here.
argv: catalogue_list out_folder   (resumable; 30 catalogues a call, one call at a time). Information only; adopts nothing; no gate word moves."""
from wbm22_lib import *
OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
cats = [c.strip() for c in open(sys.argv[1]) if c.strip()]; B = [cats[i:i + 30] for i in range(0, len(cats), 30)]


def one(j):
    f = OUT / ("columns_%03d.txt" % j)
    if f.exists(): return
    for t in range(4):
        o = curl(URLS[t % 2], ["-meta.all", "-source=" + ",".join(B[j])], 150); k = [l for l in o.split("\n") if l.startswith(("#Name", "#Title", "#Column"))]
        if "QUERY_STATUS=ERROR" not in o and len(k) > 10: f.write_text("\n".join(k)); return
    print("batch %d failed" % j, flush=True)


def gaia(l):
    """is this column a Gaia number: a width of 17 to 30 and a word that says so"""
    m = re.match(r"#Column\t(\S+)\t\(\s*\??\s*[AIaF](\d+)[^)]*\)\s*(.*)", l)
    return m and 17 <= int(m[2]) <= 32 and re.search(r"gaia|\bE?DR[23]\b|source.?id|unique source", m[1] + " " + m[3], re.I) and not re.search(r"solution|random", m[1] + m[3], re.I) and m[1]


if __name__ == "__main__":
    for j in range(len(B)): one(j)
    T, seen = {}, set()
    for f in sorted(OUT.glob("columns_*.txt")):
        n = None
        for l in f.read_text().split("\n"):
            if l.startswith("#Name"): n = l.split(":", 1)[1].strip(); seen.add(n)
            elif l.startswith("#Title") and n: t = l.split(":", 1)[1].strip()
            elif n and gaia(l): T.setdefault(n, dict(title=t, cols=[]))["cols"].append(gaia(l))
    json.dump(T, open(OUT / "gaia_tables.json", "w"), indent=1); print("catalogues asked %d, answered %d; tables with a Gaia number %d in %d catalogues" % (len(cats), sum(c in seen for c in cats), len(T), len({n.rsplit("/", 1)[0] for n in T})))
