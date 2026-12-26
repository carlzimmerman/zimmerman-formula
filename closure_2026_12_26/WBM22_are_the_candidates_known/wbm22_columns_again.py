"""WBM22 step 1b: catalogues that no answer of step 1 named are asked for again, 5 a call and then one a call (VizieR leaves some out of a long answer). No star is asked for here.
Writes columns_5xx.txt / columns_7xx.txt beside the first ones, which wbm22_numbered.py reads as well. Resumable. Information only; adopts nothing; no gate word moves."""
from wbm22_lib import *
D = OUT / "columns"; cats = [c.strip() for c in open(OUT / "catalogues.txt") if c.strip()]; KEEP = ("#Name", "#Title", "#Column")


def missing():
    n = {l.split(":", 1)[1].strip() for f in D.glob("columns_*.txt") for l in f.read_text().split("\n") if l.startswith("#Name")}
    s = {"/".join(x.split("/")[:k]) for x in n for k in range(1, x.count("/") + 2)}; return [c for c in cats if c not in s]


if __name__ == "__main__":
    for start, size in ((500, 5), (700, 1)):
        m = missing(); print("not named yet:", len(m), "| now", size, "a call", flush=True); j = start
        while (D / ("columns_%03d.txt" % j)).exists(): j += 1
        for k in range(0, len(m), size):
            for t in range(2 if size > 1 else 3):
                o = curl(URLS[t % 2 if size == 1 else 0], ["-meta.all", "-source=" + ",".join(m[k:k + size])], 100); L = [l for l in o.split("\n") if l.startswith(KEEP)]
                if L: (D / ("columns_%03d.txt" % j)).write_text("\n".join(L)); j += 1; break
    m = missing(); print("still not named by any answer:", len(m), m)
