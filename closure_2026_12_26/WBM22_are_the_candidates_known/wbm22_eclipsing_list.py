"""WBM22 step 1b: the list of VizieR catalogues filed under eclipsing binaries, added to the others."""
from wbm22_lib import *
for t in range(6):
    o = curl(URLS[t % 2], ["-meta", "-kw.Astronomy=Binaries:eclipsing", "-meta.max=3000"], 280); n = [l.split(":", 1)[1].strip() for l in o.split("\n") if l.startswith("#Name:")]; n = [x for x in n if x]
    print("try", t, "catalogues", len(n), "last", n[-1:] , flush=True)
    if len(n) > 500: break
old = [l.strip() for l in open(OUT / "catalogues.txt")]; new = [x for x in n if x not in set(old)]; open(OUT / "catalogues.txt", "a").write("".join(x + "\n" for x in new)); print("added", len(new), "to", len(old))
