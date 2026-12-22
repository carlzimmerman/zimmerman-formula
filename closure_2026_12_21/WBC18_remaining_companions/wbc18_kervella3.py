#!/usr/bin/env python3
"""WBC18 step 4: Kervella+2022 table A3 (8.1 million rows) is looked up star by star instead of downloaded.

  ids   every id of every companion's chain, 60 per request, against EDR3-Source and EDR3-Parent
  pos   one 1.0" cone per companion at the catalogue epoch 2016.0
  merge one table in the same layout as the other downloads, so that wbc18_catalogues.py reads it
A known row of the table is looked up first; the run stops if the server does not return it.
Usage: python3 -I wbc18_kervella3.py CATS_DIR ids | pos K N | merge
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_catalogues import load_targets  # noqa: E402
from wbc18_common import RULER, VIZIER, curl, move  # noqa: E402

COLS = ["T", "HIP-Parent", "EDR3-Parent", "EDR3-Source", "RA_ICRS", "DE_ICRS", "Gmag", "TotSc", "Bnd"]
KNOWN = ("6020087747064945920", 251.99847787124, -35.07178943796)


def ask(extra, tries=6):
    """Data lines of one query; None if the server did not give a complete reply."""
    for a in range(tries):
        o = curl(["-G", VIZIER, "--data-urlencode", "-source=J/A+A/657/A7/tablea3", "--data-urlencode", "-out=" + ",".join(COLS),
                  "--data-urlencode", "-out.max=50000"] + [x for e in extra for x in ("--data-urlencode", e)], 90)
        if "#Name: J/A+A/657/A7/tablea3" in o and "Error=" not in o:
            out, on = [], False
            for line in o.split("\n"):
                if RULER.match(line):
                    on = True
                elif on and line.strip() and not line.startswith("#"):
                    out.append(line)
            return out
        time.sleep(5 * (a + 1))
    return None


def main():
    d, mode = Path(sys.argv[1]) / "kervella3", sys.argv[2]
    d.mkdir(parents=True, exist_ok=True)
    if mode == "merge":
        lines = {x for f in d.glob("part_*.txt") for x in f.read_text().split("\n") if x.strip()}
        (d / "table.tsv").write_text("\t".join(COLS) + "\n" + "\n".join("-" * 5 for _ in range(1)) + "\n" + "\n".join(sorted(lines)) + "\n")
        done = sum(1 for f in d.glob("pos_*.done") for _ in f.read_text().split())
        print(len(lines), "different rows;", done, "positions answered;", len(list(d.glob("part_ids_*.txt"))), "id batches answered")
        return 0
    T = load_targets()
    if not any(KNOWN[0] in x for x in ask([f"EDR3-Source={KNOWN[0]}"]) or []) or not any(KNOWN[0] in x for x in ask([f"-c={KNOWN[1]} {KNOWN[2]:+}", "-c.rs=1"]) or []):
        sys.exit("known row not returned; stopping")
    print("known row found by id and by position", flush=True)
    bad = 0
    if mode == "ids":
        ids = sorted({i for t in T for i in t["ids"]})
        for col in ("EDR3-Source", "EDR3-Parent"):
            for k in range(0, len(ids), 60):
                f = d / f"part_ids_{col[5:]}_{k // 60:02d}.txt"
                if f.exists():
                    continue
                r = ask([f"{col}={','.join(ids[k:k + 60])}"])
                bad += r is None
                if r is not None:
                    f.write_text("\n".join(r))
                    print(f.name, len(r), "rows", flush=True)
                time.sleep(1)
        print(len(ids), "ids;", bad, "batches without an answer")
        return bad
    k, n = int(sys.argv[3]), int(sys.argv[4])
    rows, done = [], []
    for t in T[k::n]:
        a, b = move(*t["pos"][0], 2016.0)
        r = ask([f"-c={a:.8f} {b:+.8f}", "-c.rs=1"])
        bad += r is None
        if r is not None:
            rows += r
            done.append(t["sid"])
        time.sleep(0.3)
    (d / f"part_pos_{k}of{n}.txt").write_text("\n".join(rows))
    (d / f"pos_{k}of{n}.done").write_text("\n".join(done))
    print(len(done), "positions answered,", len(rows), "rows,", bad, "without an answer")
    return bad


if __name__ == "__main__":
    sys.exit(main())
