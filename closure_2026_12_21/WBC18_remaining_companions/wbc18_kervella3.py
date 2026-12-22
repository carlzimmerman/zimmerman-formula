#!/usr/bin/env python3
"""WBC18 step 4: Kervella+2022 table A3 (8.1 million rows) is looked up star by star instead of downloaded.

  ids   every id of every companion's chain, 60 per request, against EDR3-Source (the star is listed as somebody's neighbour)
        and EDR3-Parent (the star is the survey's target and has neighbours of its own)
  pos   one 1.0" cone per companion at the catalogue epoch 2016.0
  merge one table in the same layout as the other downloads, so that wbc18_catalogues.py reads it; refuses if a request is missing
Every request with ids also holds a star that is known to be in the table in both roles; an answer without it is not used.
Corrected 2026-12-21 23:21: the first run had stopped after 4 of 12 EDR3-Parent requests and the merge step did not notice.
Usage: python3 -I wbc18_kervella3.py CATS_DIR ids EDR3-Source | ids EDR3-Parent | pos K N | merge
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_catalogues import load_targets  # noqa: E402
from wbc18_common import RULER, VIZIER, curl, move  # noqa: E402

COLS = ["T", "HIP-Parent", "EDR3-Parent", "EDR3-Source", "RA_ICRS", "DE_ICRS", "Gmag", "TotSc", "Bnd"]
KNOWN = ("6020087747064945920", 251.99847787124, -35.07178943796)
BOTH = "2958510160822448128"  # one of the published 262: neighbour in one row, target in two
STEP = 60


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
    T = load_targets()
    ids = sorted({i for t in T for i in t["ids"]})
    if mode == "merge":
        need = [f"part_ids_{c}_{k // STEP:02d}.txt" for c in ("Source", "Parent") for k in range(0, len(ids), STEP)]
        lost = [n for n in need if not (d / n).exists() or BOTH not in (d / n).read_text()]
        seen = {x for f in d.glob("pos_*.done") for x in f.read_text().split()}
        if lost or {t["sid"] for t in T} - seen:
            sys.exit(f"incomplete: {len(lost)} of {len(need)} id requests and {len({t['sid'] for t in T} - seen)} positions have no answer {lost[:4]}")
        lines = {x for f in d.glob("part_*.txt") for x in f.read_text().split("\n") if x.strip()}
        (d / "table.tsv").write_text("\t".join(COLS) + "\n" + "\n".join("-" * 5 for _ in range(1)) + "\n" + "\n".join(sorted(lines)) + "\n")
        print("PASS", len(lines), "different rows;", len(seen), "of", len(T), "positions answered;", len(need), "of", len(need), "id requests answered, the known star in each")
        return 0
    if not any(KNOWN[0] in x for x in ask([f"EDR3-Source={KNOWN[0]}"]) or []) or not any(KNOWN[0] in x for x in ask([f"-c={KNOWN[1]} {KNOWN[2]:+}", "-c.rs=1"]) or []):
        sys.exit("known row not returned; stopping")
    print("known row found by id and by position", flush=True)
    bad = 0
    if mode == "ids":
        for col in sys.argv[3:]:
            for k in range(0, len(ids), STEP):
                f = d / f"part_ids_{col[5:]}_{k // STEP:02d}.txt"
                if f.exists() and BOTH in f.read_text():
                    continue
                r = ask([f"{col}={','.join(ids[k:k + STEP] + [BOTH])}"])
                r = r if r and any(BOTH in x for x in r) else None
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
