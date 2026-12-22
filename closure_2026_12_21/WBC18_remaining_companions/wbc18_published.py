#!/usr/bin/env python3
"""WBC18 step 1: is any of the 185 already in this programme's published lists? (FROZEN_CRITERIA.md)

Every companion against the companions and hosts of the 262, the 98 and the withdrawn version 1.0 list (304): by any shared
DR4, DR3 or DR2 id of the id chains, and by position (1", both at the DR4 epoch). A shared host pair is noted, not counted.
Usage: python3 -I wbc18_published.py [--self]    (--self: control, the 262 against the lists; all 262 must be found)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_common import B262, B98, HERE, WIN1, angsep, num, read_csv, write_csv  # noqa: E402


def main():
    V = {r["source_id"]: r for r in read_csv(HERE / "WBC18_gaia_dr4.csv")}
    chain = {}
    for r in read_csv(HERE / "WBC18_id_chain.csv"):
        chain.setdefault(r["dr4_source_id"], {r["dr4_source_id"]}).update(x for x in (r["dr3_source_id"], r["dr2_source_id"]) if x)
    pub = {}
    for tag, f in (("262", B262 / "WBC14_new_v1_1.csv"), ("98", B98 / "WBC16_new.csv"), ("304", B262 / "WBC14_new.csv")):
        for r in read_csv(f):
            for role, c in (("companion", "third_sid"), ("host", "sid_A"), ("host", "sid_B")):
                pub.setdefault(r[c], set()).add(f"{role} in the {tag}")
    byid = {}
    for s in pub:
        for i in chain.get(s, {s}):
            byid.setdefault(i, set()).add(s)
    pos = [(num(V[s]["ra"]), num(V[s]["dec"]), s) for s in pub]
    self_test = "--self" in sys.argv
    rows, n = [], 0
    for r in read_csv(B262 / "WBC14_new_v1_1.csv" if self_test else WIN1 / "win1_candidates_185.csv"):
        c = r["third_sid"]
        a, d = num(V[c]["ra"]), num(V[c]["dec"])
        near = {s for x, y, s in pos if abs(y - d) < 0.001 and angsep(x, y, a, d) <= 1.0}
        ids = {s for i in chain.get(c, {c}) for s in byid.get(i, ()) if angsep(num(V[s]["ra"]), num(V[s]["dec"]), a, d) <= 1.0}
        host = sorted({w for h in (r["sid_A"], r["sid_B"]) for w in pub.get(h, ())})
        hit = near | ids
        n += bool(hit)
        rows.append(dict(third_sid=c, in_published_list="yes" if hit else "no", by_id="yes" if ids else "no", by_position="yes" if near else "no",
                         where="; ".join(sorted({w for s in hit for w in pub[s]})), host_pair_seen="; ".join(host)))
    print(f"{len(rows)} stars; already in a published list: {n}; host pair also in a published list: {sum(bool(x['host_pair_seen']) for x in rows)}")
    if self_test:
        ok = all(x["by_id"] == x["by_position"] == "yes" for x in rows)
        print("PASS" if ok else "FAIL", "control: all 262 found by id and by position")
        return not ok
    write_csv(HERE / "WBC18_published_lists.csv", rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
