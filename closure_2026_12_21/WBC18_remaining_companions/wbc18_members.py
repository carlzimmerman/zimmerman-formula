#!/usr/bin/env python3
"""WBC18 addendum G: which stars are listed members of a star cluster or moving group?  Information only; moves no verdict.

Source: Hunt & Reffert 2024 (A&A 686, A42; VizieR J/A+A/686/A42), asked by Gaia DR3 id in small queries. The DR3 ids come from
WBC18_id_chain.csv, as text. Writes WBC18_cluster_members.csv, one row per system of the 185.
Controls: a known member must be in every reply (or it was cut off); the published 360 must give the table of the other session
(WIN2_corrected_records/catalogue_recheck/win2_clusters.csv); ids with an altered last digit must find nothing.
Usage: python3 -I wbc18_members.py
"""
import collections
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_common import B262, B98, HERE, VIZIER, curl, is_id, read_csv, write_csv  # noqa: E402

MEMBERS, CLUSTERS = "J/A+A/686/A42/members", "J/A+A/686/A42/clusters"
TYPE = {"o": "open cluster", "m": "moving group", "g": "globular cluster", "d": "dissolved cluster", "r": "rejected object"}
OTHER = HERE.parent / "WIN2_corrected_records/catalogue_recheck/win2_clusters.csv"


def ask(table, cols, line, need=None):
    """One query, rows as text. `need` (column, value) has to be in the reply."""
    body = "\n".join([f"-source={table}", "-out=" + ",".join(cols), "-out.max=unlimited", line]) + "\n"
    for k in range(5):
        o, rows, head, on = curl(["--data-binary", body, VIZIER], 60), [], None, False
        for x in o.split("\n"):
            c = [y.strip() for y in x.split("\t")]
            if not x.strip() or x.startswith("#"):
                continue
            if c[0] == cols[0]:
                head, on = c, False
            elif x.startswith("---"):
                on = True
            elif on and head:
                rows.append(dict(zip(head, c)))
        if "#RESOURCE" in o and "****" not in o and (need is None or any(r.get(need[0]) == need[1] for r in rows)):
            return rows
        time.sleep(4 * (k + 1))
    raise SystemExit(f"FAIL no complete answer from {table}")


def look_up(ids, known):
    """{DR3 id: [(cluster, probability), ...]}"""
    hit, ids = collections.defaultdict(list), sorted(ids)
    for i in range(0, len(ids), 150):
        for r in ask(MEMBERS, ["recno", "Name", "GaiaDR3", "Prob"], "GaiaDR3=" + ",".join(ids[i:i + 150] + [known]), ("GaiaDR3", known)):
            hit[r["GaiaDR3"]].append((r["Name"], r["Prob"]))
        time.sleep(0.5)
    return hit


def main():
    chain = collections.defaultdict(set)
    for r in read_csv(HERE / "WBC18_id_chain.csv"):
        if is_id(r["dr3_source_id"]):
            chain[r["dr4_source_id"]].add(r["dr3_source_id"])
    ours = [("185", r["third_sid"], r["sid_A"], r["sid_B"]) for r in read_csv(HERE / "WBC18_verdicts.csv")]
    pub = [(lab, r["third_sid"], r["sid_A"], r["sid_B"] or r["sid_A"]) for lab, f in (("262 list", B262 / "WBC14_new_v1_1.csv"), ("98 list", B98 / "WBC16_new.csv")) for r in read_csv(f)]
    stars = {s for x in ours + pub for s in x[1:]}
    ids = {i for s in stars for i in chain[s]}
    print(len(ours), "+", len(pub), "systems,", len(stars), "stars,", len(ids), "DR3 ids; stars without a DR3 id:", sum(not chain[s] for s in stars))
    known = ask(MEMBERS, ["recno", "GaiaDR3"], "recno=7")[0]["GaiaDR3"]
    assert is_id(known) and known not in ids
    hit = look_up(ids, known)
    alt = look_up({i[:-1] + str((int(i[-1]) + 5) % 10) for i in ids}, known)
    n_alt = len(set(alt) - {known})
    print("PASS" if not n_alt else "FAIL", "control: ids with an altered last digit find", n_alt, "stars")
    find = lambda s: {n: p for i in sorted(chain[s]) if i != known for n, p in hit.get(i, [])}  # noqa: E731
    mine = {(lab, c): ("; ".join(sorted(set(find(c)) | set(find(a)) | set(find(b)))), "yes" if find(c) else "no", "yes" if find(a) or find(b) else "no")
            for lab, c, a, b in pub if find(c) or find(a) or find(b)}
    theirs = {(r["list"], r["dr4_source_id"]): (r["group"], r["companion_is_member"], r["host_is_member"]) for r in read_csv(OTHER)}
    print("PASS" if mine == theirs and len(theirs) == 26 else "FAIL", "control: published systems with a listed member", collections.Counter(k[0] for k in mine), "| same as the other session:", mine == theirs)
    names = sorted({n for _, *s in ours for x in s for n in find(x)})
    info = {n: next((r for r in ask(CLUSTERS, ["recno", "Name", "Type", "N", "dist50"], "Name=" + n) if r["Name"] == n), {}) for n in names}
    ver, out = {r["third_sid"]: r for r in read_csv(HERE / "WBC18_verdicts.csv")}, []
    for _, c, a, b in ours:
        m = {k: find(s) for k, s in (("C", c), ("A", a), ("B", b))}
        host = set(m["A"]) | set(m["B"])
        word = "BOTH_LISTED" if set(m["C"]) & host else "DIFFERENT_GROUPS" if m["C"] and host else "COMPANION_ONLY" if m["C"] else "HOST_ONLY" if host else "NOT_LISTED"
        g = sorted(set(m["C"]) | host)
        out.append(dict(third_sid=c, verdict=ver[c]["verdict"], group=ver[c]["group"], word=word, cluster="; ".join(g), type="; ".join(TYPE.get(info[n].get("Type"), "?") for n in g),
                        cluster_stars="; ".join(info[n].get("N", "") for n in g), cluster_distance_pc="; ".join(info[n].get("dist50", "") for n in g),
                        **{f"probability_{k}": "; ".join(v.values()) for k, v in m.items()}, sid_A=a, sid_B=b))
    write_csv(HERE / "WBC18_cluster_members.csv", out)
    for lab, rows in (("pass", [r for r in out if r["verdict"].startswith("PASS")]), ("fail", [r for r in out if not r["verdict"].startswith("PASS")])):
        print(len(rows), "stars that", lab, dict(collections.Counter(r["word"] for r in rows)))
        for r in rows:
            if r["word"] != "NOT_LISTED":
                print("  ", *(r[k] for k in ("third_sid", "group", "word", "cluster", "type", "cluster_stars", "cluster_distance_pc")), "| probability C, A, B:", r["probability_C"] or "-", r["probability_A"] or "-", r["probability_B"] or "-")


if __name__ == "__main__":
    main()
