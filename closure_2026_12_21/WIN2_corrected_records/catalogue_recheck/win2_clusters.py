#!/usr/bin/env python3
"""WIN2: which published companions are listed members of a star cluster or moving group?

Stars of one cluster share a motion without orbiting each other, and the published decoy test (motion shifted by 10 or 20 km/s) cannot tell that from a bound
pair. This is information for the notes' limits; it removes no star and changes no status. Source: Hunt & Reffert 2024, A&A 686, A42 (Gaia DR3), by identifier.

  python3 -B win2_clusters.py            writes win2_clusters.csv, win2_clusters.out
  python3 -B win2_clusters.py --shift60  control: altered identifiers, must find nothing (writes win2_clusters_SHIFT60.out only)
"""
import csv, os, sys
from win2_catalogues import HERE, LISTS, SHIFT, bad, own_ids, post, rd
M, K = "J/A+A/686/A42/members", "J/A+A/686/A42/clusters"
own = own_ids(rd(os.path.join(HERE, "win2_id_chain.csv"))); S = {r["dr4_source_id"]: r["status"] for r in rd(os.path.join(HERE, "win2_status.csv"))}
stars = [(tag, r.get("name", ""), r["third_sid"], sorted({r["sid_A"], r["sid_B"] or r["sid_A"]})) for tag, p in LISTS for r in rd(p)]
ids = sorted({bad(i) for _, _, c, h in stars for s in [c] + h for i in own.get(s, {s})}); ctl = post(M, ["recno", "GaiaDR3"], ["recno=7,8,9"])[0]; hit = {}
for i in range(0, len(ids), 180):
    for r in post(M, ["recno", "Name", "GaiaDR3", "Prob", "inrj"], ["GaiaDR3=" + ",".join(ids[i:i + 180] + [ctl["GaiaDR3"]])], ("recno", ctl["recno"])):
        if r["recno"] != ctl["recno"]: hit.setdefault(r["GaiaDR3"], []).append(r)
kind = {r["Name"]: r["Type"] for r in post(K, ["recno", "Name", "Type"], [])}; word = dict(o="open cluster", m="moving group", g="globular cluster", d="dissolved cluster", r="rejected object")
find = lambda s: [r for i in sorted(own.get(s, {s})) for r in hit.get(bad(i), [])]; out = []
for tag, name, c, h in stars:
    a, b = find(c), [r for s in h for r in find(s)]
    if a or b:
        n = sorted({r["Name"] for r in a + b}); out.append(dict(list=tag, name=name, dr4_source_id=c, status=S[c], group="; ".join(n), kind="; ".join(word.get(kind.get(x, ""), kind.get(x, "?")) for x in n), companion_is_member="yes" if a else "no", host_is_member="yes" if b else "no",
                            companion_probability="; ".join(f"{float(r['Prob']):.2f}" for r in a)))
L = [f"{len(stars)} companions, {len(ids)} ids of companions and hosts{', altered (must find nothing)' if SHIFT else ''}; members of clusters and moving groups in Hunt & Reffert 2024"]
for tag, _ in LISTS: g = [o for o in out if o["list"] == tag]; L.append(f"{tag}: {len(g)} systems with a listed member; still new: {sum(o['status'] == 'new' for o in g)}, both stars listed in {sum(o['status'] == 'new' and o['companion_is_member'] == o['host_is_member'] == 'yes' for o in g)}")
L += [f"  {o['list']} {o['name']} {o['dr4_source_id']} {o['status']}: {o['group']} ({o['kind']}); companion {o['companion_is_member']} {o['companion_probability']}, host {o['host_is_member']}" for o in out]
if not SHIFT:
    with open(os.path.join(HERE, "win2_clusters.csv"), "w", newline="", encoding="utf-8") as f: w = csv.DictWriter(f, list(out[0])); w.writeheader(); w.writerows(out)
print("\n".join(L)); open(os.path.join(HERE, "win2_clusters" + ("_SHIFT60" if SHIFT else "") + ".out"), "w").write("\n".join(L) + "\n")
