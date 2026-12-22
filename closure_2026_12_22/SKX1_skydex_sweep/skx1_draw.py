"""Draw the random sample of positive claims. Argument: the sweep folder that holds data/rows.json."""
import json, random, re, sys
W = sys.argv[1]; one = lambda x: re.sub(r"\s+", " ", str(x or "")).strip()
P = [r for r in json.load(open(W + "/data/rows.json")) if r["where"] == "page" and not r["withdrawn"]]
no = re.compile(r"null|limit|refut|audit|correction|non-?detect|retract", re.I)
pos = sorted((r["slug"] for r in P if not no.search(one(r["claim_type"])) and not re.search("zimmerman", one(r["discoverer"]), re.I)))
S = random.Random(20261222).sample(pos, 42); by = {r["slug"]: r for r in P}; print(len(P), "live pages not withdrawn;", len(pos), "with a positive claim; 42 drawn")
json.dump(S, open(W + "/data/sample.json", "w"))
for i, s in enumerate(S): print(f"{i + 1:2d} {s} | {one(by[s]['claim_type'])[:22]} | {one(by[s]['kind'])[:34]}")
