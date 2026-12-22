import json, re, sys
W = sys.argv[1]; rows = json.load(open(W + "/data/rows.json")); one = lambda x: re.sub(r"\s+", " ", str(x or "")).strip()
for want in sys.argv[3:]:
    for r in rows:
        if want in r["rel"]:
            print("=" * 20, r["rel"], "| by", re.sub(r"\(.*", "", one(r["discoverer"] or r["author"])).strip(), "|", one(r["discovered_date"]), "| withdrawn", r["withdrawn"]); print("CLAIM:", one(r["claim"] or r["summary"])[:1200]); print(re.sub(r"https?://\S+", "<url>", r["body"])[:int(sys.argv[2])])
