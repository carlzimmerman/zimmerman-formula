"""One row per Skydex page: what it claims, by whom, whether withdrawn, how it was followed up."""
import collections, glob, json, os, re, sys, yaml
W = sys.argv[1]; rows = []; bad = []
L = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
def read(p):
    t = open(p, encoding="utf-8", errors="replace").read(); m = re.match(r"\A\ufeff?---\s*\n(.*?)\n---\s*\n?(.*)\Z", t, re.S)
    if not m: return None, t
    try: return yaml.load(m.group(1), Loader=L) or {}, m.group(2)
    except Exception as e: return {"_err": str(e)[:100]}, m.group(2)
for p in sorted(glob.glob(os.path.join(W, "all", "**", "*.md"), recursive=True)):
    rel = os.path.relpath(p, os.path.join(W, "all")); fm, body = read(p)
    if fm is None or "_err" in fm: bad.append((rel, None if fm is None else fm["_err"])); fm = fm or {}
    where = "waiting" if rel.startswith("waiting/") else "follow" if "/followups/" in rel else "page"
    rows.append(dict(rel=rel, where=where, slug=os.path.basename(rel)[:-3], parent=rel.split("/followups/")[1].split("/")[0] if "/followups/" in rel else "", words=len(body.split()), body=body, **{k: fm.get(k) for k in ("id", "name", "short_description", "claim", "claim_type", "kind", "discoverer", "discovered_date", "withdrawn", "status", "verdict", "outcome", "summary", "relation", "type", "followup_type", "title", "result", "author", "confidence", "domain", "tags")}, keys=sorted(map(str, fm))))
json.dump(rows, open(os.path.join(W, "data", "rows.json"), "w"), default=str)
P = [r for r in rows if r["where"] == "page"]; F = [r for r in rows if r["where"] == "follow"]
print(len(rows), "rows;", len(P), "pages,", len(F), "follow-ups,", len(rows) - len(P) - len(F), "waiting; unreadable front matter", len(bad), bad[:3])
for k in ("claim_type", "withdrawn", "kind"): print(f"\n{k}:", ", ".join(f"{a} {n}" for a, n in collections.Counter(str(r[k]) for r in P).most_common(70)))
print("\nfollow-up keys:", ", ".join(f"{a} {n}" for a, n in collections.Counter(k for r in F for k in r["keys"]).most_common(40)))
print("\nwords per page: median", sorted(r["words"] for r in P)[len(P) // 2], "total", sum(r["words"] for r in P), "| follow-ups total", sum(r["words"] for r in F))
print("\nfinders:", len({str(r["discoverer"]) for r in P})); print(", ".join(f"{re.sub(chr(40)+'.*', '', str(a)).strip()} {n}" for a, n in collections.Counter(str(r["discoverer"]) for r in P).most_common(25)))
