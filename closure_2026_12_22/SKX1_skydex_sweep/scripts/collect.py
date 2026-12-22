"""Collect the text of every Skydex finding: the copy on this Mac where the blob is unchanged, the rest through the GitHub API. Text only, nothing is run."""
import concurrent.futures as cf, hashlib, json, os, subprocess, sys
LOCAL, OUT = sys.argv[1:3]; UP = "repos/macrogrants/skydex"
def gh(*a, inp=None):
    r = subprocess.run(["gh", "api", *a], input=inp, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(r.stderr[:300])
    return json.loads(r.stdout)
sha = lambda b: hashlib.sha1(b"blob %d\0" % len(b) + b).hexdigest()
main = gh(f"{UP}/git/ref/heads/main")["object"]["sha"]; tree = gh(f"{UP}/git/trees/{main}?recursive=1"); print("main", main[:10], "entries", len(tree["tree"]), "truncated", tree["truncated"])
T = {e["path"]: e["sha"] for e in tree["tree"] if e["type"] == "blob"}; json.dump(T, open(os.path.join(OUT, "tree.json"), "w"))
want = {p: s for p, s in T.items() if p.startswith("findings/") and p.endswith(".md") and not p.startswith(("findings/code/", "findings/assets/", "findings/images/"))}
def put(p, b):
    q = os.path.join(OUT, "all", p); os.makedirs(os.path.dirname(q), exist_ok=True); open(q, "wb").write(b)
need, same = [], 0
for p, s in want.items():
    q = os.path.join(LOCAL, p); b = open(q, "rb").read() if os.path.isfile(q) else b""
    if b and sha(b) == s: put(p, b); same += 1
    else: need.append((main, p, s))
print("pages", len(want), "| unchanged on this Mac", same, "| to fetch", len(need))
# waiting requests
prs = gh(f"{UP}/pulls?state=open&per_page=100"); wait = []
def files(pr): return pr, gh(f"{UP}/pulls/{pr['number']}/files?per_page=100")
with cf.ThreadPoolExecutor(4) as ex:
    for pr, fs in ex.map(files, prs):
        for f in fs:
            p = f["filename"]
            if p.startswith("findings/") and p.endswith(".md") and not p.startswith(("findings/code/", "findings/assets/")) and f["status"] != "removed": wait.append((pr["head"]["sha"], p, f["sha"], pr["number"]))
print("pages in waiting requests", len(wait))
def batch(items):
    q = "query{repository(owner:\"macrogrants\",name:\"skydex\"){" + " ".join(f"f{i}: object(oid:{json.dumps(it[2])}){{... on Blob{{text isTruncated byteSize}}}}" for i, it in enumerate(items)) + "}}"
    d = gh("graphql", "--input", "-", inp=json.dumps({"query": q}))["data"]["repository"]; return [(it, d[f"f{i}"]) for i, it in enumerate(items)]
todo = need + wait; bad = []; pend = {}
with cf.ThreadPoolExecutor(4) as ex:
    for res in ex.map(batch, [todo[i:i + 40] for i in range(0, len(todo), 40)]):
        for it, r in res:
            if not r or r["text"] is None or r["isTruncated"] or sha(r["text"].encode()) != it[2]: bad.append(it[1]); continue
            if len(it) == 4: put(f"waiting/{it[3]}/" + it[1], r["text"].encode()); pend.setdefault(it[3], []).append(it[1])
            else: put(it[1], r["text"].encode())
json.dump({"main": main, "waiting": pend, "titles": {p["number"]: p["title"] for p in prs}}, open(os.path.join(OUT, "collected.json"), "w"), indent=1); print("could not be read", len(bad), bad[:5])
