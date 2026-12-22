"""Compare what Skydex's main branch holds now with the 14 prepared files (by git blob id), and list what the merge changed."""
import hashlib, json, os, subprocess, sys
OUT, STATE = sys.argv[1:3]; S = json.load(open(STATE)); UP = "macrogrants/skydex"
api = lambda p: json.loads(subprocess.run(["gh", "api", p], capture_output=True, text=True, check=True).stdout)
pr = api(f"repos/{UP}/pulls/{S['pr']}"); print("state", pr["state"], "| merged", pr["merged_at"], "| by", (pr.get("merged_by") or {}).get("login"))
if not pr["merged_at"]: sys.exit(3)
root = api(f"repos/{UP}/git/commits/{pr['merge_commit_sha']}")["tree"]["sha"]; T = {}
def walk(s, pre):
    for e in api(f"repos/{UP}/git/trees/{s}")["tree"]:
        p = pre + e["path"]
        if e["type"] == "blob": T[p] = e["sha"]
        elif any(w.startswith(p + "/") for w in S["changed"]): walk(e["sha"], p + "/")
walk(root, ""); sha = lambda b: hashlib.sha1(b"blob %d\0" % len(b) + b).hexdigest()
bad = [p for p in S["changed"] if T.get(p) != sha(open(os.path.join(OUT, p), "rb").read())]; print("files on Skydex equal to the prepared ones:", len(S["changed"]) - len(bad), "of", len(S["changed"]), bad)
S.update(merged=pr["merged_at"], merge_commit=pr["merge_commit_sha"], equal=not bad); json.dump(S, open(STATE, "w"), indent=1); sys.exit(bool(bad))
