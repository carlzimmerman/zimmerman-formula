"""Send the 14 corrected Skydex files as one change request. Usage: python3 -I skd1_send.py BASE_COPY OUT PR_TEXT STATE ACCOUNT STAGE. Stages: branch (blobs, tree, commit, branch on the fork, then compare) | open (the request itself) | compare (reads only).
Refuses if a live file is no longer the one the correction was built from, or if the branch would change anything but these 14 files."""
import base64, hashlib, json, os, re, subprocess, sys
A, OUT, TXT, STATE, WHO, stage = sys.argv[1:7]; S = json.load(open(STATE)); CH = S["changed"]
UP, FORK, BR = "macrogrants/skydex", f"{WHO}/skydex", "correct-gaia-dr4-companion-pages"
def api(p, data=None, m=None, ok=True):
    a = ["gh", "api", p] + (["--method", m or "POST", "--input", "-"] if data is not None else [])
    r = subprocess.run(a, input=json.dumps(data) if data is not None else None, capture_output=True, text=True)
    if r.returncode and ok: sys.exit(f"REFUSED BY GITHUB {p}: {r.stderr[:400]} {r.stdout[:400]}")
    return json.loads(r.stdout) if r.stdout.strip().startswith(("{", "[")) else {}
sha = lambda b: hashlib.sha1(b"blob %d\0" % len(b) + b).hexdigest(); rd = lambda *p: open(os.path.join(*p), "rb").read()
raw = open(TXT, encoding="utf-8").read().split("\n", 1); assert raw[0].startswith("Title: "); TITLE, BODY = raw[0][7:].strip(), raw[1].strip() + "\n"
me = api("user"); assert me["login"] == WHO, "wrong account"; assert len(CH) == 14 and all(p.startswith("findings/") for p in CH)
def live_tree(commit):
    root = api(f"repos/{UP}/git/commits/{commit}")["tree"]["sha"]; T = {}
    def walk(s, pre):
        t = api(f"repos/{UP}/git/trees/{s}"); assert not t.get("truncated"), pre
        for e in t["tree"]:
            p = pre + e["path"]
            if e["type"] == "blob": T[p] = (e["mode"], e["sha"])
            elif any(w.startswith(p + "/") for w in CH): walk(e["sha"], p + "/")
    walk(root, ""); return root, T
def compare():
    c = api(f"repos/{UP}/compare/main...{WHO}:{BR}"); f = {x["filename"]: (x["status"], x["sha"]) for x in c["files"]}
    want = {p: ("modified", sha(rd(OUT, p))) for p in CH}; print("ahead by", c["ahead_by"], "behind by", c["behind_by"], "| files", len(f), "| exactly the 14 prepared files:", f == want); return f == want and c["ahead_by"] == 1
if stage == "compare": sys.exit(0 if compare() else 1)   # reads only
if stage == "branch":
    M = api(f"repos/{UP}/git/ref/heads/main")["object"]["sha"]; root, T = live_tree(M); bad = [p for p in CH if T.get(p, ("", ""))[1] != sha(rd(A, p))]
    if bad: sys.exit(f"REFUSED: changed on the live site since the correction was built: {bad}")
    print("live main", M[:10], "- all 14 files are still the ones the correction was built from"); tree = []
    for p in CH:
        b = rd(OUT, p); r = api(f"repos/{FORK}/git/blobs", dict(content=base64.b64encode(b).decode(), encoding="base64")); assert r["sha"] == sha(b), p; tree.append(dict(path=p, mode=T[p][0], type="blob", sha=r["sha"]))
    t = api(f"repos/{FORK}/git/trees", dict(base_tree=root, tree=tree)); who = dict(name="Carl Zimmerman", email=f"{me['id']}+{me['login']}@users.noreply.github.com")
    msg = TITLE + "\n\n" + "128 of the 262 and 42 of the 98 companions are in none of the 29 lists now checked; the others are marked as listed before.\nBandit and Smokey withdrawn as discoveries; Fried Okra and Crispy Chicken are tests of published candidates; Bandit's mass corrected.\n\nCo-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>\n"
    c = api(f"repos/{FORK}/git/commits", dict(message=msg, tree=t["sha"], parents=[M], author=who, committer=who)); r = api(f"repos/{FORK}/git/refs", dict(ref=f"refs/heads/{BR}", sha=c["sha"])); print("branch", BR, "at", r["object"]["sha"][:10])
    S.update(main=M, commit=c["sha"], branch=BR); json.dump(S, open(STATE, "w"), indent=1); sys.exit(0 if compare() else "the branch does not hold exactly the 14 files")
if stage == "open":
    if not compare(): sys.exit("REFUSED: the branch does not hold exactly the 14 files")
    have = api(f"repos/{UP}/pulls?state=all&head={WHO}:{BR}")
    if have: sys.exit("REFUSED: a request from this branch exists already: " + have[0]["html_url"])
    r = api(f"repos/{UP}/pulls", dict(title=TITLE, body=BODY, head=f"{WHO}:{BR}", base="main", maintainer_can_modify=True)); S.update(pr=r["number"], url=r["html_url"]); json.dump(S, open(STATE, "w"), indent=1); print("OPENED", r["html_url"], "|", r["title"])
