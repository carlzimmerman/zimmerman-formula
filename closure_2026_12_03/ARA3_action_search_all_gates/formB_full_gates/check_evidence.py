#!/usr/bin/env python3
"""Check evidence.json and TABLE.md for formB_full_gates.

Checks, per cell: the path is git-tracked at the pinned commit; the line exists; the excerpt is a verbatim substring of
that line (read with `git show <commit>:<path>`); the excerpt has at most 20 words; the word is from the allowed list.
Per file: the same lines also hold at HEAD (reported, a drift would be printed). For TABLE.md: every gate and sub-row
in its word column carries the word evidence.json gives (per footing); no forbidden word; no home path.

    python3 check_evidence.py           # the real check; exit 0 iff every check passes
    python3 check_evidence.py --twin    # a planted-error twin: five mutations, each must be caught; exit 0 iff all bite
"""
import copy
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()
_cache = {}


def lines_at(commit, path):
    k = (commit, path)
    if k not in _cache:
        try:
            raw = subprocess.check_output(["git", "show", "%s:%s" % (commit, path)], cwd=ROOT,
                                          stderr=subprocess.DEVNULL)
            _cache[k] = raw.decode("utf-8").split("\n")
        except subprocess.CalledProcessError:
            _cache[k] = None
    return _cache[k]


def tracked(commit, path):
    r = subprocess.run(["git", "ls-tree", "--name-only", commit, "--", path], cwd=ROOT, capture_output=True, text=True)
    return r.stdout.strip() == path


def check_cells(ev, commit):
    fails = []
    allowed = set(ev["words_allowed"])
    for c in ev["cells"]:
        tag = "%s %s %s:%d" % (c["id"], c["row"], c["path"], c["line"])
        for w in [x.strip() for x in c["word"].split(" / ")]:
            if w not in allowed:
                fails.append("%s word not allowed: %r" % (tag, c["word"]))
        if len(c["excerpt"].split()) > 20:
            fails.append("%s excerpt has %d words" % (tag, len(c["excerpt"].split())))
        if not c["excerpt"].strip():
            fails.append("%s empty excerpt" % tag)
        if not tracked(commit, c["path"]):
            fails.append("%s path not tracked at %s" % (tag, commit[:10]))
            continue
        L = lines_at(commit, c["path"])
        if L is None or c["line"] < 1 or c["line"] > len(L):
            fails.append("%s line out of range" % tag)
            continue
        if c["excerpt"] not in L[c["line"] - 1]:
            fails.append("%s excerpt not on the cited line" % tag)
    return fails


def table_words(path):
    """Rows of TABLE.md's gate table: | id | gate | footing | WORD | ... -> {(id, footing): word}."""
    out = {}
    with open(path) as f:
        for ln in f:
            if not ln.startswith("| "):
                continue
            cells = [x.strip() for x in re.split(r"(?<!\\)\|", ln.strip().strip("|"))]
            if len(cells) < 4 or not re.fullmatch(r"(G\d+[a-d]?|R25|R21|R36|RKZ)", cells[0].strip("*")):
                continue
            rid = cells[0].strip("*")
            foot = cells[2]
            word = cells[3].strip("*")
            out[(rid, foot)] = word
    return out


def check_table(ev, table_path):
    fails = []
    tw = table_words(table_path)
    rows = {r["row"]: r for r in ev["rows"]}
    for rid, r in rows.items():
        if r["word_canonical"] == r["word_alt"]:
            got = tw.get((rid, "both"))
            if got != r["word_canonical"]:
                fails.append("TABLE %s both: %r, evidence %r" % (rid, got, r["word_canonical"]))
        else:
            for foot, key in (("canonical", "word_canonical"), ("alt", "word_alt")):
                got = tw.get((rid, foot))
                if got != r[key]:
                    fails.append("TABLE %s %s: %r, evidence %r" % (rid, foot, got, r[key]))
    head = open(table_path).read()
    if ev["pinned_commit"][:10] not in head or ("All %d cells" % len(ev["cells"])) not in head:
        fails.append("TABLE does not state the pinned commit and the cell count of evidence.json")
    extra = [k for k in tw if k[0] not in rows]
    if extra:
        fails.append("TABLE rows not in evidence: %s" % extra)
    text = open(table_path).read()
    if re.search(r"confirmed", text, re.I):
        fails.append("TABLE contains the word 'confirmed'")
    if re.search("/" + "Users/|/" + r"home/|@[A-Za-z0-9-]+\.[a-z]{2,}", text):  # tokens built at runtime
        fails.append("TABLE contains a home path or an e-mail address")
    cited = set(re.findall(r"`([A-Za-z0-9_./-]+\.(?:md|out|py|json)):(\d+)`", text))
    have = {(c["path"], str(c["line"])) for c in ev["cells"]}
    missing = sorted(x for x in cited if x not in have)
    if missing:
        fails.append("TABLE cites path:line not in evidence.json: %s" % missing[:8])
    # every cited path:line carries at least one of its verbatim excerpts in the table (Markdown pipes escaped as \|)
    bare = []
    for path, line in sorted(cited):
        excs = [c["excerpt"] for c in ev["cells"] if c["path"] == path and str(c["line"]) == line]
        if not any(e in text or e.replace("|", "\\|") in text for e in excs):
            bare.append("%s:%s" % (path, line))
    if bare:
        fails.append("TABLE cites path:line without a verbatim excerpt: %s" % bare)
    return fails


def run(ev, table_path, label):
    commit = ev["pinned_commit"]
    fails = check_cells(ev, commit) + check_table(ev, table_path)
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT).decode().strip()
    drift = []
    if head != commit:
        for c in ev["cells"]:
            L = lines_at(head, c["path"])
            if L is None or c["line"] > len(L) or c["excerpt"] not in L[c["line"] - 1]:
                drift.append("%s %s:%d" % (c["id"], c["path"], c["line"]))
    print("%s: %d rows, %d cells, pinned %s, HEAD %s" % (label, len(ev["rows"]), len(ev["cells"]), commit[:10],
                                                        head[:10]))
    print("  drift at HEAD: %s" % ("none" if not drift else ", ".join(drift)))
    for f in fails:
        print("  FAIL " + f)
    print("  RESULT: %s (%d failures)" % ("PASS" if not fails else "FAIL", len(fails)))
    return fails


def main():
    ev = json.load(open(os.path.join(HERE, "evidence.json")))
    table = os.path.join(HERE, "TABLE.md")
    if "--twin" not in sys.argv:
        sys.exit(1 if run(ev, table, "check") else 0)
    # twin: five planted errors, each must be caught
    bites = []
    m = copy.deepcopy(ev); m["cells"][0]["excerpt"] = m["cells"][0]["excerpt"] + " (planted)"
    bites.append(("excerpt altered", bool(check_cells(m, m["pinned_commit"]))))
    m = copy.deepcopy(ev); m["cells"][1]["line"] += 1
    bites.append(("line shifted by one", bool(check_cells(m, m["pinned_commit"]))))
    m = copy.deepcopy(ev); m["cells"][2]["word"] = "CONFIRMS"
    bites.append(("word outside the list", bool(check_cells(m, m["pinned_commit"]))))
    m = copy.deepcopy(ev); m["cells"][3]["path"] = m["cells"][3]["path"] + ".missing"
    bites.append(("untracked path", bool(check_cells(m, m["pinned_commit"]))))
    m = copy.deepcopy(ev)
    for r in m["rows"]:
        if r["row"] == "G2":
            r["word_canonical"] = r["word_alt"] = "PASSES"
    bites.append(("G2 word flipped against TABLE.md", bool(check_table(m, table))))
    print("twin: planted errors, each must be caught")
    for name, b in bites:
        print("  %-36s %s" % (name, "CAUGHT" if b else "MISSED"))
    ok = all(b for _, b in bites)
    print("  RESULT: %s" % ("TWIN BITES (5 of 5 caught)" if ok else "TWIN DOES NOT BITE"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
