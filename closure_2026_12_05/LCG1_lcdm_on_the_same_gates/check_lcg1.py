#!/usr/bin/env python3
"""LCG1 checker: re-reads every `path:line` "excerpt" of TABLE.md and RESULT.md at the pinned commit, checks the
word set, recomputes the LCDM roll-ups and both sides' counts, and checks banned wording outside excerpts.

Usage:
  python3 check_lcg1.py                 # check TABLE.md / RESULT.md next to this script -> exit 0 iff all pass
  python3 check_lcg1.py --twin          # planted-error twin: mutated copies must FAIL (exit 0 iff every mutation is caught)

Information only. Changes no gate word of form B. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
"""
import os
import re
import subprocess
import sys
import tempfile

PIN = "5929acfd1b8c96b606cc4cc92f8cae911c257e5e"
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True).stdout.strip()

WORDS = ["NOT IN THE RECORD", "NOT EVALUATED", "NOT DECIDED", "PASSES", "FAILS"]
ORDER = ["FAILS", "NOT IN THE RECORD", "NOT EVALUATED", "NOT DECIDED", "PASSES"]  # roll-up precedence
CITE = re.compile(r'`([A-Za-z0-9_./\-]+):(\d+)` "([^"]*)"')
BARE = re.compile(r'`([A-Za-z0-9_./\-]+\.[A-Za-z0-9]+):(\d+)`(?! ")')
BANNED = ["confirms", "supports", "rules out", "closes", "proves", "favour", "favor"]
_cache = {}


def show(path):
    if path not in _cache:
        r = subprocess.run(["git", "show", PIN + ":" + path], cwd=REPO, capture_output=True)
        _cache[path] = r.stdout.decode("utf-8", "replace").split("\n") if r.returncode == 0 else None
    return _cache[path]


def check_citations(text, name, log):
    bad = 0
    n = 0
    for m in CITE.finditer(text):
        n += 1
        path, line, exc = m.group(1), int(m.group(2)), m.group(3).replace("\\|", "|")
        lines = show(path)
        if lines is None:
            log.append("FAIL %s: %s not at pin" % (name, path)); bad += 1; continue
        if line < 1 or line > len(lines):
            log.append("FAIL %s: %s:%d out of range" % (name, path, line)); bad += 1; continue
        if len(exc.split()) > 20:
            log.append("FAIL %s: %s:%d excerpt over 20 words" % (name, path, line)); bad += 1
        if exc not in lines[line - 1]:
            log.append("FAIL %s: %s:%d excerpt not on that line: %r" % (name, path, line, exc)); bad += 1
    for m in BARE.finditer(text):
        log.append("FAIL %s: %s:%s cited without an excerpt" % (name, m.group(1), m.group(2))); bad += 1
    log.append("%s: %d citations read at %s, %d failures" % (name, n, PIN[:10], bad))
    return bad, n


def strip_excerpts(text):
    return CITE.sub("", text)


def check_wording(text, name, log):
    bad = 0
    low = strip_excerpts(text).lower()
    for w in BANNED:
        for m in re.finditer(r"\b" + re.escape(w) + r"\b", low):
            ctx = low[max(0, m.start() - 40): m.end() + 40].replace("\n", " ")
            # the criteria and headers name the banned words in a quoted list; allow that list only
            if '"' + w + '"' in low[max(0, m.start() - 1): m.end() + 1]:
                continue
            log.append("FAIL %s: banned word %r: ...%s..." % (name, w, ctx)); bad += 1
    if re.search(r"/Users/|/home/|@[a-z0-9.-]+\.(com|org)", text):
        log.append("FAIL %s: home path or address" % name); bad += 1
    return bad


def word_ok(cell):
    cell = cell.replace("**", "").strip()
    parts = [p.strip() for p in cell.split(" / ")]
    return all(p in WORDS for p in parts), parts


def parse_table(text):
    rows = []
    for ln in text.split("\n"):
        if not ln.startswith("| ") or ln.startswith("| id ") or ln.startswith("|---"):
            continue
        cells = [c.strip() for c in re.split(r"(?<!\\)\|", ln)[1:-1]]
        if len(cells) != 9:
            continue
        rid = cells[0].replace("**", "").strip()
        m = re.match(r"^(G\d+)([a-z]?)(-i\d+)?$", rid)
        if not m:
            continue
        rows.append(dict(id=rid, gate=m.group(1), sub=m.group(2), info=bool(m.group(3)),
                         lcdm=cells[2], formb=cells[5]))
    return rows


def rollup(words):
    for w in ORDER:
        if w in words:
            return w
    return None


def check_table(text, log):
    bad = 0
    rows = parse_table(text)
    gates = [r for r in rows if not r["sub"] and not r["info"]]
    if [g["gate"] for g in gates] != ["G%d" % i for i in range(16)]:
        log.append("FAIL table: gate rows are not G0..G15 in order"); bad += 1
    for r in rows:
        for side in ("lcdm", "formb"):
            ok, _ = word_ok(r[side])
            if not ok:
                log.append("FAIL table: %s %s word %r not in the word set" % (r["id"], side, r[side])); bad += 1
    final = {"lcdm": {}, "canonical": {}, "alt": {}}
    for g in gates:
        subs = [r for r in rows if r["gate"] == g["gate"] and r["sub"] and not r["info"]]
        _, lw = word_ok(g["lcdm"])
        _, fw = word_ok(g["formb"])
        final["lcdm"][g["gate"]] = lw[0]
        final["canonical"][g["gate"]] = fw[0]
        final["alt"][g["gate"]] = fw[-1]
        if subs:
            lsub = [word_ok(s["lcdm"])[1][0] for s in subs]
            ru = rollup(lsub)
            if ru != lw[0]:
                log.append("FAIL table: %s LCDM roll-up %s but row reads %s" % (g["gate"], ru, lw[0])); bad += 1
            for k, foot in ((0, "canonical"), (-1, "alt")):
                fsub = [word_ok(s["formb"])[1][k] for s in subs]
                ruf = rollup(fsub)
                if ruf != fw[k]:
                    log.append("FAIL table: %s form B %s roll-up %s but row reads %s" % (g["gate"], foot, ruf, fw[k]))
                    bad += 1
    log.append("table: %d rows (%d gates), word set and roll-ups checked, %d failures" % (len(rows), len(gates), bad))
    return bad, final


def counts(final, exclude=()):
    out = {}
    for side, d in final.items():
        c = {w: 0 for w in WORDS}
        for g, w in d.items():
            if g not in exclude:
                c[w] += 1
        out[side] = c
    return out


def fmt(c):
    return ", ".join("%s %d" % (w, c[w]) for w in ["PASSES", "FAILS", "NOT DECIDED", "NOT EVALUATED", "NOT IN THE RECORD"])


def check_counts(final, result, log):
    bad = 0
    sets = {"all16": (), "noBYDEF": ("G2", "G7", "G15"),
            "noGRonly": ("G1", "G3", "G4", "G5", "G8", "G9")}
    names = {"lcdm": "LCDM", "canonical": "form B canonical", "alt": "form B alt"}
    for key, ex in sets.items():
        cs = counts(final, ex)
        for side, c in cs.items():
            line = "COUNT %s %s: %s" % (key, names[side], fmt(c))
            if line not in result:
                log.append("FAIL counts: RESULT.md lacks the line %r" % line); bad += 1
            else:
                log.append("ok  " + line)
    return bad


def run(table_path, result_path, log):
    bad = 0
    table = open(table_path, encoding="utf-8").read()
    result = open(result_path, encoding="utf-8").read()
    b, _ = check_citations(table, "TABLE.md", log); bad += b
    b, _ = check_citations(result, "RESULT.md", log); bad += b
    bad += check_wording(table, "TABLE.md", log)
    bad += check_wording(result, "RESULT.md", log)
    b, final = check_table(table, log); bad += b
    bad += check_counts(final, result, log)
    return bad


def main():
    tpath = os.path.join(HERE, "TABLE.md")
    rpath = os.path.join(HERE, "RESULT.md")
    if "--twin" not in sys.argv:
        log = []
        bad = run(tpath, rpath, log)
        print("\n".join(log))
        print("PIN %s" % PIN)
        print("OVERALL: %s (%d failures)" % ("PASS" if bad == 0 else "FAIL", bad))
        sys.exit(0 if bad == 0 else 1)
    table = open(tpath, encoding="utf-8").read()
    result = open(rpath, encoding="utf-8").read()
    caught = 0
    # mutation 1: alter one excerpt by one character
    m = CITE.search(table)
    exc = m.group(3)
    t1 = table[:m.start(3)] + exc[:-1] + ("X" if exc[-1] != "X" else "Y") + table[m.end(3):]
    # mutation 2: flip G10's LCDM roll-up word
    t2 = re.sub(r"^(\| \*\*G10\*\* \|[^|]*\| )\*\*FAILS\*\*", r"\1**PASSES**", table, count=1, flags=re.M)
    # mutation 3: a count line off by one
    r3 = result.replace("COUNT all16 LCDM: PASSES ", "COUNT all16 LCDM: PASSES 1", 1)
    for label, tt, rr in (("excerpt altered", t1, result), ("G10 LCDM roll-up altered", t2, result),
                          ("count altered", table, r3)):
        if tt == table and rr == result:
            print("TWIN %s: mutation did not apply -> TWIN BROKEN" % label)
            continue
        with tempfile.TemporaryDirectory() as d:
            tp, rp = os.path.join(d, "TABLE.md"), os.path.join(d, "RESULT.md")
            open(tp, "w", encoding="utf-8").write(tt)
            open(rp, "w", encoding="utf-8").write(rr)
            log = []
            b = run(tp, rp, log)
        fails = [x for x in log if x.startswith("FAIL")]
        print("TWIN %s: checker %s (%d failures)%s" % (label, "FAILS as required" if b else "PASSES -> NOT CAUGHT", b,
                                                      ("; first: " + fails[0]) if fails else ""))
        caught += 1 if b else 0
    print("TWIN OVERALL: %s (%d of 3 mutations caught)" % ("PASS" if caught == 3 else "FAIL", caught))
    sys.exit(0 if caught == 3 else 1)


if __name__ == "__main__":
    main()
