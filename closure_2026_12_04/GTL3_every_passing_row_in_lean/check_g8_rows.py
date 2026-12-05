#!/usr/bin/env python3
"""Check G8_ROWS_REVISED.md against git at the pin.

Per cited excerpt: the path is tracked at 21f11e37cc; the line exists; the excerpt (with \\| read as |) is a verbatim
substring of that line; it has at most 20 words. Per file: no `path:line` without an excerpt; the required elements are
present (G8 word PASSES; G8c by criterion B PASSES with criterion A FAILS beside it and "chosen after grading";
L1-L5 each cited at the review's line; the Jeans sentence and its G0 pointer; the count line 10 / 5 / 1 on each footing;
the decision's count lines cited).

    python3 check_g8_rows.py          # exit 0 iff every check passes; writes check_g8_rows.out
    python3 check_g8_rows.py --twin   # planted errors, each must be caught; writes check_g8_rows_TWIN.out
"""
import os
import re
import subprocess
import sys

PIN = "21f11e37cc"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()
MD = os.path.join(HERE, "G8_ROWS_REVISED.md")
DEC = "closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md"
REV = "closure_2026_12_04/H2N3_h2_step2_independent_review/REVIEW.md"
_cache = {}

CITE = re.compile(r'`([A-Za-z0-9_./\-]+\.[A-Za-z0-9]+):(\d+)`((?:\s+(?:and\s+)?"(?:[^"\\]|\\.)*")*)')
EXC = re.compile(r'"((?:[^"\\]|\\.)*)"')
BARE = re.compile(r'`([A-Za-z0-9_./\-]+\.[A-Za-z0-9]+):(\d+)`')


def lines_at(path):
    if path not in _cache:
        try:
            raw = subprocess.check_output(["git", "show", f"{PIN}:{path}"], cwd=ROOT, stderr=subprocess.DEVNULL)
            _cache[path] = raw.decode("utf-8").split("\n")
        except subprocess.CalledProcessError:
            _cache[path] = None
    return _cache[path]


def check(text):
    fails, n = [], 0
    cited = set()
    for m in CITE.finditer(text):
        path, line, tail = m.group(1), int(m.group(2)), m.group(3)
        excs = [e.replace("\\|", "|") for e in EXC.findall(tail)]
        if not excs:
            fails.append(f"{path}:{line} has no excerpt")
            continue
        L = lines_at(path)
        if L is None:
            fails.append(f"{path} not tracked at {PIN}")
            continue
        if line < 1 or line > len(L):
            fails.append(f"{path}:{line} line out of range")
            continue
        for e in excs:
            n += 1
            if len(e.split()) > 20:
                fails.append(f"{path}:{line} excerpt has {len(e.split())} words")
            if e not in L[line - 1]:
                fails.append(f"{path}:{line} excerpt not verbatim: {e!r}")
            else:
                cited.add((path, line))
    nb = len(BARE.findall(text))
    nc = len(CITE.findall(text))
    if nb != nc:
        fails.append(f"{nb - nc} path:line mention(s) without an excerpt")
    req = {
        "G8 word PASSES": re.search(r"\| \*\*G8\*\* \|[^\n]*\| both \| \*\*PASSES\*\* \|", text),
        "G8c by criterion B PASSES": "PASSES by criterion B" in text,
        "criterion A FAILS beside": "criterion A FAILS (printed beside it)" in text,
        "chosen after grading": "chosen after grading" in text,
        "G8b PASSES (with limits)": re.search(r"\| G8b \|[^\n]*\| both \| PASSES \(with limits\) \|", text),
    }
    need = {
        "decision D1 B line": (DEC, 37), "criterion A line": (DEC, 38), "after grading (39)": (DEC, 39),
        "after grading (40)": (DEC, 40), "printed everywhere": (DEC, 39), "Jeans in words": (DEC, 42),
        "Jeans not graded in G8": (DEC, 41), "charge under G0": (DEC, 43), "G8b limits": (DEC, 45),
        "count line 51": (DEC, 51), "count line 52": (DEC, 52),
        "L1": (REV, 18), "L2": (REV, 22), "L3": (REV, 27), "L4": (REV, 35), "L5": (REV, 38),
    }
    for k, v in req.items():
        if not v:
            fails.append(f"required element missing: {k}")
    for k, pl in need.items():
        if pl not in cited:
            fails.append(f"required citation missing or not verbatim: {k} {pl[0]}:{pl[1]}")
    for foot in ("canonical", "alt"):
        if not re.search(rf"\| {foot} \| 10 \| 5 \| 1 \|", text):
            fails.append(f"count row for {foot} is not 10 / 5 / 1")
    if re.search(r"/(Users|home)/[a-z]", text):
        fails.append("home path in file")
    return fails, n


def mutations(text):
    out = []
    out.append(("excerpt changed", text.replace('"Criterion A, the light cone, reads **FAILS** for form B',
                                                '"Criterion A, the light cone, reads **PASSES** for form B', 1)))
    out.append(("wrong line for criterion A", text.replace(f"{DEC}:38`", f"{DEC}:36`", 1)))
    i = text.index("**A:** ")
    j = text.index("**Chosen after grading:**")
    out.append(("criterion A removed", text[:i] + text[j:]))
    out.append(("'chosen after grading' removed", text.replace("chosen after grading", "chosen", 99)))
    k = text.index("**L3** ")
    k2 = text.index("**L4** ")
    out.append(("L3 removed", text[:k] + text[k2:]))
    out.append(("count changed", text.replace("| canonical | 10 | 5 | 1 |", "| canonical | 9 | 6 | 1 |", 1)))
    out.append(("excerpt over 20 words", text.replace('"No operator-level line at mu_K = 1e9 / Mpc is graded."',
               '"No operator-level line at mu_K = 1e9 / Mpc is graded. The P9 word is made of: one two three four five six"', 1)))
    return out


def main():
    text = open(MD, encoding="utf-8").read()
    twin = "--twin" in sys.argv
    lines = []
    if not twin:
        fails, n = check(text)
        lines.append(f"check_g8_rows: pin {PIN}; {n} excerpts checked")
        lines += [f"FAIL {f}" for f in fails]
        lines.append("CHECK PASSES" if not fails else f"CHECK FAILS ({len(fails)})")
        ok = not fails
        name = "check_g8_rows.out"
    else:
        base, _ = check(text)
        assert not base, base
        ok = True
        for nm, t in mutations(text):
            if t == text:
                lines.append(f"TWIN {nm}: NOT PLANTED")
                ok = False
                continue
            f, _ = check(t)
            lines.append(f"TWIN {nm}: {'caught' if f else 'NOT CAUGHT'} ({f[0] if f else ''})")
            ok &= bool(f)
        lines.append("ALL TWINS CAUGHT" if ok else "A TWIN WAS NOT CAUGHT")
        name = "check_g8_rows_TWIN.out"
    print("\n".join(lines))
    with open(os.path.join(HERE, name), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    sys.exit(0 if ok else 1)


main()
