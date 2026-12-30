#!/usr/bin/env python3
"""Build version 2 (errata only) of CLUSTER_ANISOTROPY_MI_TEST_2026: the note and its PDF in real_research/papers.
Publishes nothing.

  1. reads the version 1 note and PDF from the commit that deposited them and checks their md5 against the checksums
     Zenodo serves for version 1 (pinned below, read 2026-12-30);
  2. adds the block of CAE1_BLOCK.md under the author line and extends that line, nothing else;
  3. checks that taking both out again gives version 1 back byte for byte;
  4. converts with pandoc and typst (the version 1 PDF was made with typst), naming fonts that hold every symbol, and
     checks that no glyph falls back to the placeholder font, that the block is printed, and that the letters after the
     block are those of the version 1 PDF, in order. The first difference is printed.

Usage: python3 cae1_build.py            exit 0 only if every check passes
"""
import hashlib
import os
import re
import subprocess
import sys
import tempfile
import unicodedata

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.normpath(os.path.join(HERE, "..", ".."))
PAPERS = os.path.join(TOP, "real_research", "papers")
STEM = "CLUSTER_ANISOTROPY_MI_TEST_2026"
V1_COMMIT = "2d3148d9b0"
V1_MD5 = {".md": "1c20a0302baab51e4a26b86ea828eddd", ".pdf": "c0553e8f6c9c36090068a0c2170d0a59"}   # Zenodo, record 21104820
WHEN = "2026-12-30"
OLD_LINE = "**Carl P. Zimmerman** \u00b7 Briar Creek Tech \u00b7 2026-07-01\n"
NEW_LINE = "**Carl P. Zimmerman** \u00b7 Briar Creek Tech \u00b7 2026-07-01; version 2 (" + WHEN + ", errata only)\n"
BEGIN, END = "<!-- v2 errata begin -->\n", "<!-- v2 errata end -->\n"
FONTS = '#set text(font: ("Libertinus Serif", "STIX Two Math", "Apple Symbols"), fallback: true)\n'
bad = []


def check(name, ok, note=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("  " + note if note else ""))
    if not ok:
        bad.append(name)


def v1_file(ext):
    return subprocess.run(["git", "-C", TOP, "show", V1_COMMIT + ":real_research/papers/" + STEM + ext],
                          capture_output=True, check=True).stdout


def run(cmd):
    return subprocess.run(cmd, capture_output=True, text=True)


def words(pdf):
    t = run(["pdftotext", "-raw", pdf, "-"]).stdout
    t = re.sub(r"\n\d+\n\f", "\n", t)                 # page numbers
    t = re.sub(r"-\n", "", t)                         # words broken at a line end
    return unicodedata.normalize("NFKC", t)


def fonts(pdf):
    return run(["pdffonts", pdf]).stdout


def main():
    sys.dont_write_bytecode = True
    raw = {e: v1_file(e) for e in (".md", ".pdf")}
    for e in raw:
        check(f"the starting {e[1:]} is version 1 as Zenodo serves it", hashlib.md5(raw[e]).hexdigest() == V1_MD5[e])
    v1 = raw[".md"].decode()
    block = open(os.path.join(HERE, "CAE1_BLOCK.md"), encoding="utf-8").read().replace("{WHEN}", WHEN)
    check("the author line occurs exactly once", v1.count(OLD_LINE) == 1)
    v2 = v1.replace(OLD_LINE, NEW_LINE + "\n" + BEGIN + block + END)
    i, j = v2.index("\n" + BEGIN), v2.index(END) + len(END)
    check("without the block and the longer author line it is version 1, byte for byte",
          (v2[:i] + v2[j:]).replace(NEW_LINE, OLD_LINE) == v1)
    check("no placeholder is left in the block", not re.search(r"[{]WHEN|TODO|XXX", block))
    check("the notices are numbered 1 to 7", re.findall(r"^\*\*(\d)\. ", block, re.M) == list("1234567"))
    src = os.path.join(PAPERS, STEM + ".md")
    open(src, "w", encoding="utf-8").write(v2)

    out = os.path.join(PAPERS, STEM + ".pdf")
    tmp = tempfile.mkdtemp()
    typ = os.path.join(tmp, STEM + ".typ")
    r = run(["pandoc", "-s", "-f", "markdown", "-t", "typst", src, "-o", typ])
    check("pandoc converts without a warning", r.returncode == 0 and not r.stderr.strip(), r.stderr.strip()[:200])
    t = open(typ, encoding="utf-8").read()
    head = "= Testing Modified Inertia in Galaxy Clusters"
    check("the title heading is found once in the typst source", t.count(head) == 1)
    t = t.replace(head, FONTS + "#set table(inset: 5pt)\n#show table: set text(size: 9pt)\n" + head)
    open(typ, "w", encoding="utf-8").write(t)
    r = run(["typst", "compile", typ, out])
    check("typst compiles without a warning", r.returncode == 0 and not r.stderr.strip(), r.stderr.strip()[:300])

    f_new = fonts(out)
    with tempfile.NamedTemporaryFile(suffix=".pdf") as f:
        f.write(raw[".pdf"])
        f.flush()
        old, f_old = words(f.name), fonts(f.name)
    new = words(out)
    check("no glyph of the new PDF falls back to the placeholder font", "LastResort" not in f_new,
          "the version 1 PDF " + ("did" if "LastResort" in f_old else "did not") + " use it")
    flat = " ".join(new.split())
    check("the PDF carries the dated notice", f"VERSION 2 ERRATA ({WHEN})" in flat)
    for s in ("\u221213.13%", "\u221233.79%", "+15.77%", "+7.4%", "10.5281/zenodo.24962904"):
        check(f"the PDF prints {s}", s in flat or s.replace("\u2212", "-") in flat)
    check("no stray dollar sign or raw markup in the new PDF", "$" not in new and "<!--" not in new and "**" not in new)
    mark = "Abstract"                                 # the block has no such word; the note's first heading follows it
    check("the block does not use the word that marks the start of version 1", mark not in block)
    a, b = old[old.index(mark):], new[new.rindex(mark):]
    la, lb = re.sub(r"[^A-Za-z]", "", a), re.sub(r"[^A-Za-z]", "", b)
    k = next((n for n, (x, y) in enumerate(zip(la, lb)) if x != y), min(len(la), len(lb)))
    if la != lb:
        print("   letters differ at", k, ": version 1 PDF", repr(la[max(0, k - 40):k + 40]), " new PDF", repr(lb[max(0, k - 40):k + 40]))
    # letters, not words: the version 1 PDF lost the spaces of one line, where a symbol had no glyph
    check("the letters after the block are those of the version 1 PDF, in order", la == lb, f"{len(la)} and {len(lb)} letters")
    odd = sorted({c for c in new if ord(c) >= 0xE000 and unicodedata.category(c) in ("Co", "Cn")})
    check("no private-use or unassigned character in the new PDF text", not odd, repr(odd))
    pages = re.search(r"Pages:\s+(\d+)", run(["pdfinfo", out]).stdout)
    print("pages:", pages.group(1) if pages else "?")
    for p in (src, out):
        print("wrote", os.path.basename(p), os.path.getsize(p), "bytes, md5", hashlib.md5(open(p, "rb").read()).hexdigest())
    print("ALL CHECKS PASS" if not bad else f"{len(bad)} CHECK(S) FAILED")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
