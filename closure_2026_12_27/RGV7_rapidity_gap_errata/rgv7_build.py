#!/usr/bin/env python3
"""Build version 7 (errata only) of RAPIDITY_GAP_MI_ACTION: the paper and its PDF in the papers folder. Publishes nothing.

  1. reads the version 6 paper and PDF from the commit that deposited them and checks the sha256 (the text on Zenodo);
  2. adds the block of RGV7_BLOCK.md under the title and extends the version line, nothing else;
  3. checks that taking both out again gives version 6 back byte for byte;
  4. converts with the paper's own converter (build_rapidity_gap_pdf.py), extended here by the symbols that converter
     silently dropped from the version 6 PDF (primes, integral signs, dots, hats, some root signs), and checks that no
     character is dropped any more, that TeX misses no glyph, and that the words after the block are those of the
     version 6 PDF. Every other difference in that part is printed.

Usage: python3 rgv7_build.py            exit 0 only if every check passes
"""
import difflib
import hashlib
import importlib.util
import os
import re
import subprocess
import sys
import tempfile
import unicodedata

HERE = os.path.dirname(os.path.abspath(__file__))
PAPERS = os.path.normpath(os.path.join(HERE, "..", "..", "opus_48_extended_research", "papers"))
STEM = "RAPIDITY_GAP_MI_ACTION"
V6_SHA = "3450166d1b8c5bc61e3217d03c1dcb8410f676e9b3c1ab87f305ca14d9870480"
V6_COMMIT = "fbf827ee58"
WHEN = "2026-12-27"
OLD_LINE = "*Version 6 (2026-08-08). Changes from earlier versions are listed in §11.*\n"
NEW_LINE = ("*Version 6 (2026-08-08); version 7 (" + WHEN + ", errata only). Changes from earlier versions are listed "
            "in §11.*\n")
BEGIN, END = "<!-- v7 erratum begin -->\n", "<!-- v7 erratum end -->\n"
bad = []


def check(name, ok, note=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("  " + note if note else ""))
    if not ok:
        bad.append(name)


def v6_file(name):
    top = os.path.join(HERE, "..", "..")
    return subprocess.run(["git", "-C", top, "show", V6_COMMIT + ":opus_48_extended_research/papers/" + name],
                          capture_output=True, check=True).stdout


def converter():
    spec = importlib.util.spec_from_file_location("conv", os.path.join(PAPERS, "build_rapidity_gap_pdf.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


MORE = {"\u222b": r"\int", "\u2261": r"\equiv", "\u22a5": r"\perp", "\u27fa": r"\Longleftrightarrow",
        "\u2032": r"^{\prime}", "\u2033": r"^{\prime\prime}"}
ACCENT = {"\u0302": r"\hat", "\u0303": r"\tilde", "\u0307": r"\dot", "\u0308": r"\ddot"}
GREEK = {"\u03be": r"\xi", "\u03b7": r"\eta"}


def extend(conv):
    """Teach the paper's converter the symbols it dropped. The papers folder is not changed."""
    conv.PROSE.update(MORE)
    conv.INMATH.update(MORE)
    conv.PROSE["\u221a"] = r"\sqrt{\vphantom{(}}"       # \\surd hangs below the line in this font
    plain = conv.fix_prose

    def fix(s):
        s = s.replace("^", "\\^")                      # else pandoc reads x^(..)^ as a superscript and eats both
        s = s.replace("\u1e8d", "x\u0308").replace("\u0227", "a\u0307")
        s = re.sub("(.)([" + "".join(ACCENT) + "])",
                   lambda m: "$" + ACCENT[m[2]] + "{" + GREEK.get(m[1], m[1]) + "}$", s)
        s = re.sub(r"\u222b\u2080\\\^(\u221e|Y)", lambda m: r"$\int_{0}^{" + {"\u221e": r"\infty", "Y": "Y"}[m[1]] + "}$", s)
        s = re.sub("\u221a(\\d+)", r"$\\sqrt{\1}$", s)
        s = s.replace("_\u22a5", r"$_{\perp}$")
        s = s.replace("|---|---|---|", "|" + "-"*58 + "|" + "-"*9 + "|" + "-"*33 + "|")    # script names ran into column 2
        return plain(s)
    conv.fix_prose = fix


def dropped(conv, text):
    """Characters of the prose that the extended converter would still delete."""
    prose = "".join(re.split(r"```.*?```|`[^`\n]*`|\$\$.*?\$\$|\$[^$\n]*\$", text, flags=re.S))
    known = set(conv.PROSE) | set(conv.SUP) | set(conv.SUB) | set(ACCENT) | set("\u2212\u1e8d\u2014\u2013\u201c\u201d\u2019\u2018\u2026\u2022")
    return sorted({c for c in prose if ord(c) >= 0x300 and c not in known})


def words(pdf):
    t = subprocess.run(["pdftotext", "-raw", pdf, "-"], capture_output=True, text=True, check=True).stdout
    t = re.sub(r"\n\d+\n\f", "\n", t)                 # page numbers
    t = re.sub(r"-\n", "", t)                         # words broken at a line end
    t = unicodedata.normalize("NFKC", t).replace("-", "")
    return t


def main():
    sys.dont_write_bytecode = True
    raw = v6_file(STEM + ".md")
    check("the starting text is version 6 as published", hashlib.sha256(raw).hexdigest() == V6_SHA)
    v6 = raw.decode()
    block = open(os.path.join(HERE, "RGV7_BLOCK.md")).read().replace("{WHEN}", WHEN)
    check("the version line occurs exactly once", v6.count(OLD_LINE) == 1)
    v7 = v6.replace(OLD_LINE, NEW_LINE + "\n" + BEGIN + block + END)
    i, j = v7.index("\n" + BEGIN), v7.index(END) + len(END)
    check("without the block and the longer version line it is version 6, byte for byte",
          (v7[:i] + v7[j:]).replace(NEW_LINE, OLD_LINE) == v6)
    src = os.path.join(PAPERS, STEM + ".md")
    open(src, "w").write(v7)

    odd = [ln for ln in block.splitlines() if re.match(r"\s*(\(?(\d+|[A-Za-z]|[ivxlcdm]+)\)|#)\s", ln)]    # pandoc's markers
    items = re.findall(r"^(\d+)\. ", block, re.M)
    check("no line of the block starts like a list item by accident", not odd, repr(odd) if odd else "")
    check("no placeholder is left in the block", not re.search(r"[{]WHEN|THRESH|TODO", block))
    check("the notices are numbered 1 to 7", items == list("1234567"))
    conv = converter()
    before = dropped(conv, v6)
    extend(conv)
    print("symbols the version 6 PDF dropped:", " ".join("U+%04X" % ord(c) for c in before))
    left = dropped(conv, v7)
    check("no character of the paper or the block is dropped", not left, repr(left) if left else "")

    out = os.path.join(PAPERS, "pdf", STEM + ".pdf")
    conv.SRC, conv.OUT = src, out
    log = tempfile.NamedTemporaryFile("w+", suffix=".log", delete=False)
    fd1, fd2 = os.dup(1), os.dup(2)
    sys.stdout.flush()
    cwd = os.getcwd()
    os.chdir(tempfile.mkdtemp())
    os.dup2(log.fileno(), 1), os.dup2(log.fileno(), 2)
    try:
        conv.main()
        sys.stdout.flush()
    finally:
        os.dup2(fd1, 1), os.dup2(fd2, 2)
        os.chdir(cwd)
    text = open(log.name).read()
    check("TeX reports no missing glyph and no error", not re.search(r"could not represent|Missing character|^error",
                                                                     text, re.M))
    rows = subprocess.run(["pdftotext", "-layout", out, "-"], capture_output=True, text=True, check=True).stdout
    names = re.findall(r"^\| `(\w+\.py)` \| (\d+/\d+) \|", v6, re.M)
    check("every script name in the table prints clear of its count",
          all(re.search(re.escape(n) + r"\s+" + c, rows) for n, c in names), f"{len(names)} rows")
    with tempfile.NamedTemporaryFile(suffix=".pdf") as f:
        f.write(v6_file("pdf/" + STEM + ".pdf"))
        f.flush()
        old = words(f.name)
    new = words(out)
    check("no stray dollar sign in the new PDF", "$" not in new, f"version 6 PDF had {old.count('$')}")
    mark = "The theory in one line"                   # its last occurrence is the heading after the block
    a, b = old[old.rindex(mark):], new[new.rindex(mark):]
    body = v6[v6.index("## The theory in one line"):]
    maths = "".join(re.findall(r"\$\$.*?\$\$|\$[^$\n]*\$", body, re.S))
    want = {"\u2032": body.count("\u2032") + 2 * body.count("\u2033") + maths.count("'"),    # a double prime is two
            "\u222b": body.count("\u222b") + maths.count("\\int"),
            "\u2261": body.count("\u2261"), "\u22a5": body.count("\u22a5"),
            "^": "".join(re.split(r"`[^`\n]*`|\$\$.*?\$\$|\$[^$\n]*\$", body, flags=re.S)).count("^")
            - len(re.findall("\u222b\u2080\\^(?:\u221e|Y)", body))}
    a, b = (x.replace("\u27c2", "\u22a5") for x in (a, b))         # TeX's \\perp is read back as U+27C2
    for c, n in want.items():
        check(f"U+{ord(c):04X} is printed as often as the source has it", b.count(c) == n,
              f"source {n}, new PDF {b.count(c)}, version 6 PDF {a.count(c)}")
    head = re.compile(r"Script\s+Checks\s+Content")                # repeated by TeX wherever the table crosses a page
    a, b = head.sub(" ", a), head.sub(" ", b)
    wa, wb = re.findall(r"[A-Za-z]{3,}", a), re.findall(r"[A-Za-z]{3,}", b)
    sm = difflib.SequenceMatcher(None, wa, wb, autojunk=False)
    hunks = [(" ".join(wa[i1:i2]), " ".join(wb[j1:j2])) for t, i1, i2, j1, j2 in sm.get_opcodes() if t != "equal"]
    for h in hunks:
        print("   words differ:  version 6 PDF", repr(h[0]), "  new PDF", repr(h[1]))
    # one place is garbled in the version 6 PDF: "i.e. at g" was swallowed by a broken formula and printed "i.e.atg"
    hunks = [h for h in hunks if h != ("atg", "")]
    check("the words after the block are those of the version 6 PDF", len(hunks) == 0,
          f"{len(wa)} and {len(wb)} words, {len(hunks)} differences")
    check("the PDF carries the dated notice and no draft mark", f"VERSION 7 ERRATA ({WHEN})".replace("-", "") in " ".join(new.split())
          and "not deposited" not in new)
    for p in (src, out):
        print("wrote", os.path.basename(p), os.path.getsize(p), "bytes, md5", hashlib.md5(open(p, "rb").read()).hexdigest())
    print("ALL CHECKS PASS" if not bad else f"{len(bad)} CHECK(S) FAILED")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
