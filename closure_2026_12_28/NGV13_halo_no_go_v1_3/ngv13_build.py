#!/usr/bin/env python3
"""NGV13: build version 1.3 (errata only) of the halo no-go note from the published files of version 1.2.
Writes the TeX, the record text and the supplement in this folder. No network; publishes nothing; edits nothing else.
The additions are: NGV13_BLOCK.tex (the box), NGV13_PARAGRAPH.html (the description), the marks listed below, a
three-line preamble block, the version line. kappa = 1/2 is FITTED. Adopts nothing."""
import json, os, zipfile

H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(H, "..", ".."))
OLD = os.path.join(ROOT, "closure_2026_11_28", "deposit_nogo1_v1_2"); STEM = "NOGO1_counted_once_halo_no_go"
HNC1 = "closure_2026_12_18/HNC1_halo_no_go_corrections"
B, E = "% NGV13 begin\n", "% NGV13 end\n"
DATE = (r"\date{29 November 2026, version 1.2}", r"\date{28 December 2026, version 1.3}")
PRE = B + "\\usepackage{xcolor}\n\\newcommand{\\ngverr}[1]{\\textsuperscript{\\textcolor{red}{\\textbf{[E#1]}}}}\n" + E
# (error number, end of the marked sentence in version 1.2); the mark goes right after it. Each must occur once.
MARKS = [
    (1, "The logic is certified in Lean 4;\nthe physics of each step is its lane's."),
    (4, "the negative-layer route is closed, MBS1 D2)."),
    (1, "the cosmic 5.41 per\nbaryon brought, written per retained baryon."),
    (1, "derives from a hypothesis bundle that no route meets its requirement."),
    (1, "The skeleton certifies the logic only: that the\nhypotheses, granted, close every route."),
    (2, "The dust term's Jeans wavenumber is exactly $\\mu_K$ at any density (L1)."),
    (2, "Jeans wavenumber (the density cancels), the gradient form of the clock's\nacceleration, the step that puts the "
        "phantom beside the dust density, the homogeneity of the frame equation, and the\ncap and window formulas."),
    (2, "The dust's Jeans wavenumber is $\\mu_K$ at any density."),
    (3, "C5 uses H10."),
    (3, "needs four exits at once: H5 or H12, H4 or H6, H8, and H10."),
    (3, "exits are needed, given the hypotheses each route uses), no physics and no number."),
    (4, "exterior 5-28 \\% of the law at 100 kpc (MBS1 D2);"),
]
JMARKS = [
    ("The dust term's Jeans wavenumber is exactly mu_K at any density", 2, "at Newtonian order only"),
    ("Keeping the halo as counted-once charge needs four exits at once (H5 or H12, H4 or H6, H8, and H10)", 3,
     "the last exit is H10, or else H9 together with a key of the other order"),
    ("NOGO1.lean (Lean 4, Mathlib only) certifies the logic only: that the hypotheses, granted, close every route.", 1,
     "the alt supply does not meet its hypothesis; HNC1.lean covers both footings"),
]


def once(s, a, b):
    assert s.count(a) == 1, (s.count(a), a)
    return s.replace(a, b)


def jmark(n, w): return f" <strong>[corrected in version 1.3, item {n}: {w}]</strong>"


def main():
    t = open(os.path.join(OLD, STEM + "_2026.tex"), encoding="utf-8", newline="").read()
    t = once(t, *DATE)
    for n, s in MARKS:
        t = once(t, s, s + "\\ngverr{%d}" % n)
    t = once(t, "\\title{", PRE + "\\title{")
    t = once(t, "\\maketitle\n", "\\maketitle\n" + B + open(os.path.join(H, "NGV13_BLOCK.tex"), encoding="utf-8").read() + E)
    open(os.path.join(H, STEM + "_2026.tex"), "w", encoding="utf-8", newline="").write(t)

    j = json.load(open(os.path.join(OLD, STEM + "_2026.zenodo.json"), encoding="utf-8")); m = j["metadata"]
    d = m["description"]
    for s, n, w in JMARKS:
        d = once(d, s, s + jmark(n, w))
    m["description"] = open(os.path.join(H, "NGV13_PARAGRAPH.html"), encoding="utf-8").read().strip() + d
    m["version"] = "1.3"; m["publication_date"] = "2026-12-28"
    new = {"metadata": m,
           "previous_version": {k: j["deposited"][k] for k in ("doi", "concept_doi", "record", "version", "published")},
           "prepared": {"version": "1.3", "date": "2026-12-28", "status": "READY",
                        "note": "errata only; publication_date must be set to the day of the deposit; needs Carl's dated decision"}}
    json.dump(new, open(os.path.join(H, STEM + "_2026.zenodo.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)

    out = os.path.join(H, STEM + "_supplement_2026.zip")
    with zipfile.ZipFile(os.path.join(OLD, STEM + "_supplement_2026.zip")) as a, zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        for i in a.infolist():
            z.writestr(i, a.read(i))
        for f in sorted(os.listdir(os.path.join(ROOT, HNC1))):
            if f.startswith(".") or f == "__pycache__": continue
            i = zipfile.ZipInfo(f"{HNC1}/{f}", date_time=(2026, 12, 28, 0, 0, 0)); i.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(i, open(os.path.join(ROOT, HNC1, f), "rb").read())
    print("built: TeX", len(t.encode()), "bytes; supplement", os.path.getsize(out), "bytes")


if __name__ == "__main__":
    main()
