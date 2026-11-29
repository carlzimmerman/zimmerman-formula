#!/usr/bin/env python3
"""Audit for the FBC1 deposit note (2026-11-20). All checks must pass (exit 0):
  C  the certificate's own audit (../fbc1_audit.py) exits 0, and its self-test catches every damaged input;
  T  the theorems named in the note are exactly the public theorems of FBC1.lean;
  N  every number the note quotes is in the file it comes from, and in the built PDF's text;
  S  the sentences the note quotes about other lanes are in those lanes' files;
  P  no pending marker; the standing sentences are present; the component's name is not misused;
  H  no file of the deposit set holds an absolute home path;
  B  the PDF exists and is newer than the TeX.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies bookkeeping, not physics.
Run: python3 fbc1_note_audit.py     (or with --mutate: every damaged note must fail)
"""
import json
import os
import re
import subprocess
import sys

H = os.path.dirname(os.path.abspath(__file__))
F = os.path.abspath(os.path.join(H, ".."))                       # the certificate folder
REPO = os.path.abspath(os.path.join(H, "..", "..", ".."))
TEX = os.path.join(H, "FBC1_form_b_lean_certificate_2026.tex")
PDF = os.path.join(H, "FBC1_form_b_lean_certificate_2026.pdf")
HOME = "/" + "Users" + "/"          # built from parts: never write the literal token in a checker
DEPOSIT_SET = [os.path.join(F, n) for n in (
    "FBC1.lean", "FBC1_MUTATE.lean", "FBC1_AXIOMS.lean", "RESULT.md", "compile.txt", "compile_MUTATE.txt",
    "compile_AXIOMS.txt", "existing_certificates.txt", "existing_certificates_recompile.txt", "fbc1_audit.py",
    "fbc1_build.py", "fbc1_mutants.json", "recompile_existing.sh", "run_compile.sh")] + [os.path.join(H, n) for n in (
    "FBC1_form_b_lean_certificate_2026.tex", "REPRODUCE.md", "fbc1_note_audit.py", "fbc1_build_supplement.py",
    "fbc1_zenodo_publish.py", "fbc1_zenodo_readback.py", "FBC1_form_b_lean_certificate_2026.zenodo.json")]


def read(p):
    return open(p, encoding="utf-8").read()


def run(args, cwd):
    r = subprocess.run([sys.executable, "-I"] + args, capture_output=True, text=True, cwd=cwd)
    lines = r.stdout.strip().splitlines()
    return r.returncode, (lines[-1] if lines else "")


def gather():
    lean = read(os.path.join(F, "FBC1.lean"))
    sweep = read(os.path.join(F, "existing_certificates_recompile.txt"))
    listing = [ln for ln in read(os.path.join(F, "existing_certificates.txt")).splitlines() if ln.strip()]
    mp = json.loads(read(os.path.join(F, "fbc1_mutants.json")))
    cm = read(os.path.join(F, "compile_MUTATE.txt"))
    a_code, a_last = run(["fbc1_audit.py"], F)
    m_code, m_last = run(["fbc1_audit.py", "--mutate"], F)
    pdf_text = subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout if os.path.exists(PDF) else ""
    return dict(tex=read(TEX), lean=lean, sweep=sweep, listing=listing, mp=mp, cm=cm, a=(a_code, a_last),
                m=(m_code, m_last), pdf=pdf_text,
                gcr1=read(os.path.join(REPO, "closure_2026_11_20", "GCR1_gated_collapse_run", "RESULT.md")),
                lfs1=read(os.path.join(REPO, "closure_2026_11_10", "LFS1_leafwise_flux_supply", "RESULT.md")),
                prior=read(os.path.join(REPO, "closure_2026_11_20", "deposit", "QSO1_second_law_closure_note_2026.zenodo.json")),
                toolchain=read(os.path.join(REPO, "fable_independent_2026", "lean_2026", "lean-toolchain")),
                manifest=read(os.path.join(REPO, "fable_independent_2026", "lean_2026", "lake-manifest.json")))


def checks(d):
    out = []

    def add(name, ok, detail=""):
        out.append((name, bool(ok), detail))

    tex, lean, pdf = d["tex"], d["lean"], d["pdf"]
    body = tex.split("\\begin{document}", 1)[-1]

    # C
    add("C the certificate's audit exits 0", d["a"][0] == 0, d["a"][1])
    add("C the certificate audit's self-test catches every damaged input", d["m"][0] == 0, d["m"][1])
    am = re.search(r"audit: (\d+) of (\d+) checks pass", d["a"][1])
    mm = re.search(r"mutation self-test: (\d+) of (\d+) damaged inputs are caught", d["m"][1])
    add("N the note's audit counts are the audit's", bool(am) and bool(mm)
        and f"passes {am.group(1)} of {am.group(2)} checks" in body
        and f"catches {mm.group(1)} of {mm.group(2)} damaged inputs" in body, f"{d['a'][1]} / {d['m'][1]}")

    # T
    public = re.findall(r"^theorem ([A-Za-z0-9_']+)", lean, re.M)
    private = re.findall(r"^private theorem ([A-Za-z0-9_']+)", lean, re.M)
    blk = re.search(r"\\footnotesize\\ttfamily\\raggedright (.*?)\\par\}", tex, re.S)
    named = [x.strip().rstrip(".").replace("\\_", "_") for x in blk.group(1).replace("\n", " ").split(",")] if blk else []
    add("T the note names exactly the public theorems of FBC1.lean, in order", named == public,
        f"{len(named)} named, {len(public)} in the file")
    add("T every theorem name is in the PDF text", all(n in pdf for n in public),
        str([n for n in public if n not in pdf][:4]))

    # N counts
    nerr = len(re.findall(r"FBC1_MUTATE\.lean:\d+:\d+: error", d["cm"]))
    nmut = len(d["mp"]["ranges"])
    tot = d["sweep"].rstrip("\n").split("\n")[-1].split("\t")
    nfiles = int(tot[1].split()[1]); nok = int(tot[2].split()[-1]); nthm = int(tot[3].split()[-1]); nwarn = int(tot[-1].split()[-1])
    in_lanes = sum(1 for ln in d["listing"] if ln.startswith("../../"))
    counts = [
        (f"all {len(public)} theorems", "theorem count in the abstract"),
        (f"{len(public)} Machine-Checked Theorems", "theorem count in the title"),
        (f"each of {nmut} deliberately altered statements", "mutant count in the abstract"),
        (f"the {nmut} declarations ({len(public)} theorems and {len(private)} helper lemmas)", "declaration counts"),
        (f"{nmut} of {nmut} fail; the {nerr} errors", "mutants and errors"),
        (f"{nfiles} certificate files", "recompile file count"),
        (f"{in_lanes} in lane folders", "files in lane folders"),
        (f"and {nfiles - in_lanes} kept in the Lean project folder", "files kept in the Lean folder"),
        (f"{nthm} theorems and lemmas", "recompile theorem count"),
        (f"{nok} of {nfiles} with exit 0; {nwarn} carry linter warnings", "recompile exits and warnings"),
    ]
    for phrase, what in counts:
        add(f"N {what}: the note says \"{phrase}\"", phrase in body)
    add("N the recompile's total line reads no error and no sorry", tot[0] == "TOTAL" and tot[4] == "errors 0"
        and tot[5] == "sorry 0" and nok == nfiles, str(tot))

    # N decimals: (token in the TeX, token in FBC1.lean)
    pairs = [("9.3603", "9.3603e-11"), ("9.3604", "9.3604e-11"), ("1.1312", "1.1312e-10"), ("1.1313", "1.1313e-10"),
             ("67.4", "67400 / 3.0856775814913673e22"), ("0.6847", "0.6847"), ("59.502", "59.502"),
             ("59.5025", "59.5025"), ("10.99", "(10.99:ℝ)"), ("11.0", "< 11.0"), ("5.88", "(5.88:ℝ)"),
             ("5.89", "< 5.89"), ("198", "(198:ℝ)"), ("199", "(199:ℝ)"), ("668.5", "668.5e3"), ("668.6", "668.6e3"),
             ("807.9", "807.9e3"), ("808.0", "808.0e3"), ("5.41", "5.41")]
    for t, l in pairs:
        add(f"N decimal {t}: in the note, in a statement of FBC1.lean and in the PDF", t in body and l in lean and t in pdf)

    # S quoted lanes and identifiers
    add("S GCR1's result holds 99.8", "99.8" in d["gcr1"] and "99.8" in body and "99.8" in pdf)
    add("S LFS1's result holds its label and the two sentences used",
        "ILL-POSED" in d["lfs1"] and "zero polarization charge" in d["lfs1"] and "A static halo cannot grow" in d["lfs1"]
        and "P continued past the edge" in d["lfs1"] and "ILL-POSED" in body)
    add("S the two companion DOIs are the ones in the closure note's deposit record",
        "10.5281/zenodo.24249046" in d["prior"] and "10.5281/zenodo.24405672" in d["prior"]
        and "10.5281/zenodo.24249046" in body and "10.5281/zenodo.24405672" in body
        and "24249046" in pdf and "24405672" in pdf)
    add("S the toolchain and the Mathlib commit are the build's",
        "v4.34.0-rc2" in d["toolchain"] and "85e3a25e006c" in d["manifest"]
        and "v4.34.0-rc2" in body and "85e3a25e006c" in body)

    # P
    pend = [ln for ln in tex.splitlines() if ln.startswith("% PENDING")] + (["pend"] if "\\pend{" in body else [])
    add("P no pending marker", not pend, str(pend))
    add("P the standing sentences are present",
        "$\\kappa=\\tfrac12$ is fitted. The theory is not closed. Nothing here says the data favour this framework." in body
        and "This certifies mathematics, not physics, and it is not a completion of the theory." in body
        and "not peer reviewed" in body)
    low = body.lower()
    add("P the component is never called cold dark matter; no word of a pass or a closed theory",
        "cold dark matter" not in low and "cdm-like" not in low and "theory is closed" not in low
        and "is complete" not in low and "confirms" not in low)

    # H
    bad = []
    for p in DEPOSIT_SET:
        if os.path.exists(p) and HOME in read(p):
            bad.append(os.path.basename(p))
    add("H no home path in the deposit set", not bad, str(bad))
    add("H every file of the deposit set exists", all(os.path.exists(p) for p in DEPOSIT_SET),
        str([os.path.basename(p) for p in DEPOSIT_SET if not os.path.exists(p)]))

    # B
    add("B the PDF exists and is newer than the TeX",
        os.path.exists(PDF) and os.path.getmtime(PDF) >= os.path.getmtime(TEX))
    return out


def mutate(d):
    bump = lambda pat: (lambda t: re.sub(pat, lambda m: m.group(0).replace(m.group(1), str(int(m.group(1)) + 1), 1), t, count=1))
    cases = {
        "a wrong theorem count": dict(d, tex=bump(r"all (\d+) theorems")(d["tex"])),
        "a theorem name dropped": dict(d, tex=d["tex"].replace("Z4\\_exterior\\_clock.", "Z3\\_extra.")),
        "a wrong mutant count": dict(d, tex=bump(r"(\d+) of \d+ fail; the")(d["tex"])),
        "a wrong bracket": dict(d, tex=d["tex"].replace("59.5025", "59.6025")),
        "a wrong recompile count": dict(d, tex=bump(r"(\d+) theorems and lemmas")(d["tex"])),
        "the standing sentence removed": dict(d, tex=d["tex"].replace("The theory is not closed.", "")),
        "the label's second half removed": dict(d, tex=d["tex"].replace("and it is not a completion of the theory", "")),
        "a pending marker": dict(d, tex="% PENDING lane\n" + d["tex"]),
        "the component misnamed": dict(d, tex=d["tex"].replace("a cold dark-energy component", "a cold dark matter component")),
        "a failing certificate audit": dict(d, a=(1, "audit: 23 of 24 checks pass")),
        "a wrong DOI": dict(d, tex=d["tex"].replace("24405672", "24405673")),
        "a stale PDF text": dict(d, pdf=d["pdf"].replace("59.5025", "")),
    }
    bad = 0
    for label, dd in cases.items():
        failed = [n for n, ok, _ in checks(dd) if not ok]
        bad += 0 if failed else 1
        print(("BITES  " if failed else "NO BITE") + f"  {label}" + (f"  -> {failed[0][:70]}" if failed else ""))
    print(f"fbc1_note_audit self-test: {len(cases) - bad} of {len(cases)} damaged notes are caught")
    return 1 if bad else 0


def main():
    d = gather()
    if "--mutate" in sys.argv:
        return mutate(d)
    res = checks(d)
    for name, ok, detail in res:
        if not ok:
            print("FAIL", name, f"[{detail}]" if detail else "")
    npass = sum(1 for _n, ok, _d in res if ok)
    print(f"fbc1_note_audit: {npass} of {len(res)} checks pass")
    return 0 if npass == len(res) else 1


if __name__ == "__main__":
    sys.exit(main())
