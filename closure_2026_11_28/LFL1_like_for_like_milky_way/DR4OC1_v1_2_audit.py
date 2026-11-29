#!/usr/bin/env python3
"""DR4OC1 v1.2 audit: every quoted number and phrase of the second addendum is checked against the file it comes from.

Each entry is (fragment that must be in the TeX, file, literal that must be in that file). Files and the TeX are
compared after removing markdown asterisks and backticks and collapsing whitespace. Extra checks: the PDF is newer than
the TeX; no home path; the three commits hold what the note says; the Lean certificate is clean and its twin fails in
every theorem; the counts the note states.
  python3 DR4OC1_v1_2_audit.py            audit (exit 1 on any failure)
  python3 DR4OC1_v1_2_audit.py --mutate   twin: every file literal altered by one character; every entry must fail
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
"""
import re, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TEX = HERE / "DR4OC1_v1_2_addendum_2026.tex"
PDF = HERE / "DR4OC1_v1_2_addendum_2026.pdf"
L = "closure_2026_11_28/LFL1_like_for_like_milky_way/"
CRI, CHK, REH = L + "FROZEN_CRITERIA.md", L + "lfl1_checks.out", L + "lfl1_dr3_rehearsal.out"
DEC = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28b_DR4_LIKE_FOR_LIKE.md"
V11 = "closure_2026_11_28/DR4LP1_last_predata_items/DR4OC1_v1_1.zenodo.json"
SEAL = "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json"
INP = "closure_2026_11_25/SBP1_seal_paper/SBP1_lcdm_inputs.json"
DPR = "closure_2026_11_12/DPR1_distinctive_predictions/dpr1_candidates.out"
TAIL = "; p 1 / 1 -> LEVEL [information: NFW with two parameters fitted to DR3, chi2 "

E = [
    ("Version 1.1 (DOI 10.5281/zenodo.24640777)", V11, '"doi": "10.5281/zenodo.24640777"'),
    ("$M_{200} = 5.71\\times10^{11}\\,M_\\odot$", SEAL, '"M200": 571422013258.2932'),
    ("1.8 to 4.0 sigma below the Milky Way masses the seal note cites", CRI, "The fitted halo lies 1.8, 3.6 and 4.0 sigma below them."),
    ("(1.01 to $1.17\\times10^{12}\\,M_\\odot$)", INP, "M200c = 1.17 (+0.21/-0.15)e12"),
    ("(1.01 to $1.17\\times10^{12}\\,M_\\odot$)", INP, "M200c = 1.01 +- 0.24e12"),
    ("1.37 / 1.51 $\\times10^{12}\\,M_\\odot$, lies 1.0 to 2.1 sigma above them", CRI, "1.37 / 1.51e12 (DPR1), lies 1.0 to 2.1 sigma above them"),
    ("1.37 / 1.51 $\\times10^{12}\\,M_\\odot$, lies 1.0 to 2.1 sigma above them", DPR, "M(200) B 13.73e11 R1 11.27e11"),
    ("1.37 / 1.51 $\\times10^{12}\\,M_\\odot$, lies 1.0 to 2.1 sigma above them", DPR, "M(200) B 15.06e11 R1 11.27e11"),
    ("four masses, 0.85, 1.01, 1.17 and 1.38 $\\times10^{12}\\,M_\\odot$", INP, "850000000000.0, 1010000000000.0, 1170000000000.0, 1380000000000.0"),
    ("The halo takes the best of its four masses; form B has no such choice", CRI, "for each analysis and footing, L takes the best of its four masses"),
    ("the sealed scorer's own chi-squared, imported unchanged", CRI, "The chi-squared is computed by MWB1's own chi2_min, imported unchanged."),
    ("BOTH EXCLUDED if both fail at $p < 0.0027$ (counted for neither side)", CRI, "BOTH EXCLUDED if p_F < 0.0027 and p_L < 0.0027"),
    ("FORM B PREFERRED if $\\Delta \\ge 9$", CRI, "FORM B PREFERRED if Delta >= 9"),
    ("PREDICTED HALO PREFERRED if $\\Delta \\le -9$", CRI, "PREDICTED HALO PREFERRED if Delta <= -9"),
    ("LEVEL is a win for neither", CRI, "LEVEL is a win for neither."),
    ("a gap of only 6.6 (canonical footing) and 2.6 (alt footing)", CHK,
     "required precision [canonical]: truth = form B (s = 1), FORM B PREFERRED needs a per-point error of NOT SEPARABLE (|Delta| reaches 6.6"),
    ("a gap of only 6.6 (canonical footing) and 2.6 (alt footing)", CHK,
     "required precision [alt]: truth = form B (s = 1), FORM B PREFERRED needs a per-point error of NOT SEPARABLE (|Delta| reaches 2.6"),
    ("at per-point errors of 0.88 to 7.55\\,\\%", CHK, "PREDICTED HALO PREFERRED needs 0.88 %"),
    ("at per-point errors of 0.88 to 7.55\\,\\%", CHK, "PREDICTED HALO PREFERRED needs 7.55 %"),
    ("No rule was retuned after this was found", DEC, "No rule was retuned after the checks."),
    ("matched by the predicted halo of $0.85\\times10^{12}\\,M_\\odot$", CHK,
     "K3 [canonical] truth = form B (s = 1): chi2 form B 0.00e+00, best halo 5.27 (M200 0.85e12)"),
    ("on the alt footing by the one of $1.17\\times10^{12}\\,M_\\odot$", CHK,
     "K3 [alt] truth = form B (s = 1): chi2 form B 0.00e+00, best halo 2.06 (M200 1.17e12)"),
    ("Ou+24, canonical, 37 points & 8.29 & 7.89 & $-0.40$ & 6.62", REH,
     "[canonical] vector: N 37; chi2 form B 8.29 (s 1.064); predicted halo 9.60 / 8.21 / 7.89 / 8.52 for M200 0.85 / 1.01 / 1.17 / 1.38e12 (best 7.89); Delta -0.40" + TAIL + "6.62]"),
    ("Ou+24, alt & 7.91 & 7.89 & $-0.02$ & 6.62", REH,
     "[alt] vector: N 37; chi2 form B 7.91 (s 1.026); predicted halo 9.60 / 8.21 / 7.89 / 8.52 for M200 0.85 / 1.01 / 1.17 / 1.38e12 (best 7.89); Delta -0.02" + TAIL + "6.62]"),
    ("Eilers+19, canonical, 38 points & 8.57 & 7.94 & $-0.63$ & 7.22", REH,
     "[canonical] vector: N 38; chi2 form B 8.57 (s 1.031); predicted halo 9.95 / 8.35 / 7.94 / 8.60 for M200 0.85 / 1.01 / 1.17 / 1.38e12 (best 7.94); Delta -0.63" + TAIL + "7.22]"),
    ("Eilers+19, alt & 8.82 & 7.94 & $-0.88$ & 7.22", REH,
     "[alt] vector: N 38; chi2 form B 8.82 (s 1.004); predicted halo 9.95 / 8.35 / 7.94 / 8.60 for M200 0.85 / 1.01 / 1.17 / 1.38e12 (best 7.94); Delta -0.88" + TAIL + "7.22]"),
    ("173.9 to 182.1 km/s (form B canonical), 181.6 to 190.1 (form B alt), 164.4 to 187.9 (predicted halo) and 163.6 to 170.5", CHK,
     "bands at P5_V60 (60 kpc): form B 173.9..182.1 / 181.6..190.1 (canonical / alt); predicted halo 164.4..187.9; fitted NFW (information) 163.6..170.5"),
    ("\\textbf{``Yes, register it''}", DEC, 'The owner answered: "Yes, register it".'),
    ("``Deposit the like-for-like test, knowing it can tie or go against you but not for you?''", DEC,
     'Asked "Deposit the like-for-like test, knowing it can tie or go against you but not for you?", the owner answered: "Yes, deposit it".'),
    ("supersedes one sentence of version 1.1's decision D4", DEC, "That sentence no longer applies to LFL1's comparison"),
    ("reproduces 36 deposited numbers with a largest relative difference of zero", CHK,
     "K1 halo copy against the seal note's deposited rows: 36 numbers (12 rows), largest relative difference 0.00e+00 -> PASS"),
    ("its reading of form B equals the sealed scorer's stored DR3 rehearsal", CHK,
     "K2 form B and the fitted NFW on DR3 against MWB1's stored rehearsal (2 analyses, 2 footings): largest relative difference 0.00e+00 -> PASS"),
    ("10 synthetic truths are never mislabelled", CHK, "K3 synthetic truths -> PASS"),
    ("two deliberately broken versions are both detected", L + "lfl1_checks_MUTATE1.out", "CHECKS FAILED (a MUTATE run: FAILED means DETECTED)"),
    ("two deliberately broken versions are both detected", L + "lfl1_checks_MUTATE2.out", "CHECKS FAILED (a MUTATE run: FAILED means DETECTED)"),
    ("\\texttt{a191b4f001}", L + "lfl1_score.py", "(FROZEN_CRITERIA.md, a191b4f001)"),
]


def norm(s):
    return re.sub(r"\s+", " ", s.replace("*", "").replace("`", ""))


def git(*a):
    return subprocess.run(["git", "-C", str(ROOT), *a], capture_output=True, text=True).stdout


def main():
    mutate = "--mutate" in sys.argv
    tex = norm(TEX.read_text(encoding="utf-8"))
    cache, bad = {}, 0
    for frag, rel, lit in E:
        if rel not in cache:
            cache[rel] = norm((ROOT / rel).read_text(encoding="utf-8"))
        want = norm(lit)
        if mutate:
            i = next(k for k, ch in enumerate(want) if ch.isalnum())
            want = want[:i] + ("#" if want[i] != "#" else "@") + want[i + 1:]
        if not (norm(frag) in tex and want in cache[rel]):
            bad += 1
            if not mutate:
                print(f"FAIL ({'TeX' if norm(frag) not in tex else rel}): {frag!r} <- {rel}: {lit!r}")
    extra = []
    if not mutate:
        raw = TEX.read_text(encoding="utf-8")
        chk = (ROOT / CHK).read_text(encoding="utf-8"); reh = (ROOT / REH).read_text(encoding="utf-8")
        extra.append(("PDF newer than the TeX", PDF.exists() and PDF.stat().st_mtime >= TEX.stat().st_mtime))
        extra.append(("no home path in the TeX or the decision", all("/Users/" not in (p).read_text(encoding="utf-8") for p in (TEX, ROOT / DEC))))
        extra.append(("commit a191b4f001 holds the criteria alone", git("diff-tree", "--no-commit-id", "--name-only", "-r", "a191b4f001").split() == [CRI]))
        extra.append(("commit d454d3b5a0 holds the decision alone", git("diff-tree", "--no-commit-id", "--name-only", "-r", "d454d3b5a0").split() == [DEC]))
        run = git("diff-tree", "--no-commit-id", "--name-only", "-r", "8085f60556").split()
        extra.append(("commit 8085f60556 holds the lane's other eleven files", len(run) == 11 and all(p.startswith(L) for p in run) and CRI not in run))
        extra.append(("the criteria were committed before the run", git("merge-base", "--is-ancestor", "a191b4f001", "8085f60556") == "" and
                      subprocess.run(["git", "-C", str(ROOT), "merge-base", "--is-ancestor", "a191b4f001", "8085f60556"]).returncode == 0))
        extra.append(("K3 lists 10 synthetic truths, none WRONG", chk.count("\nK3 [") == 10 and "WRONG" not in chk))
        extra.append(("the four DR3 rehearsal rows all read LEVEL", reh.count("vector: N") == 4 and reh.count("-> LEVEL   [information") == 4))
        lean = (ROOT / L / "LFL1.lean").read_text(encoding="utf-8"); comp = (ROOT / L / "compile.txt").read_text(encoding="utf-8")
        extra.append(("Lean: 9 theorems, compile output is 'exit 0' alone, no sorry", lean.count("\ntheorem ") == 9 and comp.strip() == "exit 0" and "sorry" not in lean))
        twin = (ROOT / L / "LFL1_MUTATE.lean").read_text(encoding="utf-8").split("\n"); tc = (ROOT / L / "compile_MUTATE.txt").read_text(encoding="utf-8")
        starts = [i + 1 for i, l in enumerate(twin) if l.startswith("theorem ")] + [len(twin) + 1]
        errs = sorted({int(m) for m in re.findall(r"LFL1_MUTATE\.lean:(\d+):\d+: error", tc)})
        extra.append(("Lean twin: 9 theorems, each with an error inside its own lines, exit 1",
                      len(starts) == 10 and all(any(a <= e < b for e in errs) for a, b in zip(starts, starts[1:])) and tc.strip().endswith("exit 1")))
        extra.append(("the 1.8 / 3.6 / 4.0 and 1.0 to 2.1 sigma follow from the cited numbers",
                      [round((c - 0.5714) / s, 1) for c, s in ((1.01, 0.24), (1.08, 0.14), (1.17, 0.15))] == [1.8, 3.6, 4.0]
                      and round((1.373 - 1.17) / 0.21, 1) == 1.0 and round((1.506 - 1.01) / 0.24, 1) == 2.1))
        for name, ok in extra:
            if not ok:
                print(f"EXTRA CHECK FAILED: {name}")
    nbad = sum(1 for _, ok in extra if not ok)
    if mutate:
        print(f"MUTATE: {bad} of {len(E)} entries fail (every one must)")
        sys.exit(0 if bad == len(E) else 1)
    print(f"AUDIT: {len(E) - bad} of {len(E)} entries pass; extra checks failed: {nbad} of {len(extra)}")
    sys.exit(1 if (bad or nbad) else 0)


if __name__ == "__main__":
    main()
