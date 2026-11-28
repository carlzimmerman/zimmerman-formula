#!/usr/bin/env python3
"""GS4P1 audit: every quoted number and phrase of the note is checked against the committed file it comes from.

Each entry is (fragment that must be in the TeX, file, literal that must be in that file). Both are compared after removing
markdown asterisks and collapsing whitespace. Extra checks: the PDF is newer than the TeX; no home path in the TeX; every commit
the note names exists; the Lean certificate compiled clean and every theorem of its twin failed.
  python3 GS4P1_audit.py            audit (exit 1 on any failure)
  python3 GS4P1_audit.py --mutate   twin: every file literal altered by one character; every entry must fail
kappa = 1/2 FITTED; one disc excludes no model; not theory closed. Nothing here says the data favour the framework.
"""
import re, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TEX = HERE / "GS4P1_gs4_24110_sealed_test_outcome_2026.tex"
PDF = HERE / "GS4P1_gs4_24110_sealed_test_outcome_2026.pdf"
CI = "closure_2026_11_28/CIA1_gs4_24110_ci21_aperture_search/"
RUN1, RUN2, A1O, AMD, AUD = CI + "cia1_run1_C1_fallback.out", CI + "cia1.out", CI + "cia1_a1.out", CI + "AMENDMENT_A1.md", CI + "AUDIT_2026-11-28.md"
GOV = "campaign_fresh_gravity/CFG942_alma_scoring_readiness/cfg942_gs4_RELEASE.out"
PLAN = "campaign_fresh_gravity/CFG809_gs4_24110_ci21_scoring/FROZEN_CRITERIA.md"
FN2 = "finish_2026_11_04/FN2_dated_tests/"
RES = FN2 + "RESULT_2026-11-28_GS4.md"
P46 = "qwen_claude_field_theory/papers_2026/PAPER46_prediction_ledger_2026.tex"
P46D = "qwen_claude_field_theory/papers_2026/PAPER46_DEPOSIT.md"
D4 = "doors_push_2026_10_22/D4_alma_status/README.md"
AG5 = "argon_push/AG5_november_alma_scoring/README.md"
B20 = "data_assembly/gs4_24110_lit/b20/boogaard-coladder.tex"
IMP = "closure_2026_11_28/GS4P1_gs4_24110_outcome_paper/gs4p1_implied_a0.out"

E = [
    # where and when it was sealed
    ("DOI 10.5281/zenodo.23303805", P46D, "DOI 10.5281/zenodo.23303805"),
    ("deposited on 2026-10-11", P46D, "deposited 2026-10-11"),
    ("SHA-256 be27457d", PLAN, "be27457db6bad870a734c52d2bad92c6669cde53ca7a81553e79154dbedc3714"),
    ("circular speed of 206 km/s at its half-light radius, 7.39 kpc", PLAN, "V_c(R_e) 206 km/s, R_e 7.39 kpc"),
    ("9.82 \\textbar{} 10.09", PLAN, "9.82 \\| 10.09"), ("9.46 \\textbar{} 9.73", PLAN, "9.46 \\| 9.73"),
    ("9.11 \\textbar{} 9.38", PLAN, "9.11 \\| 9.38"), ("10.43 \\textbar{} 10.69", PLAN, "10.43 \\| 10.69"),
    ("10.36 \\textbar{} 10.63", PLAN, "10.36 \\| 10.63"), ("10.33 \\textbar{} 10.60", PLAN, "10.33 \\| 10.60"),
    ("10.24 \\textbar{} 10.51", PLAN, "10.24 \\| 10.51"),
    ("counts against both rivals; negligible gas troubles the dark-energy-tracking branch", P46, "counts against both rivals; negligible gas troubles the dark-energy-tracking branch"),
    ("over $\\pm300$ km/s reaches S/N 5", PLAN, "Detected if S/N ≥ 5."),
    ("162 numbers in all", RUN2, "of 162"),
    ("Expected outcome: nothing is scored on either disc.", D4, "Expected outcome: nothing is scored on either disc."),
    ("the kill never fires", AG5, "the kill never fires"),
    # the governing result
    ("started at 18:25:31 UTC", RES, "started at 18:25:31 UTC"),
    ("SHA-256 c7653ba3", RES, "c7653ba38ca5f3298e882ac5e400c4953bdd560c3d28873ca8797998e013776a"),
    ("0.07153 Jy km/s", GOV, "S dv 0.07153 Jy km/s"),
    ("literal S/N 4.3", GOV, "-> S/N 4.3;"),
    ("decides, is $-0.3$", GOV, "-> S/N -0.3 -> NOT DETECTED"),
    ("$S\\Delta v<1.16305$ Jy km/s", GOV, "S dv < 1.16305 Jy km/s"),
    ("$\\log M_{\\rm gas}<11.200$", GOV, "log M_gas <11.200"),
    ("(11.002 on the", GOV, "/ 11.002 (3.0e-5)"),
    ("NO SIDE on 8 of 8 branches", GOV, "{'NO SIDE': 8}"),
    ("none lies above the limit", RUN2, "sealed requirements above the limit: 0 of 162"),
    ("as recorded on 2026-11-04", FN2 + "OWNER_APPROVAL_2026-11-04_GS4.md", "The frozen MUTATE cannot run on this window"),
    # the post hoc search
    ("peak S/N 6.1", GOV, "peak S/N 6.1"), ("half-light radius 0.78 kpc", GOV, "R_e 0.78 kpc"),
    ("FWHM $248\\pm44$ km/s at $z=1.9975\\pm0.0002$", B20, "1.9975 $\\pm$ 0.0002 & 248 $\\pm$ 44 & CO(6--5)"),
    ("largest S/N $+2.77$", RUN1, "largest S/N at the target: +2.77"), ("p\\_global = 0.0863", RUN1, "p_global = 0.0863"),
    ("$0.371''$ from the catalogue position", RUN2, '= 0.371" from C0'),
    ("reads S/N $+2.41$, not detected", RUN2, "S/N +2.41 -> NOT DETECTED"),
    ("$\\log M_{\\rm gas}<10.94$ inside that", RUN2, "log M_gas < 10.94 (X_CI 1.9e-5)"),
    ("S/N $+5.88$ at the continuum peak, radius $0.20''$, $\\pm100$ km/s", RUN2, 'largest S/N at the target: +5.88 in centre C1, radius 0.20", W 100, v0 +0'),
    ("$S\\Delta v=+0.2186$, $\\sigma=0.0372$", RUN2, "(S dv +0.2186, sigma 0.0372)"),
    ("largest 4.14 of 196", RUN2, "largest 4.14; positions at or above the target: 0"),
    ("With 980 off-source positions none reaches the target", A1O, "at 980 off-source positions"),
    ("(largest 4.58)", A1O, "largest 4.58; at or above the target: 0"),
    ("p\\_global = 0.00102", A1O, "p_global = 0.00102"),
    ("the cell reads S/N $+5.30$", A1O, "mode E: S dv +0.1917, sigma 0.0362, S/N +5.30"),
    ("largest other $|$S/N$|$ is 2.39", A1O, "largest other |S/N| 2.39"),
    ("read $+2.66$ and $+5.30$", A1O, "S dv +0.0623, sigma 0.0234, S/N +2.66"),
    ("read $+2.66$ and $+5.30$", A1O, "S dv +0.1295, sigma 0.0244, S/N +5.30"),
    ("$0.035''$ from the continuum peak", A1O, 'centroid offset 0.035"'),
    ("the cell reads $+5.17$ ($+4.44$ with the", A1O, "S/N +5.17 mode E: S dv +0.3203, sigma 0.0721, S/N +4.44"),
    ("The candidate survives all four graded checks.", A1O, "CANDIDATE SURVIVES A1"),
    ("reproduced the cell exactly", AUD, "reproduced exactly"),
    ("S/N between 4.9 and 6.7", AUD, "Across continuum choices: 4.9 to 6.7"),
    ("below $3.5\\times10^{-4}$", AUD, "p < 3.5e-4"),
    ("Calling it a candidate is fair; calling it a detection is not.", AUD, "Calling it a candidate is fair; calling it a detection is not."),
    # the CO(7-6) rule
    ("observed 269.108 GHz", AMD, "observed 269.108 GHz"),
    ("CONFIRMED BY A SECOND LINE", AMD, '"CONFIRMED BY A SECOND LINE"'),
    ("the line ratio is not fixed in advance", AMD, "line ratio is not fixed in advance"),
    # what it means
    ("$\\log M_{\\rm gas}=10.47$", A1O, "candidate cell as measured (mode P): S dv 0.2186 +- 0.0353 Jy km/s -> log M_gas 10.47"),
    ("(10.42 with the independent continuum", A1O, "candidate cell as measured (mode E): S dv 0.1917 +- 0.0362 Jy km/s -> log M_gas 10.42"),
    ("10.66 if corrected for a 248 km/s line", A1O, "S dv 0.3323 +- 0.0537 Jy km/s -> log M_gas 10.66"),
    ("in 12 of 12 branches", A1O, "{'FRAMEWORK SIDE': 12}"),
    ("$1.861\\times10^{-10}$ m\\,s$^{-2}$", IMP, "g_obs = 1.861e-10 m/s^2"),
    ("from $-0.57\\times10^{-10}$ to $+1.62\\times10^{-10}$", IMP, "a0 implied from -0.57e-10 to +1.62e-10 m/s^2"),
    ("would be $2.77\\times10^{-10}$", IMP, "would be 2.77e-10 (canonical)"),
    # assumptions
    ("moves $\\log M$ by $+0.022$ and $+0.019$ dex", A1O, "log M shifts +0.022 dex"),
    ("moves $\\log M$ by $+0.022$ and $+0.019$ dex", A1O, "log M shifts +0.019 dex"),
    ("by $-0.011$ and $-0.009$ dex", A1O, "log g_obs shifts -0.011 dex"),
    ("by $-0.011$ and $-0.009$ dex", A1O, "log g_obs shifts -0.009 dex"),
    ("by $-0.249$ dex", A1O, "shifts log M_gas by -0.249 dex"),
    ("by $-0.198$ dex", A1O, "instead of 1.9e-5 by -0.198 dex"),
    # record
    ("CFG809 (commit 966d50a87)", GOV, "(966d50a87)"),
    ("ADS/JAO.ALMA\\#2025.1.01377.L", RES, "2025.1.01377.L"),
]
COMMITS = ("966d50a87", "0c6d990ab2", "c99f30e86b", "c0d1e01665", "8d0df255d8")


def norm(s):
    return re.sub(r"\s+", " ", s.replace("*", "")).strip()


def main():
    mut = "--mutate" in sys.argv
    tex = norm(TEX.read_text(encoding="utf-8"))
    fails = 0
    for frag, path, lit in E:
        body = norm((ROOT / path).read_text(encoding="utf-8"))
        L = norm(lit)
        if mut:
            L = L[:-1] + ("X" if L[-1] != "X" else "Y")
        ok_t, ok_f = norm(frag) in tex, L in body
        if not (ok_t and ok_f):
            fails += 1
            if not mut:
                print(f"FAIL  tex:{ok_t} file:{ok_f}  {frag[:60]!r}  <- {path}")
    extra = 0
    if not mut:
        raw = TEX.read_text(encoding="utf-8")
        if not PDF.exists() or PDF.stat().st_mtime < TEX.stat().st_mtime:
            print("FAIL  the PDF is missing or older than the TeX"); extra += 1
        if "/Users/" in raw or str(Path.home()) in raw:
            print("FAIL  a home path is in the TeX"); extra += 1
        for c in COMMITS:
            if c not in raw or subprocess.run(["git", "-C", str(ROOT), "cat-file", "-e", c + "^{commit}"], capture_output=True).returncode != 0:
                print(f"FAIL  commit {c} is not named in the TeX or does not exist"); extra += 1
        comp = (ROOT / (CI + "compile.txt")).read_text(); twin = (ROOT / (CI + "compile_MUTATE.txt")).read_text()
        src = (ROOT / (CI + "CIA1_MUTATE.lean")).read_text().split("\n")
        starts = [i + 1 for i, l in enumerate(src) if l.startswith("theorem")]; ends = starts[1:] + [len(src) + 1]
        errs = {int(m) for m in re.findall(r"CIA1_MUTATE\.lean:(\d+):\d+: error", twin)}
        if not comp.strip().endswith("exit 0") or "error" in comp or "sorry" in comp:
            print("FAIL  the Lean certificate did not compile clean"); extra += 1
        if not twin.strip().endswith("exit 1") or not all(any(a <= e < b for e in errs) for a, b in zip(starts, ends)):
            print("FAIL  a theorem of the Lean twin did not fail"); extra += 1
    n = len(E)
    if mut:
        print(f"MUTATE: {fails} of {n} entries fail (all must)"); sys.exit(1 if fails == n else 0)
    print(f"AUDIT: {n - fails} of {n} entries pass; extra checks failed: {extra}")
    sys.exit(0 if fails == 0 and extra == 0 else 1)


if __name__ == "__main__":
    main()
