#!/usr/bin/env python3
"""GEX1 "The Question Is gamma": read every data number from the record's committed files.

This is the one script in this folder that needs the repository. It reads each source file as a git blob at a pinned
commit (the public commit origin/main when the file is there; otherwise the local commit HEAD, and the file says which),
checks that the blob equals the bytes on disk, finds the line that holds each number, and writes

    data/facts.json      every number with its source path:line, the commit it was read at and the exact source text
    data/*.csv           the small tables the charts are drawn from (gex1_charts.py reads only these)

Run from the repository root or from this folder:

    nice -n 17 python3 -B gex1_sources.py

It writes only inside this folder. It uses no network.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import csv, hashlib, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(HERE, "data")

# ---------------------------------------------------------------- source files (paths relative to the repository root)
OM = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out"
VP = "closure_2026_12_03/GAIA_DR4_VERDICT_PAGE_2026-12-03.md"
ARA3 = "closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md"
ARA5 = "closure_2026_12_03/ARA5_dr4_shape_test/RESULT.md"
ARA5C = "closure_2026_12_03/ARA5_dr4_shape_test/FROZEN_CRITERIA.md"
SEAL = "cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md"
C6 = "covariant_push_2026_10_22/C6_literal_cassini/README.md"
NZ1 = "closure_2026_12_03/DR4NZ1_noise_inflation/RESULT.md"
HC1 = "closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/RESULT.md"
SX1 = "closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/RESULT.md"
FA2 = "closure_2026_12_04/DR4FA2_near_far_difference_replication/RESULT.md"
TD2 = "closure_2026_12_04/DR4TD2_matched_distance_profile/RESULT.md"
PG1 = "closure_2026_12_04/DR4PG1_most_precise_gamma/RESULT.md"
PG2 = "closure_2026_12_04/DR4PG2_per_pair_companion_likelihood/RESULT.md"
WBDR = "closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1_record.json"
WBDT = "closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1_wide_binary_distance_2026.tex"
WBDZ = "closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1.zenodo.json"
FIRZ = "closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1.zenodo.json"
XAZ = "closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1.zenodo.json"
AM10 = "prep_2026/gaia_dr4_prep/AMENDMENT10_HASH.txt"
PG1C = "closure_2026_12_04/DR4PG1_most_precise_gamma/FROZEN_CRITERIA.md"
ARA5O = "closure_2026_12_03/ARA5_dr4_shape_test/ara5.out"
SEALR = "cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/README.md"
CS1 = "closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md"
TR1 = "closure_2026_12_03/DR4TR1_hidden_triples_forward_model/RESULT.md"
TD1 = "closure_2026_12_04/DR4TD1_distance_trend_and_companion_model/RESULT.md"

# ---------------------------------------------------------------- facts: (key, path, text that identifies the line, exact value text on that line)
# The value text must occur on the identified line; its numbers are parsed from it. "show" lists the forms the
# explainer may print (the audit accepts only these).
FACTS = [
    # theory: the two footings, the registered band, the screened prediction
    ("a0.canonical", ARA5, "## Table, canonical footing", "9.36e-11"),
    ("a0.alt", ARA5, "## Table, alt footing", "1.13e-10"),
    ("band.canonical", AM10, "superseded by a COMPUTED BAND", "canonical 1.1614-1.1814"),
    ("band.alt", AM10, "superseded by a COMPUTED BAND", "alt 1.1917-1.2267"),
    ("band.floors", OM, "frozen rows: Newton 1.000", "law-first anchor = Arm A floor (canonical 1.1614, alt 1.1917)"),
    ("gamma.def", PG1C, "(i) gamma exactly as the registered pipeline defines it", "the asymptotic velocity boost g_inf of the declared shape"),
    ("ara5.declared", ARA5, "What passes the shape:", "the pipeline's declared shape at 1.137 or 1.09 (r_b 0.02-0.13)"),
    ("rho.def", WBDT, "\\textbf{Framework}", "The record sets galaxies' acceleration scale from the dark-energy density"),
    ("footing.def", WBDT, "\\paragraph{Terms.}", "two calibrations of the record's acceleration scale $a_0$"),
    ("tp6.def", WBDT, "\\textbf{Framework}", "rising to $g_\\infty = 1.0725$ (canonical) / $1.0900$ (alt)"),
    ("bl.def", WBDT, "\\textbf{Framework}", "BL, the bare law: the law without screening, per footing"),
    ("seal.pull", SEALR, "relative anomalous acceleration is", "relative anomalous acceleration is G M_tot F(r/L★)/L★²"),
    ("seal.L2", SEAL, "Larger L★ lowers it as", "Larger L★ lowers it as L★⁻²"),
    ("v3s.30kau.canonical", SEAL, "| γ_r − 1, canonical |", "1.985e-05 | 4.450e-05"),
    ("v3s.30kau.alt", SEAL, "| γ_r − 1, alt |", "1.789e-05 | 4.013e-05"),
    ("dr4.canonical.excl", OM, "[canonical] D2 rows", "law-first excluded if gamma-hat <= 0.9727; screened excluded if >= 1.1887"),
    ("dr4.alt.excl", OM, "[alt] D2 rows", "law-first excluded if gamma-hat <= 1.0201; screened excluded if >= 1.1716"),
    ("dr4.alt.robust", OM, "[alt] robustness (A3.2)", "(e) SCREENED_EXCLUDED"),
    ("cs1.n", CS1, "**Registered primary word (R sample", "13,111 new pairs): UNDECIDED on both footings"),
    ("cs1.canonical", CS1, "| canonical | 1.0525 |", "| canonical | 1.0525 | 0.0300 | 0.0200 / 0.0200 | 0.0365 |"),
    ("cs1.alt", CS1, "| alt | 1.0450 |", "| alt | 1.0450 | 0.0287 |"),
    ("cs1.zN.canonical", CS1, "| canonical | 1.0525 |", "| +2.00 | -1.66 |"),
    ("cs1.zN.alt", CS1, "| alt | 1.0450 |", "| +1.63 / +1.77 | -2.11 / -2.29 |"),
    ("cs1.z", CS1, "That is about 2 sigma above the shell's own Newton reference", "about 2 sigma above the shell's own Newton reference and about 1.7 to 2.3 sigma below"),
    ("cs1.neither", CS1, "Neither \"replicated\"", "Neither \"replicated\" nor \"not replicated\" is reached"),
    ("kappa.fitted", OM, "DR4 OUTCOME MAP", "kappa = 1/2 FITTED"),
    ("standing.line", VP, "kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical / alt).", "kappa = 1/2 and 5.41 FITTED"),
    ("v3s.L.floor", SEAL, "V3S-REST", "L★ floor 21.682 / 22.849 pc"),
    ("v3s.20kau.canonical", SEAL, "| γ_r − 1, canonical |", "1.119e-05 | 1.985e-05"),
    ("v3s.20kau.alt", SEAL, "| γ_r − 1, alt |", "1.008e-05 | 1.789e-05"),
    ("v3s.move", SEAL, "V3S-MOVE", "γ_r ≡ 1, Newton exactly"),
    ("c6.20kau", C6, "Wide binary (1.5 M☉, 20 kAU)", "γ_v − 1 = 8.1e-6 (24 pc)"),
    # the registered DR4 reading
    ("dr4.canonical.gamma", OM, "[canonical] gamma-hat", "gamma-hat 1.1375"),
    ("dr4.canonical.sigma_fit", OM, "[canonical] gamma-hat", "sigma_fit 0.0475"),
    ("dr4.canonical.sigma_b", OM, "[canonical] gamma-hat", "sigma_b 0.0629"),
    ("dr4.canonical.z_newton", OM, "[canonical] D2 rows", "(g-1)/sigma +2.19"),
    ("dr4.canonical.z_band", OM, "[canonical] D2 rows", "(anchor-g)/sigma +0.38"),
    ("dr4.canonical.label", OM, "[canonical] LABEL", "LABEL: UNDECIDED"),
    ("dr4.alt.gamma", OM, "[alt] gamma-hat", "gamma-hat 1.1575"),
    ("dr4.alt.sigma_fit", OM, "[alt] gamma-hat", "sigma_fit 0.0487"),
    ("dr4.alt.sigma_b", OM, "[alt] gamma-hat", "sigma_b 0.0572"),
    ("dr4.alt.z_newton", OM, "[alt] D2 rows", "(g-1)/sigma +2.75"),
    ("dr4.alt.z_band", OM, "[alt] D2 rows", "(anchor-g)/sigma +0.60"),
    ("dr4.alt.label", OM, "[alt] LABEL", "LABEL: UNDECIDED"),
    ("dr4.npairs", PG1, "The registered fit, on", "7,416"),
    ("dr4.results_doi", VP, "| Wide binaries, 250 pc (gate G15) |", "10.5281/zenodo.24763220"),
    ("dr4.sample", VP, "| Wide binaries, 250 pc (gate G15) |", "Wide binaries, 250 pc"),
    ("dr4.three_sigma", OM, "frozen rows: Newton 1.000", "3 sigma"),
    ("seal.20kau", SEAL, "| s (kAU) |", "| 15 | 20 | 30 |"),
    # post hoc: shape in separation (ARA5) and the seven bins (NZ1)
    ("window.bins", ARA5C, "Measured r_b (Amendment 14(c)", "bins [2,3,5,7,10,15,20,30] kAU"),
    ("ara5.const", ARA5, "| M0 Newton | 0.9937 (0.016) |", "1.044, 5.1 (0.53)"),
    ("ara5.armA.rise", ARA5, "The single-number fit", "r_b rising to 0.15-0.26 beyond 7 kAU"),
    ("ara5.measured.flat", ARA5, "The single-number fit", "measured bins stay at 0.05-0.10"),
    ("ara5.m1.canonical", ARA5O, "1.1656(0.0160)", "+0.043 +0.089 +0.135 +0.151 +0.157 +0.155 +0.157"),
    ("ara5.m1.alt", ARA5O, "1.2044(0.0183)", "+0.054 +0.109 +0.166 +0.186 +0.195 +0.193 +0.194"),
    ("sx1.ecc", SX1, "Flat vs thermal moves every bin", "Flat vs thermal moves every bin by about 0.12"),
    ("nz1.bin.0", NZ1, "| 2-3 | 2286 |", "| 2-3 | 2286 | +0.0310 +- 0.0164 | +0.0012 | +0.0023 +- 0.0019 |"),
    ("nz1.bin.1", NZ1, "| 3-5 | 2215 |", "| 3-5 | 2215 | +0.0291 +- 0.0155 | +0.0011 | +0.0028 +- 0.0017 |"),
    ("nz1.bin.2", NZ1, "| 5-7 | 1052 |", "| 5-7 | 1052 | +0.0810 +- 0.0254 | +0.0078 | +0.0089 +- 0.0026 |"),
    ("nz1.bin.3", NZ1, "| 7-10 | 846 |", "| 7-10 | 846 | +0.0627 +- 0.0280 | -0.0031 | +0.0014 +- 0.0026 |"),
    ("nz1.bin.4", NZ1, "| 10-15 | 619 |", "| 10-15 | 619 | +0.0726 +- 0.0401 | -0.0130 | -0.0081 +- 0.0036 |"),
    ("nz1.bin.5", NZ1, "| 15-20 | 262 |", "| 15-20 | 262 | +0.0494 +- 0.0643 | -0.0055 | +0.0011 +- 0.0059 |"),
    ("nz1.bin.6", NZ1, "| 20-30 | 136 |", "| 20-30 | 136 | +0.1035 +- 0.0839 | -0.0031 | -0.0017 +- 0.0063 |"),
    ("nz1.noise_share", NZ1, "The stated Gaia DR4 errors", "about 5 % of the excess"),
    ("nz1.mass.low", NZ1, "| mass low (< 1.2535 Msun) |", "+0.0769 +- 0.0138"),
    ("nz1.mass.high", NZ1, "| mass high | 3708 |", "+0.0140 +- 0.0124"),
    # post hoc: hidden-companion diagnostics (HC1), below 2 kAU (SX1), distance (FA2, TD2)
    ("hc1.word", HC1, "**MIXED.**", "MIXED"),
    ("hc1.ruwe.top", HC1, "| H2 RUWE_max tercile", "+0.110 +- 0.018"),
    ("hc1.ruwe.bottom", HC1, "| H2 RUWE_max tercile", "+0.010 +- 0.015"),
    ("hc1.ruwe.z", HC1, "| H2 RUWE_max tercile", "(+4.24)"),
    ("hc1.mass.low", HC1, "| mass halves (NZ1) |", "+0.073 +- 0.014"),
    ("hc1.mass.high", HC1, "| mass halves (NZ1) |", "+0.013 +- 0.012"),
    ("hc1.mass.z", HC1, "| mass halves (NZ1) |", "(+3.21)"),
    ("hc1.h5", HC1, "| H5 distance (median split) |", "+0.010 +- 0.020 (+0.52)"),
    ("hc1.h7", HC1, "| H7 cell-matched mass (seed 7) |", "+0.055 +- 0.026 (+2.10)"),
    ("hc1.rvpower", HC1, "so it sees only companions that induce", "so it sees only companions that induce more than about 12 km/s"),
    ("asx1", VP, "**Star properties:**", "an ARTEFACT FINGERPRINT at 4.7-11.2 sigma"),
    ("asx1.bright", VP, "The brightest third sits near Newton", "The brightest third sits near Newton, about +0.01 +- 0.009"),
    ("tr1.word", TR1, "**NO WORD (twin failed), both footings.**", "NO WORD (twin failed), both footings"),
    ("tr1.three", TR1, "**NO WORD (twin failed), both footings.**", "Three twins failed as frozen"),
    ("tr1.resid", TR1, "while the data show the reverse", "the 250 pc gamma-hat sits 2.1 / 2.3"),
    ("tr1.resid2", TR1, "sigma above the central population, and the shell", "sigma above the central population"),
    ("tr1.size", TR1, "+0.091 in the combined 2-30 kAU pool", "+0.091 in the combined 2-30 kAU pool, where the data read +0.086 +- 0.006"),
    ("tr1.flat", TR1, "It also makes the excess nearly flat with separation", "It also makes the excess nearly flat with separation"),
    ("tr1.close2", TR1, "(+0.069 against +0.046 +- 0.005)", "(+0.069 against +0.046 +- 0.005) and therefore too small a rise (+0.014 against +0.032 +- 0.008, 2.3 sigma)"),
    ("tr1.ruwe", TR1, "the shell's high-RUWE wide pairs", "the shell's high-RUWE wide pairs (+0.14 against +0.23, 5.7 sigma)"),
    ("tr1.shell", TR1, "while the data show the reverse", "(+0.107 against +0.034), while the data show the reverse (+0.066 against +0.131)"),
    ("td1.word", TD1, "| **Q1** central population (headline) |", "NO WORD (the second path failed, D-TD1-02)"),
    ("td1.range", TD1, "| Q1 HI corner / LO corner |", "f = 63 +- 12 % / 34 +- 7 %"),
    ("nz1.faint", NZ1, "is largest in the faint half", "that half's gamma-hat is not the larger one"),
    ("sx1.close", SX1, "+ perspective: **+0.0377", "+0.0377 +- 0.0063 (6.0 sigma)"),
    ("sx1.wide", SX1, "+ perspective: **+0.0377", "+0.0545 +- 0.0090"),
    ("sx1.range", SX1, "Pooled 0.3-2 kAU excess", "0.3-2 kAU"),
    ("td2.range", TD2, "| **Q1** matched wide profile", "RISES** over 100-500 pc"),
    ("wbd1.nearfar", WBDZ, '"description":', "larger in the 250-500 pc sample than in the &lt;250 pc sample by +0.0741 +- 0.0131"),
    ("wbd1.comp_share", WBDZ, '"description":', "makes 44 +- 8 % of the near-far difference"),
    ("hc1.rv", HC1, "Low-minus-high excess -0.011", "the large RV differences sit in the HIGH-mass half"),
    ("pg1.five", PG1, "That bias is five times", "That bias is five times the statistical error"),
    ("fa2.duv", FA2, "| **Q1** reproduced", "+0.0741 +- 0.0131"),
    ("td2.slope", TD2, "| **Q1** matched wide profile", "+0.0254 +- 0.0086 per 100 pc"),
    # post hoc: precision against bias (PG1) and the per-pair companion model on mock skies (PG2)
    ("pg1.bound", PG1, "more precisely than", "+-0.0083 (canonical) / +-0.0084 (alt)"),
    ("pg1.npairs", PG1, "measure gamma on the", "49,612"),
    ("pg1.comp_A", PG1, "reads A_TP6 = +0.57", "A_TP6 = +0.57"),
    ("pg1.tp6_scale", PG1, "| canonical | gamma (declared shape;", "= 1 + 0.0725 A_TP6"),
    ("pg1.word", PG1, "| canonical | gamma (declared shape;", "**NO WORD**"),
    ("pg2.old", PG2, "| twin b, DR4PG1's L2 on the same skies", "+3.17, 88 % | +3.12, 87 % | +3.57, 95 % | +3.58, 93 %"),
    ("pg2.new", PG2, "| **K5** central companions C", "-0.30 / 0.617 PASS | -0.28 / 0.567 PASS | -0.19 / 0.667 PASS | -0.20 / 0.667 PASS"),
    ("pg2.planted.tp6", PG2, "- TP6: 0.943", "0.943 (canonical) and 0.925 (alt)"),
    ("pg2.planted.bl", PG2, "- BL: 0.842", "0.842 and 0.802"),
    ("pg2.template", PG2, "**What fails is the template", "What fails is the template, not the companions."),
    ("pg2.moved", PG2, "So the accuracy problem has moved.", "Companions are handled to within half an error on every population"),
    ("pg2.tc", PG2, "the TC skies read", "the TC skies read 0.75 / 0.78"),
    ("pg2.tc2", PG2, "(TP6) and 0.70 / 0.68 (BL) where the truth is 1", "(TP6) and 0.70 / 0.68 (BL) where the truth is 1"),
    ("pg2.untested", PG2, "**The companion model on real data is untested.**", "The companion model on real data is untested."),
    ("pg2.word", PG2, "| canonical | gamma (TP6, declared shape) |", "**NO WORD**"),
    # published notes
    ("doi.wbd1", WBDR, '"doi":', "10.5281/zenodo.24848142"),
    ("doi.first1", VP, "**First-measurements note:**", "10.5281/zenodo.24808043"),
    ("doi.xa1", VP, "**Synthesis note:**", "10.5281/zenodo.24798824"),
    ("title.wbd1", WBDZ, '"title":', "Gaia DR4 Wide Binaries: at Matched Acceleration"),
    ("title.first1", FIRZ, '"title":', "Gaia DR4: first measurements, registered and post hoc"),
    ("title.xa1", XAZ, '"title":', "What Carries the Gaia DR4 Wide-Binary Excess?"),
    # author block, licence, Gaia acknowledgement as WBD1 prints them
    ("wbd1.author", WBDT, "\\author{", "Carl P.\\ Zimmerman\\\\ \\small Briar Creek Tech"),
    ("wbd1.licence", WBDZ, '"license":', "cc-by-4.0"),
    ("wbd1.ack1", WBDT, "This work has made use of data", "This work has made use of data from the European Space Agency (ESA) mission"),
]
ACK_LINES = 6   # the Gaia acknowledgement in WBD1's .tex: the line found by wbd1.ack1 and the next five

NUM = re.compile(r"[-+]?\d[\d,]*\.?\d*(?:e[-+]?\d+)?")


def git(*a):
    return subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True)


def blob(commit, path):
    r = subprocess.run(["git", "-C", ROOT, "show", f"{commit}:{path}"], capture_output=True)
    return r.stdout if r.returncode == 0 else None


def main():
    origin = git("rev-parse", "origin/main").stdout.strip()
    head = git("rev-parse", "HEAD").stdout.strip()
    if not origin or not head:
        sys.exit("needs the repository (git rev-parse failed)")
    files, pins = {}, {}
    for path in sorted({f[1] for f in FACTS}):
        disk = open(os.path.join(ROOT, path), "rb").read()
        for name, c in (("origin/main", origin), ("HEAD", head)):
            b = blob(c, path)
            if b is not None:
                if b != disk:
                    sys.exit(f"SOURCES: FAILED ({path}: blob at {name} differs from the disk bytes)")
                files[path] = b.decode("utf-8").splitlines(); pins[path] = {"commit": c[:10], "ref": name,
                    "sha256": hashlib.sha256(b).hexdigest()}
                break
        else:
            sys.exit(f"SOURCES: FAILED ({path} is not committed)")
    out = {}
    for key, path, line_id, value_text in FACTS:
        hits = [i for i, ln in enumerate(files[path]) if line_id in ln]
        if not hits:
            sys.exit(f"SOURCES: FAILED ({key}: no line holding {line_id!r} in {path})")
        i = hits[0]
        if value_text not in files[path][i]:
            sys.exit(f"SOURCES: FAILED ({key}: {value_text!r} not on {path}:{i + 1})")
        nums = [float(x.replace(",", "")) for x in NUM.findall(value_text) if re.search(r"\d", x)]
        out[key] = {"text": value_text, "numbers": nums, "source": f"{path}:{i + 1}",
                    "commit": pins[path]["commit"], "ref": pins[path]["ref"]}
    # the Gaia acknowledgement, verbatim (six lines of WBD1's .tex)
    i0 = int(out["wbd1.ack1"]["source"].rsplit(":", 1)[1]) - 1
    out["wbd1.ack"] = {"text": "\n".join(files[WBDT][i0:i0 + ACK_LINES]), "numbers": [],
                       "source": f"{WBDT}:{i0 + 1}-{i0 + ACK_LINES}", "commit": pins[WBDT]["commit"], "ref": pins[WBDT]["ref"]}

    # ---------------------------------------------------------------- derived numbers (stated arithmetic, printed as derived)
    der = {}
    c = out["ara5.const"]["numbers"][0]
    der["ara5.const_minus_1"] = {"value": round(c - 1, 3), "how": "1.044 - 1 (ARA5's constant factor minus one)"}
    A, s = out["pg1.comp_A"]["numbers"][-1], out["pg1.tp6_scale"]["numbers"][1]
    der["pg1.comp_bias_gamma"] = {"value": round(A * s, 3), "how": "A_TP6 +0.57 x 0.0725 (DR4PG1's canonical conversion to gamma)"}
    lo, hi = out["pg2.planted.bl"]["numbers"][1], out["pg2.planted.tp6"]["numbers"][0]
    der["pg2.low_pct_range"] = {"value": [round(100 * (1 - hi)), round(100 * (1 - lo))],
                                "how": "100 x (1 - read/truth) for the four planted-boost readings 0.943, 0.925, 0.842, 0.802"}
    import math
    for f in ("canonical", "alt"):
        p20, p30 = out[f"v3s.30kau.{f}"]["numbers"]
        der[f"seal.speed20.{f}"] = {"value": float(f"{math.sqrt(1 + p20) - 1:.2g}"), "how": f"sqrt(1 + pull ratio {p20:g}) - 1 at 20 kAU ({f}), 2 significant figures"}
        der[f"seal.speed30.{f}"] = {"value": float(f"{math.sqrt(1 + p30) - 1:.4g}"), "how": f"sqrt(1 + pull ratio {p30:g}) - 1 at 30 kAU ({f}), 4 significant figures"}
        der[f"seal.bound30.{f}"] = {"value": math.ceil((math.sqrt(1 + p30) - 1) * 1e6) / 1e6,
                                    "how": f"sqrt(1 + {p30:g}) - 1 rounded UP to the next 0.000001 ({f}): a true upper bound"}
    der["dr4.alt.to_screened_line"] = {"value": round((out["dr4.alt.excl"]["numbers"][-1] - out["dr4.alt.gamma"]["numbers"][0]) / out["dr4.alt.sigma_b"]["numbers"][0], 2),
                                       "how": "(1.1716 - 1.1575) / 0.0572: alt reading below the screened-exclusion line, in sigma"}
    tcv = [x for x in out["pg2.tc"]["numbers"] + out["pg2.tc2"]["numbers"] if 0.5 < x < 1]
    der["pg2.tc_low_pct_range"] = {"value": [round(100 * (1 - max(tcv))), round(100 * (1 - min(tcv)))],
                                   "how": "100 x (1 - read/truth) for the TC skies 0.75, 0.78, 0.70, 0.68"}
    for f in ("canonical", "alt"):
        g, sb = out[f"dr4.{f}.gamma"]["numbers"][0], out[f"dr4.{f}.sigma_b"]["numbers"][0]
        der[f"dr4.{f}.excess"] = {"value": round(g - 1, 4), "how": f"gamma-hat - 1 ({f})"}

    # ---------------------------------------------------------------- the forms the explainer may print
    show = {}
    def add(key, *forms): show.setdefault(key, []).extend(forms)
    for k, v in out.items():
        for x in NUM.findall(v["text"]):
            if re.search(r"\d", x): add(k, x)
            if x.startswith("-") and re.search(r"\d", x): add(k, x[1:])   # the second end of a range "a-b" (sign not printed)
    add("v3s.L.floor", "21.7", "22.8")
    add("c6.20kau", "0.0000081")
    add("v3s.20kau.canonical", "0.00001985", "1.00002")
    add("v3s.20kau.alt", "0.00001789")
    add("v3s.30kau.canonical", "30,000"); add("cs1.n", "13,111")
    add("cs1.zN.alt", "1.6"); add("cs1.zN.canonical", "2.0")
    add("ara5.const", "1.044"); add("a0.canonical", "9.36"); add("a0.alt", "1.13")
    add("seal.20kau", "20,000"); add("window.bins", "2,000", "30,000", "3,000", "5,000", "7,000", "10,000", "15,000", "20,000")
    add("ara5.armA.rise", "7,000"); add("sx1.range", "300", "2,000"); add("dr4.three_sigma", "three")
    for i in range(7):
        n = out[f"nz1.bin.{i}"]["numbers"]
        add(f"nz1.bin.{i}", f"{n[0]:g}")
    for k, d in der.items():
        v = d["value"]
        if isinstance(v, list): add(k, *[str(x) for x in v])
        else: add(k, f"{v}", f"+{v}", f"{v:.3f}" if abs(v) < 1 else f"{v}", f"{v:.10f}".rstrip("0"))
    add("dr4.canonical.excess", "0.1375", "+0.1375"); add("dr4.alt.excess", "0.1575", "+0.1575")

    wz = json.loads("\n".join(files[WBDZ]))["metadata"]
    wbd1_meta = {k: wz[k] for k in ("upload_type", "publication_type", "creators", "license")}
    wbd1_meta["relation"] = sorted({r["relation"] for r in wz["related_identifiers"]})
    wbd1_meta["resource_type"] = sorted({r["resource_type"] for r in wz["related_identifiers"]})
    wbd1_meta["source"] = f"{WBDZ} @ {pins[WBDZ]['commit']}"
    os.makedirs(DATA, exist_ok=True)
    json.dump({"wbd1_meta": wbd1_meta, "pins": pins, "origin_main": origin[:10], "head": head[:10], "facts": out, "derived": der, "show": show},
              open(os.path.join(DATA, "facts.json"), "w"), indent=1, ensure_ascii=False)

    # ---------------------------------------------------------------- chart tables
    N = lambda k, j=0: out[k]["numbers"][j]
    def W(name, header, rows):
        with open(os.path.join(DATA, name), "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(header); w.writerows(rows)
    W("c1_headline.csv", ["footing", "a0_m_s2", "band_lo", "band_hi", "gamma_hat", "sigma_fit", "sigma_b", "label", "source"],
      [[f, N(f"a0.{f}"), N(f"band.{f}"), abs(N(f"band.{f}", 1)), N(f"dr4.{f}.gamma", 0), N(f"dr4.{f}.sigma_fit"),
        N(f"dr4.{f}.sigma_b"), "UNDECIDED", out[f"dr4.{f}.gamma"]["source"]] for f in ("canonical", "alt")])
    W("c2_splits.csv", ["split", "group", "excess_rb", "err", "source"],
      [["mass", "lower-mass half", N("hc1.mass.low"), N("hc1.mass.low", 1), out["hc1.mass.low"]["source"]],
       ["mass", "higher-mass half", N("hc1.mass.high"), N("hc1.mass.high", 1), out["hc1.mass.high"]["source"]],
       ["ruwe", "least clean third (top RUWE)", N("hc1.ruwe.top"), N("hc1.ruwe.top", 1), out["hc1.ruwe.top"]["source"]],
       ["ruwe", "cleanest third (bottom RUWE)", N("hc1.ruwe.bottom"), N("hc1.ruwe.bottom", 1), out["hc1.ruwe.bottom"]["source"]]])
    edges = [(2, 3), (3, 5), (5, 7), (7, 10), (10, 15), (15, 20), (20, 30)]
    rows = []
    for i, (a, b) in enumerate(edges):
        n = out[f"nz1.bin.{i}"]["numbers"]  # 2-3 parses as [2, -3]; take the tail
        meas, err, _nl, nn, nne = n[-5:]
        rows.append([a, b, int(n[-6]), meas, err, nn, nne, out["ara5.m1.canonical"]["numbers"][i], out["ara5.m1.alt"]["numbers"][i],
                     out[f"nz1.bin.{i}"]["source"], out["ara5.m1.canonical"]["source"], out["ara5.m1.alt"]["source"]])
    W("c5_bins.csv", ["s_lo_kau", "s_hi_kau", "n_pairs", "measured_rb", "err", "newton_noise_rb", "newton_noise_err",
                      "registered_law_rb_canonical", "registered_law_rb_alt", "source", "source_law_canonical", "source_law_alt"], rows)
    W("c5_constant.csv", ["c", "c_minus_1", "chi2", "p", "source"],
      [[N("ara5.const"), der["ara5.const_minus_1"]["value"], N("ara5.const", 1), N("ara5.const", 2), out["ara5.const"]["source"]]])
    old, new = out["pg2.old"]["numbers"], out["pg2.new"]["numbers"]
    tp, bl = out["pg2.planted.tp6"]["numbers"], out["pg2.planted.bl"]["numbers"]
    tmpl = [("slight boost", "canonical"), ("slight boost", "alt"), ("bare law", "canonical"), ("bare law", "alt")]
    W("c4_mock_skies.csv", ["shape", "footing", "old_L2_sigma", "new_LC_sigma", "planted_read_over_truth", "source_old", "source_new", "source_planted"],
      [[sh, ft, old[2 * j], new[2 * j], (tp + bl)[j], out["pg2.old"]["source"], out["pg2.new"]["source"],
        out["pg2.planted.tp6" if j < 2 else "pg2.planted.bl"]["source"]] for j, (sh, ft) in enumerate(tmpl)])
    pb = out["pg1.bound"]["numbers"]
    W("c4_precision.csv", ["quantity", "canonical", "alt", "source"],
      [["information bound on gamma (49,612 pairs)", abs(pb[0]), abs(pb[1]), out["pg1.bound"]["source"]],
       ["registered sigma_fit (7,416 pairs)", N("dr4.canonical.sigma_fit"), N("dr4.alt.sigma_fit"), out["dr4.canonical.sigma_fit"]["source"]],
       ["companion bias of the earlier estimator (canonical; derived)", der["pg1.comp_bias_gamma"]["value"], "", out["pg1.comp_A"]["source"]]])
    print(f"SOURCES: OK  {len(out)} facts from {len(pins)} files; origin/main {origin[:10]}, HEAD {head[:10]}")
    for p, v in sorted(pins.items()):
        print(f"  {v['ref']:11s} {v['commit']}  {p}")


if __name__ == "__main__":
    main()
