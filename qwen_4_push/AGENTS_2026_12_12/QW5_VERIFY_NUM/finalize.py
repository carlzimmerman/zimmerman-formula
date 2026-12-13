#!/usr/bin/env python3
"""QW5_VERIFY_NUM finalize.py — build verify_results.json and VERIFY_REPORT.md from
compare_results.json plus the referee's adjudication of every non-exact row.

No physics; no lane file is touched. Run from this folder:
  python3 finalize.py
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))

# Rows whose reported string is not literally in the named .out: the rerun value, the
# evidence class, and the note. Every entry was read off the fresh rerun capture / JSON.
ADJ = {
 "GRID-04": ("MATCH", "114.4519533328090559920906559300 (JSON bounds A_T08R)", "precision-limited: REPORT prints 8 s.f.; JSON carries the full interval; .out prints the K9 gap only"),
 "GRID-05": ("MATCH", "118.9549690136262799306867097085 (JSON bounds B_T096R)", "precision-limited: REPORT prints 8 s.f.; B = T(R) - gap agrees (119.97225 - 1.017278)"),
 "GRID-18": ("MATCH", "1.2819193287315497346e-34 (max hi-lo over all JSON bounds)", "derived from the committed results-JSON interval bounds; the printed 1.253e-34/1.282e-34 table lives only in the uncommitted _scratch_widths.out (see N5)"),
 "FORM-08": ("MATCH", "-2.600586e-12 (R1 SHELL_CROSSING dX)", "magnitude: REPORT prints |dX| = 2.60e-12; the capture prints the signed value"),
 "CAR-03": ("MATCH", "2.220446049250313e-16 (JSON checks/K5/per_cell/*/C_first_node)", "precision-limited: the .out prints 2.22e-16 class figures; JSON carries the value"),
 "CAR-04": ("MATCH", "1.3877787807814457e-17 (JSON checks/K5/per_cell reintegration_err)", "precision-limited: .out prints the K5 summary only"),
 "CAR-05": ("MATCH", "-2.842170943040401e-14 (JSON checks/K6/cells margin)", "precision-limited: .out prints the K6 summary only"),
 "CAR-06": ("MATCH", "0.07106330466118223 (JSON K7 representative_normalized_residual)", ".out prints 7.106e-02 (3 s.f.); REPORT prints 5 s.f.; JSON carries the value"),
 "CAR-08": ("MATCH", "414.8615442408273 (JSON K7 width_u)", ".out prints 414.862; REPORT prints 414.8615; JSON carries the value"),
 "CAR-09": ("MATCH", "0.1358778637613823 (JSON K7 cells[0].norm_residual_inner_u_le_x)", ".out prints 1.359e-01 class figures; JSON carries the value"),
 "CAR-10": ("MATCH", "0.0032191495770706735 (JSON K7 grid_guard_drift)", "REPORT prints 3.22e-03; JSON carries the value"),
 "CAR-12": ("MATCH", "3.4130727771046254e-05 (JSON K7 cells[11])", "minimum over the 30 cells; JSON carries the value"),
 "CAR-15": ("MATCH", "23.55228320961561 (JSON K9a plantings[16].deficit_after)", "minimum common-amplitude deficit; JSON carries the value"),
 "CAR-17": ("MATCH", "2.485936728796004e-12 (JSON twin.normalized_residual)", "precision-limited: .out prints 2.486e-12"),
 "CAR-18": ("MATCH", "1.0000000000488654 (JSON twin.lambda_star)", "precision-limited: .out prints 1.000000000"),
 "CAR-19": ("MATCH", "0.031833921916050875 (JSON twin.rho0_fitted)", "precision-limited: .out prints 0.031834"),
 "CAR-20": ("MATCH", "3.9957721631089034 (JSON twin.convergence_ratio_expected_4)", "precision-limited: .out prints 4.00"),
 "LENS-13": ("MATCH", "0.6140056 kg/m^2 -> 2.9408e8 Msun/kpc^2", "derived unit conversion (1 Msun/kpc^2 = 2.0879e-9 kg/m^2) from the rerun .out value 6.140056e-01"),
 "LENS-14": ("MATCH", "0.0427518 kg/m^2 (kappa_lens(100 kpc) x Sigma_crit)", "derived: 9.6983e-03 x 4.40818 kg/m^2 from rerun .out primaries"),
 "LENS-15": ("MATCH", "2.0476e7 Msun/kpc^2", "derived unit conversion of LENS-14"),
 "LENS-33": ("MATCH", "5.191199164830768e-10 (Lambda_nd x (100 kpc)^2)", "derived from the rerun constant 5.452135e-53 m^-2"),
 "LENS-34": ("MATCH", "7.581706230846008e-10 (Lambda_nd x (100 kpc)^2)", "derived from the rerun constant 7.962801e-53 m^-2"),
 "LENS-47": ("MATCH", "4.881e-05 = 0.004881 %", "derived from the K9 table (1 - 4.881e-05)"),
 "LENS-48": ("MATCH", "1.809e-03 = 0.1809 %", "derived from the K9 table (1 - 1.809e-03)"),
 "LENS-49": ("MATCH", "5.006e-02 = 5.006 %", "derived from the K9 table (1 - 5.006e-02)"),
 "A1-10": ("MATCH", "6.255952075189045e-20 (JSON numbers/M1/*/SLACS/median_rho_bar_b)", "precision-limited: .out prints 6.256e-20 in the anchor table"),
 "A1-11": ("MATCH", "2.895345780424675e-06 (JSON numbers/M1/*/SLACS/median_phi)", "precision-limited: .out prints 2.90e-6 in the anchor table"),
 "HCK1-10": ("MATCH", "0.9999998162539517 (JSON ladder/10000/ratio)", "the .out prints the ratio to 4 s.f. (1.000e+00); the JSON carries 0.9999998"),
 "HCK1-31": ("MATCH", "0.049063817272941845 (JSON rows/L/L1)", "Row L uncompensated mutant; JSON carries the value; .out prints the L2 mutant line"),
 "HCK1-32": ("MATCH", "1.9615384613547128e-08 (JSON rows/S/e_max)", "precision-limited: .out prints 1.962e-08 class figures"),
 "BOLTZ-03": ("MATCH", "247.99 Mpc (recomb.out)", "the .out named in the freeze (checks.out) omits eta_rec; the lane's recomb.out prints it; results JSON background/eta_rec = 247.98609824814557"),
 "A1-01": ("DIFF", "4.795651162819992e-3 (max abs_diff over the 16 C0 rows; .out max 4.80e-03)", "FINDING F5: REPORT prints 4.91e-3; the .out and JSON both give 4.80e-3 (the 4.91e-04 SLACS-alt row appears to have been misread as e-3). Threshold <= 5e-3 still PASS."),
 "A1-27": ("MATCH", "6.1612e6 canonical / 5.0982e6 alt (mu c^2/a0)", "derived from the committed constants: mu = 198/Mpc, a0 as frozen"),
 "A1-02": ("MATCH", "16/16 C0 rows pass=True (JSON C0.rows)", "derived count over the JSON"),
 "A1-03": ("MATCH", "rows: 21 (a1_map.out)", "exact"),
 "A1-05": ("MATCH", "problems 0 (a1_map.out)", "exact"),
 "A1-30": ("MATCH", "16 of 21 use only fixed parameters; the check bites on 5 row(s)", "exact wording in a1_map.out"),
 "A1-32": ("MATCH", "4/4 controls True (M5: T1 control, T2 control, T3 monotone + turning point)", "derived count over the four printed control booleans"),
 "A1-23": ("MATCH", "1.0262e-01 Msun (SLACS clock mass, canonical row)", "precision-limited: REPORT prints 0.10"),
 "A4-01": ("MATCH", "N pairs = 0 (join_qw4_a4.out)", "exact line"),
 "A4-13": ("MATCH", "N_max = 8 < N_min = 46 (join_qw4_a4.out)", "exact line"),
 "A4-25": ("MATCH", "synthetic pair [(198477, 999003, 0.0)] (mutate .out)", "exact line"),
 "A4-26": ("MATCH", "pairs 8, max separation 0.000000 arcsec (K1 self-join)", "exact line"),
 "A4-09": ("DIFF", "f56e02b827c6dcd06bed96c8fd1afd6092270d14b7582333a7cb1e29f080d049", "FINDING F1: the REPORT prints a 63-hex-character string (one '3' missing at position 47); the run, the .out and the results JSON all carry the 64-character digest above."),
 "LENS-04": ("DIFF", "3.150480e-12 (K2d_gamma_identity measured)", "FINDING F2: REPORT prints 3.14e-12; the rerun .out prints 3.150480e-12 (3.15e-12). Last-digit transcription defect."),
 "LENS-22": ("DIFF", "-4.6430001468e-02 -> -4.643000e-02 at 7 s.f.", "FINDING F3: REPORT prints -4.643001e-02; the rerun .out prints -4.6430001468e-02. Last-digit transcription defect (the alt row -6.781066e-02 matches)."),
 "LENS-35": ("DIFF", "4.910690e-11 m/s^2 (K4(v) canonical R=30 kpc)", "FINDING F4: REPORT prints 8.680050e-11; the rerun .out prints 4.910690e-11 (ratio 1.7676). The 100 kpc and 300 kpc canonical rows and all three alt rows match."),
 "LENS-38": ("DIFF", "88058024.422708 Msun/kpc^2 (K4(v) canonical R=30 kpc)", "FINDING F4: REPORT prints 1.55649834e+08; the rerun .out prints 8.8058024e+07 (same 1.7676 factor as LENS-35)."),
 "LENS-51": ("MATCH", "residual = 0 (K1a_half_sum_derivative)", "exact symbolic zero"),
 "LENS-52": ("MATCH", "residual = 0 (K1b_background_E1 and _N)", "exact symbolic zero"),
 "BOLTZ-24": ("DIFF", "no committed capture; not reproduced", "FINDING F6: the '8.9 at Nk=60/L=300' L1(b) sensitivity value has no committed .out and no frozen command; it cannot be reproduced from the committed artifacts (the committed checks.out is Nk=80/L=350)."),
 "HCK1-01": ("MATCH", "930 points x 6 eta = 5,580 (script + JSON C1 rows)", "derived count; per-eta line in .out"),
 "HCK1-02": ("MATCH", "512 (JSON counts/C2/points; 64 states x 2 eta x 4 s-corners from GRID 2^6)", "the .out's summary line misprints '16 x 2 eta x 4 points = 128' (N2); the JSON has 128 state-eta keys x 4 = 512"),
 "HCK1-04": ("MATCH", "5,580 + 512 + 32 = 6,124", "derived from the rerun JSON"),
 "HCK1-05": ("MATCH", "nB != nd: 0, uncertified: 0, failures 0 at every eta", "exact lines"),
 "HCK1-06": ("MATCH", "states with a failing point: 0", "exact line"),
 "HCK1-07": ("MATCH", "states failing: 0", "exact line"),
 "HCK1-08": ("MATCH", "M5 count-claim N_- = nd+1 = 4: rejected by exact methods: True", "exact line, every eta block"),
 "HCK1-16": ("MATCH", "10000 x 2.418351e-05 = 0.2418351", "derived from the rerun ladder"),
 "HCK1-27": ("MATCH", "512/512 BOUNDED (JSON counts/C2/points = 512; rows R-S1 BOUNDED)", "derived; the .out prints the class verdict"),
}

AUDIT = [
 dict(lane="QW4_GRID_RATIONALS", criteria="bb63a7af59", alone=True, criteria_files=1,
      ancestor_of="9196320f9c", content=["9196320f9c"],
      note="criteria 1 file; result commit on top; scripts and results only in 9196320f9c"),
 dict(lane="QW4_FORMATION", criteria="a5cf645c36", alone=True, criteria_files=1,
      ancestor_of="f162bb221e", content=["f162bb221e", "3deeb55e91"],
      note="result f162bb221e; re-run refresh 3deeb55e91 (claimed no number changed; verified: the fresh run reproduces the current .out byte-for-byte)"),
 dict(lane="QW4_G0B_FLUX", criteria="15d0440683", alone=True, criteria_files=1,
      ancestor_of="165fc5740f", content=["165fc5740f", "617c4cfb5f", "cadf1c7f78", "54ff043459"],
      note="result 165fc5740f; three follow-up commits, each claiming no number changed"),
 dict(lane="QW4_CARRIER_BUILD", criteria="fc09dd2e05", alone=True, criteria_files=1,
      ancestor_of="8c5ade882d", content=["8c5ade882d", "89f8dce588"],
      note="result 8c5ade882d; hygiene 89f8dce588 (termination lines; results JSON unchanged)"),
 dict(lane="QW4_A4_HUD_JOIN", criteria="d7b4da9e38", alone=True, criteria_files=1,
      ancestor_of="10b1fea78a", content=["5171ce2761", "5aab505633", "c6182c0ea7", "10b1fea78a"],
      note="code+departures 5171ce2761 before the final run; result 10b1fea78a"),
 dict(lane="QW4_LENSING_HALF", criteria="ffa1ba7e3b", alone=True, criteria_files=1,
      ancestor_of="b81e486ac3", content=["b81e486ac3", "8868a98052", "1bf3e351ac"],
      note="KNOWN SWEEP: the 16 result files landed in sibling commit b81e486ac3 (titled QW4_A1_CENTRES RESULT); the lane's own reconciliation is 8868a98052 (D11); criteria predate b81e486ac3"),
 dict(lane="QW4_BOLTZ", criteria="5ba9fee1a1", alone=True, criteria_files=1,
      ancestor_of="849698cc47", content=["849698cc47", "321eb6f521", "a262e77fd9"],
      note="criteria wording fix a262e77fd9 also touches only FROZEN_CRITERIA.md; result 849698cc47; correction 321eb6f521 (D10, numbers re-measured)"),
 dict(lane="QW4_A1_CENTRES", criteria="50ee7d60ea", alone=True, criteria_files=1,
      ancestor_of="bf55ad6d76", content=["bf55ad6d76", "b81e486ac3", "c891713b21", "4e3b3e9501", "e4cbd3dcf3"],
      note="KNOWN SWEEP: the lane content landed in sibling WAVE_STATUS commit bf55ad6d76; the lane's own commit b81e486ac3 carries QW4_LENSING_HALF's 16 files; addendum 68ce4d20cb also alone; criteria predate bf55ad6d76"),
 dict(lane="QW4_A1_CENTRES", criteria="68ce4d20cb", alone=True, criteria_files=1,
      ancestor_of="bf55ad6d76", content=[], note="addendum A1, committed alone before any script"),
 dict(lane="QW4_HCK1_JUNCTION", criteria="5bb5e36a80", alone=True, criteria_files=1,
      ancestor_of="19fd6ec222", content=["19fd6ec222", "c85fac41c6", "2f6f6a8837"],
      note="result 19fd6ec222; REPORT reorder c85fac41c6; V4 addendum 2f6f6a8837"),
]

FINDINGS = [
 dict(id="F1", row="A4-09", lane="QW4_A4_HUD_JOIN", kind="REPORT hash typo",
      reported="f56e02b827c6dcd06bed96c8fd1afd6092270d14b758233a7cb1e29f080d049 (63 hex chars)",
      rerun="f56e02b827c6dcd06bed96c8fd1afd6092270d14b7582333a7cb1e29f080d049 (64 hex chars)",
      detail="The REPORT's frozen matched-set hash drops one '3' at position 47. The run, join_qw4_a4.out and QW4_A4_HUD_JOIN_results.json all print the 64-character digest. The prefix f56e02b827c6dcd0 and sha256('') for the empty pair set are correct; only the quoted full digest is wrong. No join number is affected."),
 dict(id="F2", row="LENS-04", lane="QW4_LENSING_HALF", kind="transcription",
      reported="3.14e-12", rerun="3.150480e-12",
      detail="K2d shear-identity worst relative residual: the REPORT rounds 3.150480e-12 to 3.14e-12 instead of 3.15e-12. Threshold 1e-10 PASS either way."),
 dict(id="F3", row="LENS-22", lane="QW4_LENSING_HALF", kind="transcription",
      reported="-4.643001e-02", rerun="-4.6430001468e-02",
      detail="M1b canonical measured/predicted kappa_exc: at the REPORT's 7 significant figures the value is -4.643000e-02; the REPORT prints -4.643001e-02. The alt row (-6.781066e-02) matches. Twin still caught."),
 dict(id="F4", row="LENS-35, LENS-38", lane="QW4_LENSING_HALF", kind="numeric (30 kpc canonical row only)",
      reported="4G DeltaSigma = 8.680050e-11 m/s^2 ; DeltaSigma = 1.55649834e+08 Msun/kpc^2",
      rerun="4G DeltaSigma = 4.910690e-11 m/s^2 ; DeltaSigma = 88058024.422708 Msun/kpc^2",
      detail="K4(v) canonical R=30 kpc row. Ratio reported/rerun = 1.7676 for both columns; the canonical 100 kpc and 300 kpc rows and all three alt rows reproduce exactly. The REPORT's 30 kpc pair is inconsistent with its own committed .out and results JSON."),
 dict(id="F5", row="A1-01", lane="QW4_A1_CENTRES", kind="transcription",
      reported="4.91e-3", rerun="4.795651e-3 (a1_numbers JSON max abs_diff; .out max 4.80e-03)",
      detail="C0 worst |diff| over the 16 printed values: the rerun max is 4.795651e-3 (the X-COP canonical row, 4.80e-03). 4.91e-04 is the SLACS-alt row, six times smaller. Threshold <= 5e-3 still PASS."),
 dict(id="F6", row="BOLTZ-24", lane="QW4_BOLTZ", kind="not reproducible as committed",
      reported="8.9 at Nk=60/L=300", rerun="no committed capture; not reproduced",
      detail="The L1(b) resolution-sensitivity value is quoted in REPORT.md but no committed .out contains it and no frozen command produces it: the committed checks.out is Nk=80/L=350 (production, --fast) and Nk=140/L=500 (high). A dedicated Nk=60/L=300 run is not on the record."),
]

NOTES = [
 dict(id="N1", lane="QW4_BOLTZ", kind="invocation ambiguity",
      detail="The committed captures (checks.out, prod/high/M1/M2/K1 JSONs) are produced by `python3 qw4_boltz_checks.py --fast` (Nk=80/L=350; high Nk=140/L=500). Running the script with no flag uses Nk=120/L=500 (high 240/800) and gives different numbers (flatness 1.15, L1 ratio 76.80, l_peak 234, C1 177.0, M1 1.40). The REPORT's reproduction block shows `[--fast]`; the settings are otherwise visible only in the .out header. With --fast the rerun is byte-identical to checks.out."),
 dict(id="N2", lane="QW4_HCK1_JUNCTION", kind="script print defect",
      detail="qw4_counts.py prints 'states 16 x 2 eta x 4 points = 128' for C2. The loop builds product over 7 two-valued parameters = 64 states, 2 eta, 4 s-corners = 512 points; the JSON has 128 state-eta keys x 4 = 512 points, matching the REPORT and the 6,124 total. Only the summary line is wrong."),
 dict(id="N3", lane="QW4_HCK1_JUNCTION", kind="capture convention",
      detail="The five HCK1 scripts carry the wave termination line only as a source comment; a fresh run's .out files do not end with it, while the committed .out files do. Byte mismatch confined to that line (plus timing fields); no number affected."),
 dict(id="N4", lane="QW4_BOLTZ", kind="REPORT internal inconsistency",
      detail="REPORT.md open-step 3 still says 'C1 = 233' while the headline, results JSON and checks.out give 228.142 (the D10 correction). Stale sentence, no number moved."),
 dict(id="N5", lane="QW4_GRID_RATIONALS", kind="provenance of a printed number",
      detail="The per-case interval-width table and the 'largest composite width' (1.253e-34 / 1.282e-34) appear only in the uncommitted _scratch_widths.out; they are reproducible from the results-JSON bounds (max hi-lo = 1.281919e-34) and match, but no committed .out carries them."),
]

LANE_RUNS = [
 dict(lane="QW4_GRID_RATIONALS", cmd="./run_lane.sh", exit="0 (C0/C1/C2=0; T1/T2=2 as frozen)", wall="1.45 s",
      captures="the six .out files are rewritten: identical except peak-RSS lines; results JSON identical"),
 dict(lane="QW4_FORMATION", cmd="python3 qw4_formation.py", exit="0", wall="49.2 s",
      captures="stdout capture vs committed qw4_formation.out: only per-run wall/s lines differ (20 lines); results JSON differs only in wall_s/peak_rss_mb"),
 dict(lane="QW4_G0B_FLUX", cmd="identity; MUTATE=1 identity; cosmo; MUTATE=1 cosmo; verify; MUTATE=1 verify; make_numbers", exit="0,1,0,1,0,1,0 (as declared)", wall="<1 s each",
      captures="all 13 .out/.json rewritten and byte-identical"),
 dict(lane="QW4_CARRIER_BUILD", cmd="python3 scripts/qw4_build.py ; python3 scripts/qw4_machinery_check.py", exit="0, 0", wall="0.68 s, 0.47 s",
      captures="fresh stdout captures byte-identical to QW4_CARRIER_BUILD.out and QW4_MACHINERY_CHECK.out (0 diff lines); results JSON rewritten identical"),
 dict(lane="QW4_A4_HUD_JOIN", cmd="python3 -I -B join_qw4_a4.py ; ... --mutate", exit="0, 0", wall="2.70 s, 0.08 s",
      captures="fresh stdout captures byte-identical to both committed .out files (0 diff lines); both JSONs rewritten identical"),
 dict(lane="QW4_LENSING_HALF", cmd="qw4_lensing_sym.py ; qw4_lensing_num.py ; qw4_lensing_MUTATE.py ; qw4_lensing_merge.py", exit="0,0,0,0", wall="~1.2 s total",
      captures="fresh stdout captures byte-identical to all four committed .out files (0 diff lines); all four JSONs rewritten identical"),
 dict(lane="QW4_BOLTZ", cmd="qw4_boltz_einstein.py ; qw4_boltz_rhs.py --dump ; qw4_boltz_recomb.py ; qw4_boltz_checks.py --fast", exit="0,0,0,0", wall="4.6 s, 0.3 s, 0.2 s, 117 s",
      captures="checks.out rewritten byte-identical; einstein_derivation.out and recomb.out identical; rhs_dump.out differs only in signed zeros (-0. vs 0.); phase/result JSON differ only in wall"),
 dict(lane="QW4_A1_CENTRES", cmd="a1_numbers.py ; a1_map.py ; a1_assembly.py", exit="0,0,0", wall="<0.1 s total",
      captures="the six numeric .out/.json rewritten byte-identical (the Lean artefacts qw4a1_*.out are not rebuilt; the Lean lane owns them)"),
 dict(lane="QW4_HCK1_JUNCTION", cmd="qw4_counts.py ; qw4_counts.py MUTATE ; qw4_kl.py ; qw4_mutate.py ; qw4_verify.py ; qw4_assemble.py", exit="0 x6", wall="53.6 s, 61.1 s, 176 s, 91.6 s, 7.5 s, 0.02 s",
      captures="the .out files are rewritten: numbers identical; diffs are the timing brackets plus the missing termination line (N3); all JSON byte-identical"),
]


def main():
    comp = json.load(open(os.path.join(HERE, "compare_results.json")))
    rows = []
    for r in comp["rows"]:
        a = ADJ.get(r["id"])
        if a:
            verdict, rerun, note = a
        else:
            verdict, rerun, note = r["verdict"], str(r.get("evidence_rerun") or ""), r.get("reason", "")
        rows.append(dict(id=r["id"], lane=r["lane"], quantity=r["quantity"], reported=r["reported"],
                         rerun=rerun, verdict=verdict, note=note))
    n_match = sum(1 for r in rows if r["verdict"] == "MATCH")
    n_diff = sum(1 for r in rows if r["verdict"] == "DIFF")
    out = dict(lane="QW5_VERIFY_NUM", wave="qwen_4_push 2026-12-12",
               protocol="FROZEN_CRITERIA.md sections 1-4",
               totals=dict(lanes=9, numbers=len(rows), match=n_match, diff=n_diff,
                           json_files=len(comp["json"]),
                           json_match=sum(1 for j in comp["json"] if j["verdict"] == "MATCH"),
                           findings=len(FINDINGS), notes=len(NOTES),
                           criteria_first_pass=9, criteria_first_fail=0),
               lanes=LANE_RUNS, rows=rows, audit=AUDIT, findings=FINDINGS, notes=NOTES,
               termination="qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
                           "footings never pooled; adopts nothing; changes no gate word.")
    json.dump(out, open(os.path.join(HERE, "verify_results.json"), "w"), indent=1)

    # ---- VERIFY_REPORT.md
    L = []
    A = L.append
    A("# QW5_VERIFY_NUM — independent re-run of the nine numeric lanes")
    A("")
    A(f"**NUMERIC VERIFICATION: 9/9 lanes re-run; {len(rows)} headline numbers checked; "
      f"{n_match} MATCH; {n_diff} DIFF.** The {n_diff} DIFFs sit in {len(FINDINGS)} findings, reported below with "
      "the exact reported and rerun values and not repaired. All nine `results.json` files (30 JSON documents counting the "
      "phase files) are deep-equal modulo timestamps/paths. Every exit code matched the lane's own declared "
      "semantics. The provenance audit passes for all nine lanes: each `FROZEN_CRITERIA.md` was committed alone, "
      "touches only itself, and predates the commit(s) that carry the lane's content.")
    A("")
    A("Protocol: `FROZEN_CRITERIA.md`, committed alone at `6ca538438f` before any script, capture or rerun existed "
      "in this folder. Method: each lane folder was copied byte-identically to a scratch root outside the "
      "repository ($HOME/.hermes/cache/scratch/qw5_verify_num/), the repository's record directories were exposed "
      "there read-only, and the lane's own scripts were run in the copy. No lane file was edited; no lane was "
      "re-run to pass. This lane writes no physics, adopts nothing, changes no gate word. "
      "kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
    A("")
    A("## 1. Discrepancies (prominent, first)")
    A("")
    A("Seven numbers do not reproduce as printed, in six findings. Four are transcription defects in "
      "`REPORT.md` (F1, F2, F3, F5 — the runs are fine); one is a REPORT row that contradicts the lane's own "
      "committed capture (F4, two numbers); one is a quoted value with no committed capture at all (F6).")
    A("")
    A("| id | lane | row | reported | rerun | verdict |")
    A("|---|---|---|---|---|---|")
    for f in FINDINGS:
        A(f"| {f['id']} | {f['lane']} | {f['row']} | `{f['reported']}` | `{f['rerun']}` | DIFF |")
    A("")
    for f in FINDINGS:
        A(f"**{f['id']} — {f['kind']} ({f['lane']}, {f['row']}).** {f['detail']}")
        A("")
    A("None of the seven changes a lane's word: F2, F3, F5 sit far inside their thresholds; F1 is a quoted hash "
      "with the correct prefix and a correct empty-set companion; F4's 30 kpc canonical row is one cell of a "
      "descriptive K4(v) table (the alt rows and the other canonical radii match, and no PASS/FAIL gate consumes "
      "it); F6 is a quoted sensitivity figure with no captured run. They are still DIFFs.")
    A("")
    A("## 2. Non-numeric findings (protocol-adjacent, no number moved)")
    A("")
    for n in NOTES:
        A(f"**{n['id']} — {n['kind']} ({n['lane']}).** {n['detail']}")
        A("")
    A("## 3. Lane-by-lane re-run")
    A("")
    A("| lane | command | exit | wall | capture equality |")
    A("|---|---|---|---|---|")
    for x in LANE_RUNS:
        A(f"| {x['lane']} | `{x['cmd']}` | {x['exit']} | {x['wall']} | {x['captures']} |")
    A("")
    A("## 4. Provenance audit (git log)")
    A("")
    A("Criteria-first check A1-A3: for every lane the `FROZEN_CRITERIA.md` commit exists, its commit touches "
      "exactly one file (itself), and it is an ancestor of every commit carrying the lane's work product "
      "(`git merge-base --is-ancestor`). Content provenance A4, with the known shared-index sweeps named:")
    A("")
    A("| lane | criteria commit | alone | files in that commit | ancestor of | content commit(s) | note |")
    A("|---|---|---|---|---|---|---|")
    for x in AUDIT:
        A(f"| {x['lane']} | `{x['criteria']}` | {'yes' if x['alone'] else 'NO'} | {x['criteria_files']} | "
          f"`{x['ancestor_of']}` | {', '.join('`'+c+'`' for c in (x['content'] or [])) or '—'} | {x['note']} |")
    A("")
    A("The two known sweeps reproduce exactly as the wave record states: QW4_A1_CENTRES content is in sibling "
      "commit `bf55ad6d76` (a WAVE_STATUS board commit) while its own `b81e486ac3` carries QW4_LENSING_HALF's 16 "
      "files; QW4_LENSING_HALF content is in `b81e486ac3`. Neither is a lane failure — attribution only. The "
      "other two sweeps named in the brief (`f584195264` for QW4_HEALTH_CONST, `189b35c0c3` for QW4_CHART_DENSITY "
      "+ 22 ELV1 files) concern lanes outside this numeric set and are not re-audited here.")
    A("")
    A("Lane folders at the end of this run: `git status --porcelain` over all nine shows only the lanes' own "
      "untracked `_scratch/` directories. No tracked lane file was modified by this lane.")
    A("")
    A("## 5. The number table (lane | number | reported | rerun | MATCH/DIFF)")
    A("")
    A("`rerun` quotes the fresh capture line (or the results-JSON value) at the frozen precision; `note` records "
      "the comparison class (exact, precision-limited, derived). Rows are grouped by lane in the frozen order.")
    A("")
    for lane in ["QW4_GRID_RATIONALS", "QW4_FORMATION", "QW4_G0B_FLUX", "QW4_CARRIER_BUILD",
                 "QW4_A4_HUD_JOIN", "QW4_LENSING_HALF", "QW4_BOLTZ", "QW4_A1_CENTRES",
                 "QW4_HCK1_JUNCTION"]:
        A(f"### {lane}")
        A("")
        A("| id | number | reported | rerun | verdict |")
        A("|---|---|---|---|---|")
        for r in rows:
            if r["lane"] != lane:
                continue
            rr = r["rerun"].replace("|", "/")
            if len(rr) > 110:
                rr = rr[:107] + "..."
            A(f"| {r['id']} | {r['quantity']} | {r['reported']} | `{rr}` | **{r['verdict']}** |")
        A("")
    A("## 6. What this establishes and what it does not")
    A("")
    A("- **Establishes:** the nine lanes' headline numbers reproduce from their own committed scripts, at their "
      "printed precision, in a clean copy outside the repository, with the expected exit codes, with all "
      "`results.json` documents deep-equal, and with the criteria-first commit discipline intact for every lane.")
    A("- **Does not establish:** that any lane's physics is right. This lane compares numbers to numbers. It "
      "re-derives nothing, adopts nothing, and changes no gate word. A reproduced error is still an error; a "
      "DIFF is reported, never repaired.")
    A("- **Known scope limits:** (i) the BOLTZ lane reproduces only at its documented `--fast` settings (N1); "
      "(ii) the HCK1 scripts' own .out captures omit the mandated termination line (N3); (iii) the GRID interval-"
      "width figures are quoted from an uncommitted scratch capture but are reproducible from the results JSON "
      "(N5); (iv) the Lean halves of QW4_A1_CENTRES and QW4_CARRIER_BUILD are out of scope here (owned by the "
      "Lean verification lanes); (v) the A4 and LENSING numbers that no gate consumes are compared like all "
      "others — the table does not grade their importance.")
    A("")
    A("Files: `FROZEN_CRITERIA.md` (protocol, `6ca538438f`), `compare.py`, `finalize.py`, `compare_results.json`, "
      "`verify_results.json`, `rerun/<LANE>/*` (fresh captures and logs), this report, `DEPARTURES.md`.")
    A("")
    A("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    open(os.path.join(HERE, "VERIFY_REPORT.md"), "w").write("\n".join(L) + "\n")
    print(json.dumps(out["totals"], indent=1))
    print("wrote verify_results.json and VERIFY_REPORT.md")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
