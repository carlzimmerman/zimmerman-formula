# CLS1: deposit kit for the closure statement after Gaia DR4 (new Zenodo record)

Owner decision `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02q_DEPOSIT_CLOSURE_AND_DR5_PREREG.md`, owner's words
"deposit the closure and DR5 prereg on zenodo". This kit deposits
`closure_2026_12_02/CLOSURE_STATEMENT_GAIA_DR4_2026-12-02.md` as a **new record** (not a version of the results record),
citing the published DR4 results (DOI 10.5281/zenodo.24763220, concept 10.5281/zenodo.24760340). Its sister kit is
`../DR5PRE1_dr5_prereg_deposit/` (the DR5 pre-registration). kappa = 1/2 FITTED; footings never pooled. Adopts nothing.

**Nothing here has been published.** The lead session publishes.

## Files

| file | what |
|---|---|
| `CLS1_spec.py` | everything kit-specific: source, title, metadata text, the 53 printed numbers traced to committed files (context in the PDF, sources, rule), structural items, quoted words, Lean theorems |
| `CLS1_build.py` | build: source equals HEAD, facts gate, PDF (pandoc -> LaTeX -> tectonic --only-cached, network denied), Lean, metadata, manifest |
| `CLS1_audit.py` | audit A1-A9 on the PDF's own text (pdftotext), with its own reading code |
| `CLS1_audit_twin.py` | planted-error twins T0-T6 (one number changed, home path, e-mail, token, a fact off its source, a Lean literal) |
| `CLS1_publish.py` | `--check` (every gate, no token, no network) and `--publish` (the lead runs it) |
| `CLS1_closure_statement_gaia_dr4_2026-12-02.pdf` / `.tex` | the deposit PDF: header (title, author as in DR4RES1.zenodo.json, 2026-12-02, "kappa = 1/2 FITTED; footings never pooled", source path and sha256), then the committed text |
| `CLS1.zenodo.json` | metadata: creators and licence copied from `../DR4RES1_results_deposit/DR4RES1.zenodo.json`; keywords without "negative results" |
| `CLS1.lean` / `CLS1_MUTATE.lean` | Lean certificate of the printed arithmetic (exact rationals) / its twin, every theorem negated, which must fail |
| `*.out`, `CLS1_tex_build.txt`, `CLS1_pdf_text.txt`, `CLS1_facts.json`, `CLS1_manifest.json` | outputs of the runs below |

The build, audit, twin and publish scripts are the same code in both kits (the kit is the file-name prefix).

## Run (from the repository root)

    python3 -I -B closure_2026_12_02/CLS1_closure_statement_deposit/CLS1_build.py        # -> CLS1_build.out, ends "BUILD: BUILT"
    python3 -I -B closure_2026_12_02/CLS1_closure_statement_deposit/CLS1_audit.py        # -> CLS1_audit.out, ends "AUDIT: PASS (9 of 9 checks pass)"
    python3 -I -B closure_2026_12_02/CLS1_closure_statement_deposit/CLS1_audit_twin.py   # -> CLS1_audit_twin.out, ends "TWINS: PASS (7 of 7 ...)"
    # Lean: compiled by the build in fable_independent_2026/lean_2026 (lake env lean); CLS1_lean.out exit 0, CLS1_lean_MUTATE.out exit 1
    python3 -B closure_2026_12_02/CLS1_closure_statement_deposit/CLS1_publish.py \
        --owner-permission-recorded prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02q_DEPOSIT_CLOSURE_AND_DR5_PREREG.md \
        --final-confirmed-by-release-session "<the release-day session's words that this kit is final>" --check
    # the lead, to publish: the same line with --publish instead of --check (| tee CLS1_publish_<date>.out); writes CLS1_record.json

## What the Lean certificate states (CLS1.lean)

(1.1375 - 1)/0.0475 = 2.89 prints 2.9 and (1.1575 - 1)/0.0487 = 3.23 prints 3.2; (1.1614 - 1.1375)/0.0475 = 0.50 prints 0.5
and (1.1917 - 1.1575)/0.0487 = 0.70 prints 0.7; |1.1375 - 1.137| = 0.0005; 100 (gamma-hat - 1) is within 1.5 of "about 15 %"
on both footings; the full-error distances +2.19 / +2.75 from sigma_b 0.0629 / 0.0572; the Milky Way a0 1.09e-10 from
9.36e-11 x 0.580 / 0.5 and 1.13e-10 x 0.4825 / 0.5. Each printed rounding is the half-open interval of half a unit in its
last digit. It certifies arithmetic only.

## Number trace

Every number in the statement is traced (`CLS1_spec.py`, FACTS) to: the release folder (`pipeline_dr4_fitlines.out`,
`outcome_map_dr4.out`, `G14_cfg816_r_dr4.out`, `G11S_seed_mean.out`, `pipeline_dr4.log`, `RESULT_WIDE_BINARIES_2026-12-02.md`,
`milky_way/RESULT_MILKY_WAY_2026-12-02.md`), DR4NZ1, DR4HC1, DR4BT1, DR4PMA1 (closure_2026_12_03), VET1, KAP1 (cited as KDR4),
the DR4 pre-registration (1.137, July 2026), the 11-05 forks decision (sealed 1.000), the DR4RES1 receipts and the DR4FRZ
Zenodo list (DOIs), and the DR5 pre-registration. Roundings: 2.89 -> 2.9, 3.23 -> 3.2, -0.50 -> 0.5, -0.70 -> 0.7,
+2.87 -> 2.9, +3.02 -> 3.0, +4.56 -> 4.6, +0.001800 -> +0.002, +0.005350 -> +0.005, 1.0775 -> 1.078, 1.086e-10 and
1.090e-10 -> 1.09e-10. No printed number differs from its source. Structural items (not data, each with its reason): the
title date, kappa = 1/2, the law's (1/2), list numbers, the unit m/s^2, "10 AU / 10,000 AU" (illustrative), "z about 2.5"
(the frozen test's redshift).
