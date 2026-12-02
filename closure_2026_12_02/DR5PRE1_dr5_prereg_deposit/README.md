# DR5PRE1: deposit kit for the Gaia DR5 pre-registration, filed before Gaia DR5 (new Zenodo record)

Owner decision `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02q_DEPOSIT_CLOSURE_AND_DR5_PREREG.md`, owner's words
"deposit the closure and DR5 prereg on zenodo". This kit deposits `prep_2026/gaia_dr5_prep/PREREGISTRATION_DR5_CLEAN_SUBSET.md`
(committed alone before any DR5 byte; origin 6a5ce50b62) as its **own new record**, titled as a pre-registration filed
before Gaia DR5, so that its time stamp stands alone. It cites the DR4 results (DOI 10.5281/zenodo.24763220). Its sister
kit is `../CLS1_closure_statement_deposit/`. kappa = 1/2 FITTED; footings never pooled. Adopts nothing.

**Nothing here has been published.** The lead session publishes.

## Files

| file | what |
|---|---|
| `DR5PRE1_spec.py` | everything kit-specific: source, title, metadata text, the traced numbers (context in the PDF, sources, rule), structural items (the registration's own definitions, identifiers, dates), quoted words, Lean theorems |
| `DR5PRE1_build.py` | build: source equals HEAD, facts gate, PDF (pandoc -> LaTeX -> tectonic --only-cached, network denied), Lean, metadata, manifest |
| `DR5PRE1_audit.py` | audit A1-A9 on the PDF's own text (pdftotext), with its own reading code |
| `DR5PRE1_audit_twin.py` | planted-error twins T0-T6 |
| `DR5PRE1_publish.py` | `--check` (every gate, no token, no network) and `--publish` (the lead runs it) |
| `DR5PRE1_preregistration_dr5_clean_subset_2026-12-02.pdf` / `.tex` | the deposit PDF: header (title, author as in DR4RES1.zenodo.json, 2026-12-02, "kappa = 1/2 FITTED; footings never pooled", source path and sha256), then the committed text |
| `DR5PRE1.zenodo.json` | metadata: creators and licence copied from `../DR4RES1_results_deposit/DR4RES1.zenodo.json`; keywords without "negative results" |
| `DR5PRE1.lean` / `DR5PRE1_MUTATE.lean` | Lean certificate of the decision arithmetic (exact rationals) / its twin, every theorem negated, which must fail |
| `*.out`, `DR5PRE1_tex_build.txt`, `DR5PRE1_pdf_text.txt`, `DR5PRE1_facts.json`, `DR5PRE1_manifest.json` | outputs of the runs below |

## Run (from the repository root)

    python3 -I -B closure_2026_12_02/DR5PRE1_dr5_prereg_deposit/DR5PRE1_build.py       # -> DR5PRE1_build.out, ends "BUILD: BUILT"
    python3 -I -B closure_2026_12_02/DR5PRE1_dr5_prereg_deposit/DR5PRE1_audit.py       # -> DR5PRE1_audit.out, ends "AUDIT: PASS (9 of 9 checks pass)"
    python3 -I -B closure_2026_12_02/DR5PRE1_dr5_prereg_deposit/DR5PRE1_audit_twin.py  # -> DR5PRE1_audit_twin.out, ends "TWINS: PASS (7 of 7 ...)"
    python3 -B closure_2026_12_02/DR5PRE1_dr5_prereg_deposit/DR5PRE1_publish.py \
        --owner-permission-recorded prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02q_DEPOSIT_CLOSURE_AND_DR5_PREREG.md \
        --final-confirmed-by-release-session "<the release-day session's words that this kit is final>" --check
    # the lead, to publish: the same line with --publish instead of --check (| tee DR5PRE1_publish_<date>.out); writes DR5PRE1_record.json

## What the Lean certificate states (DR5PRE1.lean)

SUPPORTED requires gamma-hat - 1 >= 3 sigma. For the canonical prediction 1.0725 this holds at gamma-hat = prediction
exactly when sigma <= (1.0725 - 1)/3 = 29/1200 = 0.024166..., which prints "about 0.024" (inside [0.0235, 0.0245));
for the alt prediction 1.0900 the bound is 3/100. SUPPORTED (|gamma-hat - prediction| < 2 sigma) and EXCLUDED
(|gamma-hat - prediction| >= 3 sigma) cannot both hold for sigma > 0; SUPPORTED is reachable at sigma = 29/1200 and the
Newton condition fails at sigma = 0.0242. The pairs needed under 1/sqrt(N) scaling of sigma_fit alone lie in the printed
15,000-20,000: 2,500 x (0.06 / (29/1200))^2 = 15,410 and, from the measured clean third, 2472 x (0.065 / (29/1200))^2 = 17,883.

## Number trace

Traced to committed files (`DR5PRE1_spec.py`, FACTS): the predictions 1.0725 / 1.0900 (and their roundings 1.07 / 1.09) to
`amdt14_dr4.out` (the chain ceiling); gamma-hat 1.1375 / 1.1575 to the fit lines; the DOI to the DR4RES1 receipt; the
clean-third 1.065 +- 0.065 / 1.0775 +- 0.059 and its 2472 pairs to DR4BT1 (and DR4HC1); the RUWE edge 1.0127 to DR4HC1; the
a0 values to `pipeline_dr4.log`; R_chance < 0.001, 3-20 kAU to the wide-binary result; K = 50 to `G11S_seed_mean.out`; the
gates 0.048 / 0.058 and Newton 1.00 to `outcome_map_dr4.out`; sealed 1.000 to the 11-05 forks decision. Structural items
(not data, each with its reason): dates, 2030, kappa = 1/2, section and rule numbers, Amendment 14 / 17, cuts 12 / 13 / 7,
the unit m/s^2, the squares in the quadrature sum, and the registration's own thresholds (2 sigma, 3 sigma, gamma - 1).
