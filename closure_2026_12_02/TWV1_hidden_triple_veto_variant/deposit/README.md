# TWV1 deposit kit: a public hidden-triple veto checked on the Gaia DR4 wide binaries

One NEW standalone Zenodo record, on the owner's word ("publish twv1 to zenodo",
`closure_2026_12_02/OWNER_DECISION_2026-12-03_TWV1_ZENODO_DEPOSIT.md`, committed alone).

1. `TWV1_build.py`: facts from `../results/*.json` (via `TWV1_sources.py`) -> `TWV1_facts.json`; the note
   `TWV1_dr4_public_veto_check_2026.tex/.pdf` (tectonic, offline); `TWV1.lean` (22 theorems) and its mutant; the archive
   `TWV1_archive_2026.zip` (the lane's committed files + the fetched IPD column, sha256 checked) with its manifest.
   Ends `BUILD: FINAL` only if the PDF and the certificate compile and the mutant fails.
2. `TWV1_audit.py`: 9 checks -> `TWV1_audit.out`; `--twin`: 7 twins, each must make it fail -> `TWV1_audit_MUTATE.out`.
3. `TWV1_publish.py --owner-permission-recorded <decision file> --check | --publish`: gates (decision file committed,
   build FINAL, audit re-run PASS, md5 equal to the build's, every file committed), then one new record; receipt
   `TWV1_record.json` with the DOI and the md5 read back. HTTP helpers and token from DR4REC1's publish script.

Information only, POST HOC. The registered DR4 result is unchanged. kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Rule 6 stays ADOPTED. Adopts nothing.
