# KHS1 deposit kit: the kappa = 1/2 status note (DRAFT, NOT PUBLISHED)

Drafted 2026-12-03 on the owner's "Yes, draft it". The draft is not permission to publish: publishing needs a separate
owner decision, committed by itself, that names KHS1 and Zenodo.

What it is: a short status note (4 pages). kappa = 1/2 in a0 = kappa c sqrt(G rho) stays FITTED, and four lanes of
3 December 2026 say why: KFP1 (the chain certified in Lean; one open premise, VacuumSourcedPerSteradian, equivalent to
kappa = 1/2 given the definitions), KVR1 (19 vacuum-energy rules; NO INDEPENDENT RULE GIVES ONE HALF), KAV1 (ACTION
SUPPLIES NO RULE; not blind), KME1 (ONLY RESTATEMENTS; INDEPENDENCE CERTIFIED). It computes no new number: every number,
word and quoted sentence is read from those lanes' committed files by `KHS1_sources.py`. No registered word changes.
A NEW record, related to Premise A Is a Unit (10.5281/zenodo.24752747) and the kappa-branch closure note
(10.5281/zenodo.24721031); never a new version of them. AZT1 is out of scope (pending owner decision).

An independent review of the PDF against the lane files follows the build; its findings go into DEPARTURES.md.

From the repository root, in order (build && verify && publish):

    python3 -I -B closure_2026_12_03/KHS1_kappa_half_status_note/KHS1_build.py          # ends "BUILD: FINAL"
    python3 -I -B closure_2026_12_03/KHS1_kappa_half_status_note/KHS1_audit.py          # ends "AUDIT: PASS (10 of 10 checks pass)"
    python3 -I -B closure_2026_12_03/KHS1_kappa_half_status_note/KHS1_audit.py --twin   # ends "10 of 10 twins bite"
    python3 -I -B closure_2026_12_03/KHS1_kappa_half_status_note/KHS1_publish_refusal_test.py   # REFUSAL TEST: PASS
    python3 -B closure_2026_12_03/KHS1_kappa_half_status_note/KHS1_publish.py --owner-permission-recorded <decision file> --check
    python3 -B closure_2026_12_03/KHS1_kappa_half_status_note/KHS1_publish.py --owner-permission-recorded <decision file> --publish

A status note, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing.
