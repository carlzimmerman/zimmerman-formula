# DR4FIRST1: deposit kit for the Gaia DR4 measurements not yet in any deposited record (NOT PUBLISHED)

> **Published since:** version 1.0 on 2026-12-04 (10.5281/zenodo.24808043), corrected version 1.1 on 2026-12-22
> (**10.5281/zenodo.25525269**): the rotation speed at the Sun from Cepheids is 227.4 +- 6.9 km/s, not 240.2 +- 7.2. This kit still builds
> version 1.0; see [WIN2](../../closure_2026_12_21/WIN2_corrected_records/README.md).


Built 2026-12-03 for the owner's "we want to be first on all crispy computations". A KIT only: nothing has been
published, no outside address was contacted, no token was read. Publishing needs a separate owner decision file,
committed by itself, that names DR4FIRST1 and Zenodo (see READY.md).

Rules: `FROZEN_CRITERIA.md` (committed alone first). Which lanes are covered and why, with proof from the published
records' manifests and note sources: `INVENTORY.md` (from `DR4FIRST1_inventory.py`). The note copies every number and
word verbatim from each lane's committed RESULT.md (`DR4FIRST1_spec.py` holds the quotes; the build checks each one at HEAD
and at the origin/main commit that last changed the file).

From the repository root, in order (build && verify && publish):

    python3 -I -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_build.py            # ends "BUILD: FINAL"
    # commit the kit with explicit paths, then:
    python3 -I -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_audit.py            # ends "AUDIT: PASS (15 of 15 checks pass)"
    python3 -I -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_audit.py --twin     # ends "7 of 7 twins bite"
    sandbox-exec -p '(version 1)(allow default)(deny network*)' python3 -I -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_publish_refusal_test.py
    python3 -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_publish.py --owner-permission-recorded <decision file> --check
    python3 -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_publish.py --owner-permission-recorded <decision file> --publish

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
