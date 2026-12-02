# ARA3 — families: who computes which (dated lines; FROZEN_CRITERIA.md section 2)

> The Gaia DR4 wide-binary fit carried NO registered label when this was written.

- 2026-12-02 21:15 UTC. Families A (isotropic external-field response) and B (modified inertia) are computed in the lead
  session's lanes, `closure_2026_12_03/ARA3_isotropic_external_field/` and `closure_2026_12_03/ARA4_modified_inertia/`
  (decision 2026-12-02n). This lane's own A and B agents were stopped before writing anything. Their verdicts enter this
  lane's gate table only after this lane re-runs or re-derives their numbers.
- 2026-12-02 21:15 UTC. The lead also runs a DR4 shape test (`ARA5_dr4_shape_test/`, post hoc) and form B's screen moved
  shorter (`ARA6_form_b_screen_moved/`). The latter enters this search as family S at a post hoc length, gated by G1
  (Cassini) and G6 (outer globular clusters) like any other.
- Computed here: E (distance-screened second field; start from Babichev, Deffayet & Esposito-Farese 2011, arXiv:1106.2538),
  F (AeST / TeVeS two-field limit), N (khronon non-stationary response), the G6 row for Arm A's kernel, a red team of the
  lock, and an independent blind re-derivation of ARA2's numbers.
