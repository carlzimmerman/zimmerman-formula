# MWC1: where the Milky Way G12 word flips with the stellar census

MWS1 and MWS2 found that the record's Milky Way G12 PASS depends on the stellar mass. This lane locates the flip and grades
65 censuses built from published components (local stellar column × disc shape × bulge/bar mass), each flagged halo-free or
not.

**Verdict:**
- **M*_flip** (point census):
  - McMillan's shape: **4.165e10** canonical, **3.692e10** alt;
  - Lian's shape: **4.604e10** canonical, **4.033e10** alt.
- **Halo-free censuses** (Lian's measured shape + McKee / Flynn / Lian local column + Valenti's star-count bulge,
  3.8–4.0e10):
  - pass on alt (margins 2.7–3.9);
  - on canonical, only the Flynn row passes, by 0.04 in chi2. That is a knife edge, inside the bookkeeping uncertainty.
- **Neon's flat-inner-disc censuses (3.1–3.4e10) fail on both footings by Δ −38 to −44.** Neon's claim that Lian's low mass
  comes from a low local column is not supported: Lian's local column is 31.7, and its low total comes from Lian's small
  bulge.
- Controls 12/12; the mutation was detected; Lean exit 0, and the twin exits 1.
- **Adopts nothing.**

**Files:**
- Criteria: `MWC1_CRITERIA.md`, committed alone first.
- Result: `RESULT.md`.

**Re-run** (from `run/`):

```bash
python3 -B mwc1_inputs.py && ./run_all.sh && python3 -B mwc1_grade.py
```

```bash
lean ../MWC1.lean
```

```bash
lean ../MWC1_MUTATE.lean
```

The run takes about 25 minutes, three tags at a time.
