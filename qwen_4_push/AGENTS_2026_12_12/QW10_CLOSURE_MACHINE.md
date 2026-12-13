# QW10_CLOSURE_MACHINE — the standing swing rule

Owner instruction (2026-12-13): *"i dont care what you end up doing to figure out the
puzzle.. but we must swing lanes until we have closure."*

This file is the standing rule for the closure wave. It lives beside `WAVE5_STATUS.md`; the
board carries the per-lane rows and this file carries the **successor map**: every lane that
lands a non-PASS word names its next lane in the same turn. A door ruled out is never
re-opened under a new name; each successor attacks the *exact obstruction* its predecessor
printed, not the door.

## The rule

1. A lane lands. The parent boards its word (append-only row + supersession paragraph).
2. If the word is PASS / CLOSED / DERIVED — the row advances; no successor.
3. If the word is NOT EVALUABLE / OPEN / NO-DATA / FAIL-as-scope — the parent dispatches the
   named successor below in the same turn, with the predecessor's numbers and obstruction in
   its brief.
4. If the predecessor named an obstruction that is **proved** (a theorem, a NO-GO, an empty
   admissibility set), the successor is not swung; the row is closed with that obstruction as
   its standing word, and the row's PASS branch is marked unreachable-by-theory.
5. Footings never pooled; one kernel per number; twins fail on content; controls reproduce;
   every number the parent re-verifies before boarding.

## The successor map (QW9 wave → QW10 wave)

| row / pillar | QW9 lane (running) | word it may land | successor (if not PASS) |
|---|---|---|---|
| G15 | QW9_G15_DR4_LANDING | PASS / FAIL / UNDECIDED | QW10_G15_PROTOCOL — re-derive sigma_b floor and the registered post-DR4 criterion on the same catalogue |
| G13a | QW9_G13A_SHEAR_READING | PASS / NO-DATA | QW10_SHEAR_ESTIMATOR — build the independent shear estimator from the record's lensing maps; if absent, close DATA-BLOCKED with the exact absence statement |
| G10c | QW9_G10C_HI_READING | PASS / NO-DATA | QW10_HI_ARCHIVE — deep search of astra_63_push and the astra corpora for HI cubes/moment maps; if absent, close DATA-BLOCKED |
| G16 | QW9_G16P_SHAPE | SHAPE-PASS / G16-OPEN | QW10_G16_BLIND — pre-register the blind-pass protocol and the 2D discriminant statistic |
| strong-field (b) | QW9_QNM_LEAVER | COEFFICIENT / OPEN | QW10_HYPERBOLOIDAL — hyperboloidal time-domain extraction of the ell=2 SdS mode |
| R2 second half | QW9_S14B_FLUX | CLOSED / OPEN | QW10_FLUX_BOX — route the ball flux through Mathlib's box divergence theorem via a diffeomorphism (fallback), or the direct S^2 surface-measure lemma |
| G2 | — (D3 is the owner's signature) | — | QW10_G2_WEIGHT — derive w = <cos^2 psi> = 1/3 from the record's own GL-3 rule instead of adopting it; if derived, the 0.25 sigma_top margin statement strengthens from "adopted weight" to "derived weight" |
| kappa = 1/2 | — (standing OPEN) | — | QW10_KAPPA_BRIDGE — the GF1 one-integer bridge (32 pi^2 = integer n; q = 2; Z = 5.788810036): attempt the bridge that would make kappa derived rather than fitted |
| StationaryMember | — (proved unsatisfiable) | — | QW10_MEMBER_RESPEC — re-specify the member class so the balance is satisfiable at the record's own numbers; if no class works, the void branch is the standing word |
| screen | — (0 / 4,797) | — | QW10_SCREEN_THEORY — derive the screen from the phantom-health gate rather than scan for it |
| BOLTZ4 Q-A | — (FAIL) | — | QW10_ESECTOR (TE sign + acoustic amplitude), QW10_PHIPHI_K (the k > 0.02 freeze), QW10_BACKGROUND (CPL/DE for B6) — three separate lanes, one obstruction each |
| G0b delivery | — (39.2x short) | — | QW10_CLOCKFLOW — the clock-flow term normalisation (P_EX / P_DON reduction) |

## Termination

The wave ends when every gate row reads PASS or is closed with a proved obstruction and the
exact absence statement for its datum. The tally target remains 17/17; the honest fallback is
a complete 17-row table in which no row is silently open.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
