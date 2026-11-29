# VNT1: can the VNT24 Oort-cloud / detached-disk test see form B?

**PASS on both footings: the test cannot bite form B's screened Solar-System field. Survival, never evidence for the
framework.** Mutation (bare law in form B's place) FAILS on both footings, so the rule bites. Checks K1 to K4 pass.

2026-11-20. Scratch lane, UNTRACKED (commit freeze until Gaia DR4). Criteria frozen first,
sha256 7e66333c122f069820e2756e1bbcf3bb7febdb94f627c1ae41f917573653d0de. Adopts nothing; no scorecard word, count or
row list changes. kappa = 1/2 FITTED; not theory closed. Footings never pooled.

| footing | S1 (non-central / bare) | S2 (dL/L over 4.5 Gyr, q 35 AU) | S3 (dPhi/Phi at 1e5 AU) | verdict | mutation |
|---|---|---|---|---|---|
| canonical | 4.03e-08 | 3.38e-04 (a = 2000 AU) | 5.00e-04 | PASS | FAIL (1 / 2.9e4 / 12.1) |
| alt | 2.42e-08 | 2.45e-04 | 4.50e-04 | PASS | FAIL (1 / 2.9e4 / 13.3) |

- Form B's field around the Sun, carried from v3s (CQ2 REST, the worst case; MOVE is Newton exactly): a constant
  sunward hedgehog GM/L*^2 = 2.97e-16 / 2.67e-16 m/s^2 and a non-central part Q2 r with Q2 = 2.52e-34 / 1.83e-34 s^-2.
- The class VNT24 exclude (unscreened, Q2 about 2.2e-26 s^-2) is 4e3 times the Galactic tide (4 pi G rho0, rho0 = 0.1
  Msun/pc^3, about 5.7e-30 s^-2); form B's Q2 is about 4e-5 of it.
- S1 passes by 4 to 5 decades. S2 and S3 pass by factors 3 and 2 and decide the PASS. Both are deliberately crude upper
  bounds: S2 applies the full non-central pull at aphelion for 4.5 Gyr with no orbit averaging; S3's 5e-4 potential
  shift is about 0.3 % of the tide at 1e5 AU, far below the systematics of original 1/a.
- A purely central excess exerts no torque, so it cannot lift perihelia into the detached disk; only S2's non-central
  part can.

**Independent re-check** (Opus subagent, own code written before reading this lane's files): every S, K and mutation
value agrees with `vnt1.out` / `vnt1_MUTATE.out` to 4 significant figures; every quoted input matches its source
(C6 README / json, CQ2 sealed prediction / json / cq2.py line 124). Script kept in session scratch only.

**What this does not show.** Not an N-body re-run of VNT24 nor their statistic: an order-of-magnitude bound. It rests
entirely on v3s's screened solve (C6, CQ2; O(eps), static, uniform Galactic field, 1 Msun); form B's Solar-System row
stays "carried, not recomputed". The alt footing borrows the canonical unscreened Q2 as its reference. The
interpolating function in the mutation is the law's own nu(y) = 1/2 + sqrt(1/4 + 1/y).

Files: `FROZEN_CRITERIA.md` (+ `.sha256`), `vnt1.py`, `vnt1.out`, `vnt1.json`, `vnt1_MUTATE.out`, `vnt1_MUTATE.json`.
Run: `python3 -I vnt1.py` (exit 0) and `python3 -I vnt1.py --mutate`.
