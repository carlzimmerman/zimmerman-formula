# KAV1 result: ACTION SUPPLIES NO RULE

Form B's adopted action cannot fix its own vacuum energy, so it cannot turn kappa into a number. kappa = 1/2 stays
FITTED.

- **Criteria:** `FROZEN_CRITERIA.md`, 2c3b856f0e, committed alone before any script. **Not blind:** I worked the
  expected answers by hand before freezing, and I had read k01, K621, K817 and K847.
- **Files:** `kav1.py` → `kav1.out` / `kav1.json`, with 20 of 20 checks passing.
- **Mutation:** `kav1_MUTATE.*`, with the Einstein coupling changed from 8 pi G to 4 pi G. kappa moves by 1/sqrt 2 as
  stated in advance, the KM check fails, and the scorer exits 1.
- **Second path:** `kav1_second_path.py` → `.out`. An Opus subagent wrote it from the action alone; it did not open this
  folder or k01. It agrees on every number to the digits printed: Delta = 25.9757576091, kappa 0.983639 and 3.544908,
  the expansions, f = A q^6/30, X = (1+w) rho/2, and the dust ratio 3.94e-27.

Footings are never pooled. Rule 6 and P9 stay ADOPTED. No dark-matter particle. Adopts nothing.

## 1. The vacuum energy the clock sector carries (the first question)

The action is QX17 eq. (A) at P9, with the Pi^6 blend at b = rho_DE.

**The value at the minimum is zero, on both states:**
- W(0) = 0, the minimum of a convex W;
- F(0) = 0;
- the dust term is 0 at Q = 1.

On the cosmological attractor (A = 0, P = 0, Pi = 0) the sector carries one extra piece: the dust's quadratic term,
K rho_d^2 / (2 mu_K^2). That is a stiff fluid (w = +1), not a vacuum energy. Today it is **3.9e-27 of rho_DE at P9**
and **3.9e-7 at the old point P0**.

**What gravitates as vacuum:** only the separate constant Lambda.

**Readings tested.** Each asks whether the sector's own vacuum energy can be the dark energy.

| reading | what it assumes | result |
|---|---|---|
| R0 | as adopted: Lambda is its own term | CLOSURE. The sector's vacuum is 0. |
| R1 | the dark energy is J(0) = Lambda, the khronon function's constant | CLOSURE. J(0) is a free zero mode: every field equation except the metric one sees only J_Y. Nothing in the action fixes it (rule S6). |
| R2, adopted function mu = x/(1+x) | no separate Lambda. J's constant is set so that the sector carries no energy where gravity is Newtonian (J -> 0 as Y -> infinity) | CLOSURE. The integral that sets the vacuum, Delta = 2 Int x(1 - mu) dx, grows like 2X: no finite vacuum exists. |
| R2, law B | same | CLOSURE. Delta grows like X. |
| R2, RAR kernel nu = 1/(1 - e^-sqrt y) | same | Delta = 4 pi^4/15. kappa^2 = 30/pi^3, so **kappa = 0.984** (rho_DE), 0.814 (rho_crit). MISS on both footings. This is k01's constant (K205), so it is no new trial. |
| R2, exponential carrier mu = 1 - e^-x | same | Delta = 2. kappa^2 = 4 pi, so **kappa = 3.545** / 2.934. MISS on both footings. |
| R3 | any self-consistency condition on the attractor or the static vacuum | CLOSURE. a0 first appears at third order (-\|A\|^3/(3K a0)); b first appears at Pi^6, with coefficient gamma A_c/(30 b^4). The background and every linear equation are blind to both. |

Two points are new compared with k01:
- **The sign is right.** In this action's slot, the Newtonian-end vacuum comes out positive (Lambda_eff = a^2 Delta > 0).
  k01's sign failure (its check K3) does not carry over.
- **The RAR branch is admissible here.** Its full AQUAL branch is monotone, so the forbidden-branch caveat does not
  apply.

**Neither point rescues the route:** at kappa = 1/2 the needed Delta is 32 pi = 100.5. The RAR kernel gives 26.0, a
factor of 3.9 short, and the adopted function gives infinity.

## 2. Can b = rho_DE be derived? (the second question)

No. b stays an **ADOPTED IDENTIFICATION**.
- On the attractor, b appears only at sixth order (R3), so no attractor condition can fix it.
- Reading R4 makes the dark energy the clock scalar (AC2q, QX19's b = X). For a canonical scalar, X = (1 + w) rho / 2.
  So b = X equals rho_DE only at w = +1 (kination). Any accelerating dark energy has b < rho_DE/3.
- In the same reading a0 stays FREE. It is W's own saturation scale, a separate constant.

**The factor that comes out:**
- for the adopted function: **free**;
- for the two finite kernels: 0.984 and 3.545, never 1/2.

## 3. Premise A in the P9 action's terms (the third question)

**In the action (A), a0 is the saturation of the khronon force.** W diverges as K|P| -> a0. Lambda is the coefficient
of a separate term.

- **The law in these constants:** a0^2 = kappa^2 c^4 Lambda / (8 pi).
- **Premise A (xi = 1, kappa = 1/2):** a0^2 = c^4 Lambda / (32 pi). That is, the saturation force squared equals
  G rho_DE c^2 / 4: rho_DE enters through Newton's G. In the metric, rho_DE enters through 8 pi G.
- **Equivalently:** W's energy scale a0^2/K equals rho_DE c^2 / (16 pi).
- **Status:** this is a hand identity between two independent constants. No equation of the action relates them
  (R1 to R3).

**P9 changes nothing here.** mu_K enters only the dust term and the dispersion, and neither contains a0, Lambda or b.
The one change is the dust's stiff energy, which drops from 3.9e-7 to 3.9e-27 of rho_DE today. It is w = +1 at both
points and never a vacuum term.

## 4. A consequence for the record (S8, information)

a0 is a constant of the action. So the action cannot make a0 follow an evolving rho_DE(z) under any reading. The
record's claim that a0(z) = kappa c sqrt(G rho_DE(z)) lies outside the adopted action. Realising it would need a0
promoted to a function of a dark-energy field, which this action does not have.

## Register

Five rows are proposed in `PROPOSED_REGISTER_ROWS.csv`; the register is not edited.
- The RAR row duplicates K205.
- The exponential-carrier value was printed by k01 (K5) but is not in K205's option list.
- Both lie outside W_data, so each adds p = 0 to every P_LEE figure.
- No new value lies in the window, and no exact 1/2 appears. The look-elsewhere numbers do not move.

kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
