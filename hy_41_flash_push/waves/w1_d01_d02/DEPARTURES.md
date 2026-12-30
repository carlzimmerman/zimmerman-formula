# W1 / D01+D02 departures

Every departure from `FROZEN_CRITERIA.md` / `ADDENDUM_A1.md`, written before the final
verdict, with its reason and its size. **Information only; adopts nothing; moves no gate
word; κ = ½, 5.41 and L\* FITTED; footings never pooled.**

## D1 — the dissipation ledger is evaluated at the capture radius, not at the fold (C1, C2)

`FROZEN_CRITERIA` C1(c) asks for "the dissipation needed to reach `d_c`". In the run, `d_c`
(the Morse fold of the index-1 saddle with the well bottom) came out at **0.010–3.4 kpc**,
i.e. inside the inner core of the settled profile. The resolution scan
(`d01_two_halo_3d.json → C1_fold_resolution`) shows that for the equal-mass pair `d_c` is
**not converged**: it moves 0.0267 → 0.0003 kpc as the inner grid moves 1e-4 → 1e-8 kpc,
because the record's settled profile carries a `1/r` cusp. For the unequal pair it *is*
converged (1.6617 → 1.6191 kpc). The ledger is therefore evaluated at the **capture radius**
`d_cap` — the separation at which a bit sitting at the top of the lesser well at 1 Mpc first
finds the saddle below its energy — which is a converged, physically meaningful number
(23–153 kpc). Both separations are reported, and the case verdict is taken on the frozen
window condition (b), which the fold fails. The dissipation condition (c) is read as
`t_merge ≤ 5.9 Gyr` (the latest of the record's 3.3–5.9 Gyr mergers) rather than as a
single-passage density test; the single-passage ratio `ρ/ρ_crit` is reported beside it.

## D2 — SDR1's `u0` is a squared speed (units fix in C3)

`SDR1`/`HOP1` write `u0 = 1.1 √(G Ms a0s)`. With `G` in kpc (km/s)²/M_sun and `a0s` in
(km/s)²/kpc, `G Ms a0s` has units (km/s)⁴, so **`u0` is `v_c²`, not `v_c`**; the same header
uses `uh = 1.1 √(G M_host a0)` as a *height* (an energy per unit mass). The bit's specific
kinetic energy at the satellite's internal speed is therefore `½ u0`, not `½ u0²`. Using
`½ u0²` (my first reading) gave 14 of 26 satellites failing C3 by a pure unit error; the
correct `½ u0` gives 26 of 26. This is a correction of my reading, not of the record's code.

## D3 — the frame addendum is load-bearing (C3)

`ADDENDUM_A1` defines the label in the rotating (Jacobi) frame with `Ω = √(G M_host(<d)/d³)`.
The static (`Ω = 0`) reading is reported for every satellite: it would declare **11 of 26**
satellites as having no separate leaf (`static_says_keeps = false`), because in the static
pair potential the satellite's centre is not an equilibrium. The Jacobi reading passes 26/26.
The static number is reported in full and does not vote.

## D4 — the 26 satellite bodies are rebuilt, not read from the stored run file

The stored `_external_data/grh5v/sat_canonical.jsonl` is a *run output* of an older `Ms` set
(its `Mc` differs from the catalogue's by up to a factor 7 for the faintest satellites; its
`re` matches the rebuilt value for 24 of 26). The bodies used here are rebuilt from the
record's own catalogue and body solver (`SDR1.satellites()` + `body.gift`/`body.body`), which
is the authoritative source. KA5 checks the *stored* table's internal consistency
(`vesc` vs `√(2G Mc/re)`, worst mismatch 0.039) as a known answer.

## D5 — the 3-D grid cross-check is run on canonical only

The component/leaf structure is footing-independent at the 1 % level; one footing is enough
to verify that the 1-D saddle is the 3-D index-1 critical point. The grid merge level differs
from the analytic saddle by **983 (km/s)²** at d = 300 kpc (1.3 % of the saddle depth) and
**2911 (km/s)²** at d = 2 kpc (0.6 %), and the component count goes 2 → 1 across it, which is
the Reeb merge.

## D6 — the cluster Jacobi frequency is the local circular value

`ADDENDUM_A1` wrote `Ω = h/r²` from the orbit. A static Jacobi frame is exact only for
circular motion; for GIC3's eccentric orbits `h/r²` exceeds the circular value at pericentre
and inflates the centrifugal barrier. C4 therefore votes with
`Ω = √(G M_cl(<r)/r³)` (the classical Hill frame, whose effective potential is
`Φ − ½Ω²R²`, i.e. the tidal field with the 3Ω² radial coefficient) and reports the `h/r²`
variant beside it (`hill_radius_orbit_Omega`, `barrier_orbit_Omega`). The verdict is the same
on both readings (only the Hill radii move: 29.1 → 24.6 kpc at the deepest orbit).

Termination line: W1/D01+D02 departures; information only; adopts nothing; moves no gate word;
κ = ½, 5.41 and L\* FITTED; footings never pooled.
