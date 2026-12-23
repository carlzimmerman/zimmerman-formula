# PROVER: five Lean files certify the algebra of this lane. None of it derives kappa, and no route has a derived number

KTN1, 2026-12-22. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**What a proof here means.** The conclusion follows from the premises as written. It does not say that the premises are true, that the action is the right one, or that galaxies obey it.

All five files: exit 0, no `sorry`, standard axioms only (propext, Classical.choice, Quot.sound). Each holds at least one altered false copy that is refuted. Logs: `<NAME>.txt`, made by `compile.sh NAME`.

## 1. When is a0 free? (`CLASS.lean`)

Law's energy W(p) = (a0^2/K) w(K p/a0), K = 4 pi G, a0 = kappa c sqrt(G rho), any w.

| in plain words | theorem |
|---|---|
| The n-th order of W at zero pull is (a0^2/K)(K/a0)^n times that of w | `order_n` |
| The second order never contains a0 | `second_order_free` |
| **Every other order contains a0, unless w has no term of that order** | `a0_enters_iff` |
| With w(0) = 0 and w'(0) = 0: no energy, no slope, curvature K w''(0), for every a0 | `silent_at_rest` |
| Form B's w has w(0) = 0 and w'(0) = 0 | `adopted_silent` |
| **If w(0) = s > 0 and the vacuum energy is all of it: kappa = sqrt(4 pi/s), and the reverse** | `rest_energy` |
| Alt, with the dark share Omega of the critical density: kappa = sqrt(4 pi Omega/s) | `rest_energy_alt` |
| s of zero or below gives no positive vacuum energy | `rest_energy_sign` |
| kappa = 1/2 and s = 16 pi are one sentence; every kappa has exactly one s | `half_is_sixteen_pi`, `s_is_kappa` |
| **One separate constant makes every kappa possible again** | `separate_constant` |

The function kappa(s) is old (KDL1 `onescale`, r = s). The order by order statement was not found in the older files I read. Orders are derivatives at p = 0 on a line; form B's |p|^3 has a corner in its third order, and then this holds from one side. The files do not treat that corner.

## 2. The rest energy is Lambda (`NOGO.lean`, holds a copy of VAC1 `FRE.lean`)

| in plain words | theorem |
|---|---|
| **The full field equations with a rest energy s a0^2/K are those without it and with Lambda + 2 s a0^2.** Any metric, any clock, law at work or not | `offset_is_lambda` (N1) |
| With Lambda free, one world with a freely falling clock serves every a0 and every s | `every_kappa_with_offset` |
| One Lambda for each a0 and s; with Lambda = 0, kappa^2 = 4 pi/s | `one_lambda`, `no_other_constant` (N2, N3) |
| If Newton's pull is an average of max(g - k, 0) over thresholds k >= 0, the extra pull never falls as g grows (WILD) | `stack_extra_grows` |

**This sharpens VAC1.** FRE's `altered_offset` compares two a0 at the same Lambda. If Lambda may move, a rest energy ties nothing.

## 3. Steady halos of one clock (`STEADY.lean`)

| in plain words | theorem |
|---|---|
| grad X = grad phi + Dv/Dt, exactly | `slope_of_X` (N4) |
| **A steady flow n grad chi, n >= 0 in a bounded region, no source: nothing moves where n > 0** | `steady_at_rest` (N5) |
| Fall of a companion when the push on its hung part equals the pull | `fall`, `fall_all_hung` (N6) |
| Slow weak fields look the same at every a0 | `scaling` (N7) |
| If the law reads the expansion, a free Lambda still fits every a0 | `empty_space_lambda` |

N5 needs chi to have one value at each place of all space. A ring with chi = angle escapes (BREAKER), and so does a halo fed from outside or one that breathes. The false copy without n >= 0 was asked for and is not proved here. That the push equals p times the hung charge (NOGO step 3) is a premise in N6, not proved.

## 4. Premises that carry a number (`ROUTES.lean`)

`share_is_kappa`, `share_half` (EDGE, CHARGE), `rate_is_kappa`, `lock_value`, `lock_not_half` (LOCK), `cells_integral`, `cells_value`, `cells_half` (CELLS). Read with `CIRCULARITY.md`.

## 5. Statements from the boards (`BOARDS.lean`)

| in plain words | theorem |
|---|---|
| EDGE: free cells give less than form B at every pull; clumps come only where the coefficient is zero | `cell_slope`, `free_cells_lose_shape`, `clumps_too_late` |
| **EDGE: the edge can be met at every kappa** | `edge_any_kappa` |
| CHARGE: the pairs' energy is form B's W; the response to a wave is 1/(1 + k^2 l^2); crowding gives an upper limit only | `pairs_are_W`, `height_response`, `crowding_bound` |
| ONEMU: slope at the join; scaling at one Lambda | `join_slope`, `join_scaling` |
| HALO: a pressure that reads the ordinary pull pushes back by a0 (1/2 - cs^2/v^2) | `push_back` |

**One correction:** ONEMU's O2 as handed in has mu to the first power. That is not unchanged (`altered_scaling`). With mu squared it is.

## 6. Certified by the authors, not by me

`OFFSET/OFFSET.lean` (8 theorems) and `QUANTUM/QUANTUM.lean` (2 printed): I read the logs, exit 0, standard axioms. QUANTUM's sign holds for finite averages at fixed polarization. The step to quantum states is its page's argument, not Lean.

## 7. Not certified

- WILD's slip average behind LOCK's factor sqrt(8/pi) (checked by hand by WILD and BREAKER).
- NOGO's data numbers and its step 3.
- OFFSET's scale symmetry; CHARGE's waves; ONEMU's existence for every kappa and its limit on mu_K V.
- ONEMU's held radius below pi/mu_K (its PROOF 7), on paper only.

## 8. Audit

`CIRCULARITY.md`: in every route with a number, one premise is that number in other words. Put in by hand: CELLS' 1/(8 pi), LOCK's width and list, every cut-off, every second tie in EDGE. None is offered as a derivation.
