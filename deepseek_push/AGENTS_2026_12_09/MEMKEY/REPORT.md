# MEMKEY: a memory or formation screen key (the last ungraded class)

**Word: NO MEMORY SCREEN IN THE RECORD'S DATA — with one conditional point.**
The tidal-memory class (a passive scalar of the tide, a time-delayed tidal key, an orbit average,
a running maximum) is killed by G2's own edge: the template's pooled gamma sits 0.0011 above the
Arm A floor, so the wide-binary key may not move by more than **1.34 %**, and every tidal memory
moves it up. The only memory that produces the Pal 4 notch with a broad, non-theatre transition
is a **formation-compactness record** (the peak system-scale tide over the collapse), and its
feasible window closes to a single point, **n\* = 0.903, r_form\* = 0.0501 pc (rho = 3.80e7
Msun/pc^3)**, which lies just outside the exponent G2 allows (n <= 0.9). The compulsory key-
variation (S') term is **not cured**: at the Sun the memory is saturated at the present tide, so
RGT1's 0.772 / 0.857 x Park survives, and the threshold cannot be raised to soften it because G2's
band ceiling caps T* at 1.19 T*. **Adopts nothing. Changes no gate word.** kappa = 1/2, 5.41, n
and T* are FITTED. Footings are never pooled. No fetch.

Read for this lane: `deepseek_push/AGENTS_2026_12_09/CONTEXT_BRIEF.md`,
`deepseek_push/DR4_CLOSURE_2026_12_09/TVS1_RESULT.md`,
`closure_2026_12_08/ALT1_screen_alternation_g2_g6/RESULT.md`,
`closure_2026_12_08/RGT1_form_bt_regrade/RESULT.md`,
`closure_2026_12_08/RGT2_form_bg_regrade/RESULT.md`,
`closure_2026_12_07/NLW1_nonlocal_woodard/RESULT.md`,
`closure_2026_12_08/TSS1_smooth_tidal_screen/RESULT.md`,
`closure_2026_12_08/P4R1_pal4_robustness/RESULT.md`.

---

## 1. The question, and the door it tests

ALT1 left exactly one class ungraded: *"screens that switch on two variables, or on non-local
quantities (environment, history)."* TVS1 closed the first half (no smooth two-variable polynomial
at total degree 1-6 in `(log size, log T)`; the 0.43-dex Pal 4 notch is the obstruction). NLW1
closed the nonlocal Ricci cell of Deffayet-Woodard (law lost today: `mu_eff = 0` on a shell, a0
drifts, Cassini fails). What is left of ALT1's sentence is the **history** half: a key that is a
functional of the past rather than an instantaneous local invariant.

The record's frozen numbers used here:

| quantity | value | source |
|---|---|---|
| template | `S = 1/(1+(T/T*)^n)`, n = 0.7, T\* = 4.22e-26 s^-2 | TSS1 addendum 1 (both footings) |
| class bands (log10 SI) | ALT1's table, T = 2GM/r^3 | ALT1 RESULT |
| G2 gamma4 band | 1.1614-1.1814 | TSS1 RESULT (Arm A) |
| template gamma4 (canonical) | 1.1625 | TSS1 addendum 1 |
| DR4 per-bin S | 0.319, 0.162, 0.176, 0.170, 0.239, 0.384, 0.502 | TSS1 `bins_add1` RB/SB/BARE |
| S' at the Sun | 0.772 / 0.857 x Park | RGT1 RESULT |
| Pal 4 profile | Plummer, `a_m = s r_h,l`, s = 1 | PAL1 criteria; r_h = 23 pc (brief) |

The class keys in T\* units are the whole problem in one line:

```
SS     2.1e9 .. 3.3e13      (screened)
WB     3.5e-2 .. 5.8e2      (boosted; the DR4 bins live at 1.0 .. 10.4)
Pal 4  5.95e-4 .. 3.93e-3   (screened by G6's central reading)
dwarfs 3.7e-7 .. 2.2e-4     (boosted)
SPARC  3.0e-8 .. 3.5e-5     (boosted)
```

The template already leaves Pal 4 at S = 0.980-0.995 (boosted). To screen it at n = 0.7 the key
must be **67,473 T\***; at n = 1, **2,401 T\***; at n = 1.5, **179 T\***. That is the size of the
lift a memory key has to deliver.

## 2. The three-way squeeze (the structural result)

**2.1 The clock-flow advection is empty.** The first named option — a passive scalar advected with
the clock flow — cannot carry a history in a stationary system. With `u^mu` the khronon 4-velocity
and `sigma = T/T*`, the advected-relaxation equation is

```
u^mu d_mu psi = (sigma - psi)/tau ,      psi(x) = int_0^inf (ds/tau) e^{-s/tau} sigma(x(s)) ,
```

where `x(s)` runs back along the flow. In a static halo `u = N^{-1} d_t`, so the flow lines are
fixed spatial points: `u.d psi = 0` in steady state and **psi = sigma**. The clock flow is
hypersurface-orthogonal and does not orbit; it cannot average over a stellar orbit or a collapse.
Only the *matter* flow can. This is not a detail: it removes the first of the task's three named
options by construction, and it is why the live version is the matter-flow (or the running-max)
record.

**2.2 The internal tide is anchored by the Solar System.** At 1 AU the Sun's tide is
`7.9304e-14 s^-2 = 1.879e12 T*`. Nothing else in the five classes comes within nine orders of it.
Any key that screens the Solar System must therefore be large on the internal tide of a star
system — and that is the same quantity that the wide binaries carry.

**2.3 The wide binary is a lower bound on its own memory.** A bound pair of separation `a` survives
only if the external tide never exceeded its binding tide; and its own internal tide today is
`2GM/a^3`. For the 15-kAU, 1.5-Msun reference pair this is `3.5e-26 s^-2 = 0.83 T*`; the ALT1 band
runs from `0.035 T*` at 30 kAU to `582 T*` at 2 kAU. **Any monotone functional of the internal
tide keeps the binary at or above its present value**: a linear memory of a static orbit returns
`T`; an orbit average multiplies by `< (1-e^2)^(-3/2) >`; a running maximum multiplies by
`(1-e)^-3`. Pal 4, by contrast, has a *ceiling*: for the record's own Plummer profile,
`T(r) = 2GM/(r^2+a^2)^{3/2} <= 2GM/a^3`, and `2GM/a^3` is exactly the band's `T`. The numeric check
gives `max T / (2GM/a^3) = 0.999999985`. So **no memory of Pal 4's internal tide can exceed its
present band value**, while every memory of the binary's internal tide raises the binary. The sign
of the Pal 4-WB margin cannot change; the squeeze certified in `CLOSURE2026.lean` for instantaneous
screens survives the memory class.

**2.4 Therefore the only escape is a variable that is not the present internal tide** — density,
phase-space density, the collapse-scale tide at formation, or a collisional/N record. Section 5 tests each. Two of them put the binary *above*
Pal 4 (its separation is small, so its density and f_max are large); the collisional record is flat
on a 2-body pair but is a step in N; the formation compactness is the one that can lift Pal 4 above
the binary, and it is the conditional point of this lane.

## 3. The field equation and the action

Let `T = 2GM(<r)/r^3 + T_host` be the record's tidal key and `sigma = T/T*`. The screen is
`S(psi) = 1/(1+psi^n)` with `psi` in T\* units. Three realisations of the memory were derived and
checked.

**(a) Relaxation memory (the matter-flow / clock-flow scalar).**

```
u^mu d_mu psi + psi/tau = sigma          (first order along the flow)
G(omega) = 1/(i omega + 1/tau),   pole omega = i/tau,   Re G = tau/(1+omega^2 tau^2) >= 0
K(s) = e^{-s/tau}/tau,   int_0^inf K ds = 1
```

The propagator has a single pole in the upper half plane with residue +1: no ghost, a decaying
mode, and a passive response (`Re G >= 0`, no gain). The kernel is normalised, so a static class
returns its instantaneous value — the exact statement of §2.3. A Lagrange-multiplier completion
`S = int lambda [u.d psi + (psi-sigma)/tau]` has the two modes `-1/tau` and `+1/tau`: one grows.
So this realisation is **ghost-free but not a healthy fundamental action**; it is an open-system
(Feynman-Vernon) EFT with positive bath spectral weight. That is a real liability, and it is the
price of a genuinely dissipative memory.

**(b) Light mediator (the fundamental version).**

```
box(phi) - m^2 phi = -m^2 sigma ,     static: phi = sigma
K(s) = sin(m s)/m ,   int_0^inf K ds = 1/m^2 ,   step: phi(t) = 1 - cos(m t)
```

Two positive kinetic terms and `m^2 > 0`: residues +1, +1, **no ghost**; the step response is
bounded and oscillatory, no growth. The price is a fifth force: a light scalar coupled to
`T = grad^2 Phi` is a long-range force, and the screen needs an O(1) coupling in `T/T*` units.
A massless (or Hubble-range) mediator is Cassini-bound. The dissipative (a) version avoids this
because it has no propagating mode; the fundamental (b) version avoids the ghost but not the
fifth force. **Neither is a free lunch.**

**(c) Running maximum (the collapse record).**

```
S = int [ lambda (psi - sigma) + mu u.d psi ],   lambda, mu >= 0
KKT: psi >= sigma,  u.d psi >= 0,  lambda(psi-sigma)=0,  mu u.d psi=0  =>  psi = max sigma
```

The quadratic operator is zero (no kinetic term), so there is **no ghost and no propagating mode**;
the constraint surface is convex, so it is stable. The switch is a kink: `psi''` is a delta. For a
static system `psi` is constant, so the *present* `S'` is zero and the kink leaves no present-day
caustic. The kink is in the past record, not in today's field.

**(d) The screen's second variation and the mixing.** With `y = psi`,

```
S'  = -n y^(n-1)/(1+y^n)^2          (< 0 for all y > 0: monotone)
S'' =  n y^(n-2) [(n+1) y^n - (n-1)]/(1+y^n)^3
```

`S''` is positive everywhere for n < 1, and changes sign below `y = ((n-1)/(n+1))^(1/n)` for n > 1
(the same sign-changing structure TWA1 found). The mixing with the QUMOND field is *derivative*:
`sigma = grad^2 Phi/T*` carries two powers of k, so the correction to the F action is
`(S' W)^2 k^4 / K_psi` and vanishes at k -> 0 — **no long-wavelength tachyon**, and with a
stiffness `c_s^2 > 0`, `K_eff = c_s^2 + (S'W)^2 k^2/K_psi > 0` — no gradient instability. The
memory sector is healthy; the obstruction below is not a ghost.

## 4. The carrier's compulsory S' term is not cured

The key-variation term of the carrier is `-d_i d_j [ S'(Psi) W_Q dPsi/dH_ij ]` (RGT1). At the Sun
the present tide is `1.879e12 T*` and the formation tide is ~`1e-25 s^-2` (~`2 T*`): the record is
**saturated at the present tide**, so `dPsi/dH_ij = dT/dH_ij` and `S'(Psi) = S'(T)`. The S' term is
RGT1's, **0.772 / 0.857 x Park**, unchanged.

Can the threshold be raised to soften it? No: G2's band ceiling is 1.1814 and the template sits at
1.1625, so only 11.6 % of the excess is free. With `dS/S ~ n(1-S) dT*/T*` at `<S> = 0.279`, that is
`T*_key <= 1.19 T*`, and the S' term can rise by at most `1.19^n` = 1.13 (n = 0.7) / 1.17 (n = 0.9).
**G1 still fails**, at `1.43-1.66 x Park` once the template part is added. A memory key changes where
the screen switches on; it does not change how the carrier varies with the tide where the screen is
already saturated. That leg is RGT1's, and it stays.

## 5. The notch, model by model

All numbers are from `memkey_models.py` and `memkey_notch.py`; the class bands are ALT1's, the WB
data-level key is the DR4 bins' implied `T/T*` (1.0-10.4), and the screen is the sigmoid.

**M0 — instantaneous tide (reference).** Margins (screen_min - boost_max): Pal 4-WB **-5.99 dex**,
Pal 4-dwarfs +0.43, Pal 4-SPARC +1.23, SS-Pal 4 +11.73. No n works. This is TVS1's squeeze.

**M1 — linear memory of the tide.** A normalised causal kernel returns T for a static class; Pal 4,
the dwarfs, SPARC and the SS are static. The WB's memory is >= T. M0 or worse. **KILL.**

**M2 — orbit-average memory.** The key rises by `< (1-e^2)^(-3/2) >`. G2's edge allows a **1.34 %**
key rise. The numbers (bin-mean proxy for the pooled gamma):

| record | key x | mean S | gamma4 | word |
|---|---|---|---|---|
| e = 0.10 | 1.015 | 0.277 | 1.1614 | at/below the floor |
| e = 0.30 | 1.152 | 0.261 | 1.1520 | BELOW BAND |
| uniform e <= 0.9 | 2.294 | 0.183 | 1.107 | BELOW BAND |
| thermal e <= 0.9 | 2.588 | 0.172 | 1.100 | BELOW BAND |

Even e = 0.1 is over the **canonical** 1.34 % budget. On alt the headroom is larger (gamma4 1.2181
against the 1.1917 floor, 12.1 % of the excess), so e <= ~0.3 might survive there; but the
population mean (uniform or thermal, e <= 0.9: a 2.3-2.6x key rise) breaks both footings.
**KILL (G2).**

**M3 — running maximum (pericentre).** `(1-e)^-3`: e = 0.5 is 8x, e = 0.9 is 1000x. Worse than M2.
**KILL (G2).**

**M4 — phase-space-density memory.** Plummer `f_max = rho0/(2 pi sigma_3d^2)^(3/2)`:
Pal 4 `-29.69 .. -30.10`, WB `-22.82 .. -24.93` (log10 kg m^-3 (m/s)^-3). The **WB is 4.8-6.9 dex
above Pal 4**: the key screens the binary first. Margins: Pal 4-WB **-4.76 dex**. **KILL.**

**M5 — formation compactness (the only live one).** `Psi = max(T_now, T_form)` with
`T_form = T_h (r_h/r_form)^3`, Pal 4 `r_h = 23 pc`; the WB is taken flat (it formed at its present
separation, the record's population assumption), so its S values — and G2 — are unchanged. The
(otherwise free) galaxy formation radii must keep the dwarfs and SPARC below threshold; the derived
minima are **16.9-149 pc** (dwarfs) and **93-1806 pc** (SPARC) — the 1.8-kpc value is a
plausible high-z disk radius for the 3.6e11-Msun corner, and one value serves both classes,
so it is one more parameter.

Pal 4's lift is large:

| r_form (pc) | T_form/T\* | rho (Msun/pc^3) | n_min (data) |
|---|---|---|---|
| 0.022 | 6.8e5 .. 4.5e6 | 4.5e8 | 1.33 (SS) |
| 0.05 | 5.8e4 .. 3.8e5 | 3.8e7 | 0.90 (SS/WB) |
| 0.10 | 7.2e3 .. 4.8e4 | 4.8e6 | 1.19 (WB) |
| 0.20 | 905 .. 5.98e3 | 6.0e5 | 1.74 (WB) |
| 0.50 | 57.9 .. 383 | 3.8e4 | 4.54 (WB) |

The notch is produced with a **broad** transition: the required 0.02..0.98 width is
`3.38/n` = 3.76 dex at n = 0.9, 2.25 dex at n = 1.5. No sharp feature. But two caps pinch
`r_form` from both sides:

- the **wide binaries** require `Pal4_min >= 10^Delta x 10.4 T*` (how extended Pal 4 may be);
- the **Solar System** requires `Pal4_max <= Saturn's key / 10^Delta` (how compact Pal 4 may be;
  otherwise Pal 4 out-screens Saturn).

They cross at

```
Delta* = 3.7435 dex  ->  n* = 0.9029 ,  r_form* = 0.0501 pc ,  rho* = 3.80e7 Msun/pc^3
```

and the window opens only for `n > n*`. (The crossover exponent is independent of T\*_key: both
caps scale with it; `r_form*` scales as `(T*_key/T*)^(-1/3)`, so it moves by only 6 % across the
allowed threshold window.) **G2's pooled gamma allows n <= 0.9** (TSS1's scanned passing window is
0.7-0.9; this is a scanned cap, not an analytic inequality). The two windows touch at a point and do
not overlap. The formation-compactness memory is therefore *almost* a completion: a single
fine-tuned point at a Pal 4 birth density 9.7e7 times its present mean density (0.392 Msun/pc^3),
and even that point sits on the wrong side of G2's gamma cap.

The band-level relaxation (TVS1's S >= 0.98 on the whole ALT1 WB band, whose 2-kAU end is 582 T\*)
is stronger and fails earlier (it needs `r_form <= 0.157 pc` at n = 1.5, and that n is already above
the gamma cap). The data-level test above is the meaningful one; the ALT1 band's tight end is
already screened by the template (S = 0.0115 at 582 T\*), so it does not belong on the boost side.

## 6. Parameter count beyond the fitted template

| model | new parameters | count | verdict |
|---|---|---|---|
| M1 linear memory | tau | 1 | killed by G2 |
| M2 orbit memory | the e-record | 1 | killed by G2 |
| M3 running max | the same e-record | 1 | killed by G2 |
| M4 f_max | normalisation | 1 | killed by the ordering |
| **M5 formation** | **r_form,GC, r_form,gal** | **2** | **at budget; feasible only at the pinch point** |
| collisional record | coupling, normalisation, N cutoff | **3** | **over budget, and a step in N** |

The collisional/collapse record (the number of two-body relaxation times, or the accumulated
encounter history) is the only memory that is *flat* on a 2-body wide binary and large in a cluster:
`N_rel ~ 0.3-3` for Pal 4, `3e-6..3e-2` for the dwarfs, `<1e-4` for SPARC, and **zero** for a pair
(N < 10 is collisionless). It reorders correctly, but (i) it is a step in N (a sharp feature by
construction), (ii) the Solar System has no such record and needs the present-tide key as a second
key, and (iii) it costs three parameters. **Over budget.**

## 7. Verdict against the named lines

- **G2 (wide binaries).** A memory of the internal tide *reduces* the boost: even e = 0.1 breaks the
  canonical 1.34 % budget, and the population mean (2.3-2.6x) breaks both footings. The memory is
  only compatible with G2 if it is **flat on the wide binaries** — which a universal internal-tide
  functional is not. **G2 does not pass in the tidal-memory class.**
- **G6 (Pal 4).** The formation-compactness key *can* read Pal 4 Newtonian with a broad transition,
  but only at `r_form ~ 0.05 pc`, and the pinch point is just outside G2's exponent. **Conditional,
  not a pass.**
- **G1 (Cassini).** The S' term is RGT1's 0.772 / 0.857 x Park, unchanged (the Sun is saturated at
  the present tide), and the threshold cannot be raised to soften it. **G1 still fails.**
- **G10a (SPARC).** The galaxy formation radii needed to keep SPARC boosted are 93-1806 pc —
  plausible, but they are another fitted input, not a datum. **Not re-graded.**
- **G8 (health).** The memory sector itself is ghost-free in all three realisations (relaxation:
  passive, no ghost, but open-system; mediator: no ghost, fifth-force liability; ratchet: no ghost,
  kink). **Health is not the obstruction; the ordering is.**
- **G0b.** A running-max record of the clock's flow would be a natural home for rule 6's charge, but
  this lane did not derive the charge, and nothing here moves G0b.

**The exact line each result must beat.** G2: gamma4 `>= 1.1614` (the template is 1.1625, so the
boost cannot fall by more than 0.677 % of its excess). G6 (central reading): Pal 4's `Delta >=
13.48 / 14.98` under the unscreened law, i.e. the screen must be on inside `T <= 7.9e-29 s^-2`.
G1: Q2 `<= 5.2e-27` (Park), with the total at 1.43-1.66 x Park. G10a: rms `<= 0.0660` and the
outer boost kept.

**What would move it.** Three named measurements, none in hand: (i) a direct constraint on Pal 4's
birth compactness (a fossil structural or chemical indicator reaching `r_form <= 0.05 pc`);
(ii) a wide-binary formation-separation distribution showing that the DR4 pairs formed at their
present separations (the M5 flatness assumption); (iii) a carrier whose S' term is cancelled at the
Sun — SEF2's static-exact floor is the recorded candidate, and it is orthogonal to the key. Without
(i) and (ii) the formation class is **NOT EVALUABLE**, not a pass; (iii) is a separate lane.

## 8. Proven vs assumed

**Proven (analytic or numeric on committed inputs).**
- The clock-flow advection is trivial in a stationary system (`psi = sigma`), for any tau.
- A normalised causal kernel returns the instantaneous value for a static class; the Lorentzian
  kernel's integral is 1.
- The Plummer ceiling: `max_r T = 2GM/a^3`, equal to the band's `T` (numeric ratio 0.999999985).
- No power law `M^a r^b` separates the five classes with Pal 4 on the screened side: the LP's best
  margin is 0 (only the zero function), and every natural scaling is -6 to -9.6 dex on the
  Pal 4-WB margin.
- The relaxation propagator is passive and has one decaying pole; the Lagrange completion has one
  growing mode; the mediator is ghost-free with a bounded step; the ratchet is ghost-free.
- The S' term at the Sun is unchanged (saturation), and the G2 band caps `T*_key <= 1.19 T*`.
- The pinch point `n* = 0.9029`, `r_form* = 0.0501 pc`, `rho* = 3.80e7 Msun/pc^3`.

**Assumed.**
- Isotropic Plummer profiles for every class and `a = r_h` (PAL1's own model for Pal 4; for the
  others it is a stated assumption). A King-like concentrated formation would raise the peak tide
  at fixed `r_h` by `rho_c/rho_mean` (up to 1e2-1e3), relaxing `r_form` to ~0.1-0.3 pc; the Plummer
  choice is the conservative one, and it is the record's own.
- The ALT1 band rectangles as the class domains (the TVS1 convention); the DR4 bin keys as the
  data-level WB (from TSS1's RB/SB/BARE).
- The Kepler eccentricity distribution used in M2/M3 (uniform and thermal, e <= 0.9/0.95); the
  record's band table carries no e distribution. The conclusion (e >= 0.1 breaks G2) is
  distribution-independent.
- The formation radii in M5 are scanned, not read; the derived requirement is the output.
- The bin-mean S is a proxy for the pooled gamma (the exact TSS1 grader was not re-run; it needs
  the 716,117-pair population).

**Limits.**
- The memory key is a **system-level** quantity (like the record's own `T = 2GM/r_h^3`); a local
  field realisation needs an adaptive filter at the system's `r_h`, which no local action supplies.
  A fixed filter (e.g. 25 pc) smooths the collapse and loses the peak. This is the model's main
  structural liability: the *key* can be written per object, the *field* cannot be written locally.
- The WB's flatness in M5 is the record's population assumption (binaries formed at their present
  separation), not a datum. If wide binaries formed tight and widened, their memory rises and G2
  fails; that is a named falsifier.
- No Lean. The statements here are analytic plus numeric; none was formalised.
- The S' term was not re-run through CW1's solver; it is RGT1's number plus the saturation argument.

## 9. Files

| file | what it is |
|---|---|
| `memkey_common.py` | constants, ALT1 bands, the sigmoid, the kernel/Plummer helpers |
| `memkey_models.py` | the class arithmetic: template, G2 edge, Plummer ceiling, f_max, power-law LP, formation table, collisional record |
| `memkey_notch.py` | M0-M5, the pinch map, the Gaussian-notch theatre check, the parameter count |
| `memkey_action.py` | the three realisations, the ghost/stability algebra, the S' threshold argument |
| `memkey_numbers.py` | assembles `numbers.json` (107 entries, units and producing script each) |
| `memkey_models.json/.out`, `memkey_notch.json/.out`, `memkey_action.json/.out` | run outputs |
| `numbers.json` | every number with its unit, script and source |
| `models_run.log`, `notch_run.log`, `action_run.log` | run logs |

kappa = 1/2, 5.41, n and T* FITTED. Footings never pooled. Information only. **Adopts nothing.
Changes no gate word.**
