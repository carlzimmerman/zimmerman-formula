# NO-SELECTION

The count is not free: Newton, the first law and Friedmann all fix it, and it is not the count that gave kappa = 0.724. With the right count the horizon's
pull is cH, and both readings miss (kappa 2.894 or 5.789 canonical, 2.396 or 4.791 alt). The step from that pull to a galaxy law is a separate
assumption that allows every law and every a0 (`every_law_every_scale`), hence the word. The volume-law value cH/6 needs a varying volume, which
Newton's constant forbids in the argument it was taken from. kappa = 1/2 stays FITTED. Information only; adopts nothing. Not blind: the old values were known.

## 1. Which choices are fixed

Premises, their kind and the register rows that share them: `PREMISES.md`. nu = degrees of freedom per Planck area, e = energy of each in units of T.

| choice | fixed? | by what | Lean |
|---|---|---|---|
| e nu | **yes, 1/2** | Newton's pull for every mass and radius | `newton_fixes_count` |
| same | yes, 1/2 | Friedmann in de Sitter (script: also Schwarzschild's horizon) | `friedmann_fixes_count` |
| nu and e apart | yes, 1 and 1/2, **if** space expands at the published rate dV/dt = l_P^2 (N_surface - N_bulk) (Padmanabhan 1206.4916, a postulate there); otherwise only the product | Friedmann with any matter | `expansion_fixes_split` |
| entropy of the horizon | yes, A/4G | first law, Schwarzschild and de Sitter | `schwarzschild_first_law`, `deSitter_first_law` |
| may the volume vary? | **no** | Einstein's equation with the same G as the area term | `volume_must_be_fixed` |
| pull is a0 or a0/2 | only once a law is chosen | the "floor" law gives a0 = twice the horizon pull | `floor_law` |
| the law itself, and a0/cH | **no** | nothing | `every_law_every_scale` |

**The two counts are not rivals.** Entropy is A/4G, and equal sharing with 1/2 T each runs over A/G, four times the entropy. Both follow from E = 2 T S. The value cH/4 used the entropy as the
number of sharers and kept 1/2 T each. The same rule then gives Newton's pull with a quarter of the mass (`quarter_count_breaks_newton`).
Renaming G does not help: in terms of the measured G the pull is cH again.

## 2. Values

a0 = C c H with the de Sitter rate, unless "total H0" is written. Measured (SHO15, 95 %): 0.386 to 0.735 canonical, 0.320 to 0.608 alt.

| id | change | C | canonical | alt | status |
|---|---|---|---|---|---|
| H1 | count A, a0 = pull | 1 | 2.894 | 2.396 | MISS |
| H2 | count A/4 (K134, K412) | 1/4 | 0.724 | 0.599 | in range, but contradicts Newton |
| H3 | count A/4, a0 = twice the pull | 1/2 | 1.447 | 1.198 | same, and MISS |
| H4 | count A, a0 = twice the pull | 2 | 5.789 | 4.791 | MISS |
| V1 | elastic volume law | 1/6 | 0.482 | 0.399 | in range, rests on V4 to V8 |
| V2 | fixed volume | none | none | none | no a0 at all |
| B1 | K603, on record | | 0.691 | 0.572 | closed, section 6 |
| R2a | share only the energy above the floor | 2 | 5.789 | 4.791 | gives a law; MISS |
| R2b | R2a with count A/4, bare G | 8 | 23.16 | 19.16 | MISS |
| R2c | mass rho V instead of Komar | 1/2 | 1.447 | 1.198 | MISS |
| R2d | radius fixed instead of volume | 3/5 | 1.737 | 1.437 | MISS |
| R2e | H1 with total H0 | 1.208 | 3.497 | 2.894 | MISS |
| R2f | gravity of the moving horizon today | 0.923 | 2.671 | 2.211 | MISS |
| R2g | V1 with horizon count A | 1/24 | 0.121 | 0.100 | MISS; first law forbids it |
| R2h | V1 with total H0 (K561) | 0.201 | 0.583 | 0.482 | in range |
| R3a | 1D Debye sharing, cut-off at the horizon temperature | 6/pi^2 | 1.760 | 1.456 | MISS |
| R3b | same, cut-off at hbar H | 12/pi | 11.06 | 9.15 | MISS |
| R3c | sharp gap | none | none | none | pull never falls below cH; no such law |
| R3d | the adopted law as a sharing rule, scale = horizon temperature | 1 | 2.894 | 2.396 | MISS |
| R3e | same, scale free | free | free | free | the family |
| R3f | same rule on the horizon, Friedmann exact | none | none | none | no finite a0 |
| R3g | V1 with the paper's other removed volume (3/2 larger) | 1/4 | 0.724 | 0.599 | in range; shows the choice |
| R3h | V1 as derived, "at most" | up to 1/6 | up to 0.482 | up to 0.399 | a bound |

**Trials: 23 rows, 10 of them repeats of the record, 13 new.** All rows in range are repeats or land on an old value; none counts as a hit.
Two rows (R3g and H2) give the same number from unrelated steps, which shows how cheap such values are.

## 3. The law

1. Let the shared energy depend on the pull through any function F with F(g) = g at strong field. Newton's limit makes the count factor 1
   (`strong_field_fixes_count`). In terms of the measured G the count is gone from the whole law (`count_drops_out`). **So the count can never set a0.** All of a0 comes from F.
2. The original premises have F(g) = g. They give Newton and nothing else.
3. One extra premise, that only energy above the horizon's temperature is shared, with T = sqrt(g^2 + c^2H^2)/2 pi, gives g^2 = gN^2 + 2cH gN (`floor_law`).
   This is published: Milgrom 1999, and by sharing Klinkhamer and Kopp, 1104.2022, eq. 9: A0 = 2cH. The constant is fixed and 11.6 times that for kappa = 1/2. It is not x/(1+x): at the same a0 it is lower, by at most 0.063 dex near gN = 0.5 a0
   (`floor_law_below_adopted`), and its extra pull levels at a0/2 instead of a0.
4. **That premise cannot also hold on the horizon.** Friedmann from the same counting needs the full temperature; the floor must be zero there (`friedmann_needs_no_floor`). The authors
   treat the inner and outer screens as different, so this is a missing rule, not a refutation.
5. The adopted law is the sharing rule "energy per degree = T/2 x T/(T + T0)". It has a positive heat capacity, but nothing in the premises asks for it or sets T0.
   Used on the horizon too, at kappa = 1/2 it would raise the G of the expansion by 17 % (18 % at 0.533).

## 4. The volume law

- **K354's step contains an error.** Its ratio "volume change over area change = r/L" takes the volume change at fixed radius and the area change at fixed volume.
  Both at fixed radius give 3r/5L (`fixed_radius_ratio`). At fixed volume the ratio is zero (`volume_term_gone`).
- Vary the ball with any mixture t of fixed radius (0) and fixed volume (1). The balance is (t - 1)(1 + 2 G r s) = 0 times a positive number, so only t = 1 gives Einstein's
  equation with the G of the area entropy. One could redefine G instead, but the balance stays linear in the mass, so it cannot give sqrt(gN a0).
- The 6 therefore comes only from the elastic argument of 1611.02269: 6 = (d-2)(d-1)/(d-3) at d = 4. I read the derivation. It gives g = gN + sqrt(gN a0) for a point mass (`elastic_point_mass`), with four assumptions
  of its own: elastic response, entropy removed inside as at the horizon, "at most" replaced by "equals", V_M rather than V_M*.
- Against x/(1+x) at the same a0 it is higher by up to 0.097 dex, near gN = 2.3 a0, and its extra pull grows as sqrt(gN): 100 a0 at gN = 1e4 a0, 8e-8 m/s^2 at Saturn.
- Published objections: Hees, Famaey, Bertone 1702.04358 (planets rule out the formula, rotation curves only marginal); Dai and Stojkovic, JHEP 11 (2017) 007 (strain derivation not self-consistent) and
  1706.07854 (covariant version: de Sitter unstable); Yoon and Hwang 1909.01734 (assumes flat de Sitter; curves prefer a value about 30 % lower); Visser 1108.5240 (strong limits on any
  entropic force for a conservative one). The author himself notes failure in clusters by about a factor 3 and denies that it is a law of nature.

## 5. H(t) or dark energy

a0(z)/a0(0), flat, dark-energy share 0.685:

| version | z = 1 | z = 2 |
|---|---|---|
| sharing on the real horizon, T = H(t)/2 pi (also V1 with total H) | 1.79 | 3.03 |
| same with the moving horizon's surface gravity | 0.96 | 1.21 |
| event horizon c^2/R_E | 1.20 | 1.47 |
| de Sitter rate only (V1 as its author prefers) | 1.00 | 1.00 |
| adopted, constant dark energy | 1.00 | 1.00 |
| adopted, example w0 = -0.75, wa = -0.86 | 1.01 | 0.87 |

The premises do not choose. The expansion law uses H(t). But equal sharing holds on the horizon only in pure de Sitter: the ratio of bulk to surface degrees is 0.53 today, -0.18 at z = 1 and -0.39 at z = 2,
not 1. Read strictly, the premise holds only in the far future, which gives a constant. Following a varying dark-energy density is a further assumption in every version.

## 6. K603

Ghost confirmed in the literature: the self-accelerating branch has one at linear order for any brane tension, while the normal branch does not (Koyama 0709.2399; Charmousis, Gregory, Kaloper, Padilla hep-th/0604086). Reason for closing: unhealthy.

## 7. Suggested register reasons

- K134, K412: "the count A/4 contradicts Newton in the same rule; the right count gives cH, kappa 2.894 or 5.789".
- K354: "volume must be held fixed; the ratio r/L mixes two variations; the 6 is taken from the elastic argument".
- K603: "ghost on that branch".

## Limits

- One count for all surfaces is itself a premise. A theory in which the cosmic horizon counts differently from every other surface escapes section 1, and then has a free number.
- "Not found" rests on the register and on the papers cited; Milgrom 1999, Padmanabhan 1003.5665 and Verlinde 1001.0785 are cited from the record, not reopened. The two Dai and Stojkovic
  papers, Yoon and Hwang, and both K603 papers were read as abstracts or search extracts only; Visser and Hees et al. as abstracts.
- Not in Lean: the ball's area and volume expansions, the matter term, the reduction of the expansion law to the linear form used, the elastic derivation (its end formula is a hypothesis), the Debye limit, section 5.
- Lean certifies that conclusions follow from premises, not the premises.

## Files

`PREMISES.md`, `CANDIDATES.md`, `CANDIDATES_R2.md`, `DEPARTURES.md`. `SHO29.lean`, `compile.txt`: exit 0, 18 theorems, axioms propext, Classical.choice, Quot.sound only.
`SHO29_MUTATE.lean`, `compile_MUTATE.txt`: exit 1, each of the 18 altered copies fails on its own. `sho29.py`, `sho29.out`: 19 of 19, exit 0; `sho29_MUTATE.out`: 4 checks fail, exit 1.
