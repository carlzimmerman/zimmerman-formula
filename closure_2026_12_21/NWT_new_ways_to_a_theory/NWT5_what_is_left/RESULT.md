# NWT5 RESULT (round two): what the record still allows

**CORRECTION. Round one said every combination with no known fail needs a cold component "of a kind nobody has built", and that no
lane had built any of its five suggestions. Both were wrong. The premise table had missed most of the November lanes, which built
such components and saw them fail. It had also missed a graded result that removes one of the five.**

**Corrected headline: a great deal is still allowed, almost all of it because nobody has computed it, and nothing on the list is a
theory that works. Most ways to get the cold component out of galaxies have been built and failed somewhere. What is left is short:
a leak switched by acceleration, by expansion or by a density band, a leak beside a constant stiffness, a separate cold field
switched by a count of streams, or the clock's own charge in a density band.**

2026-12-21. Information only; adopts nothing. Rules: `CANDIDATES.md` (cd2962ca6e), `AMENDMENT_A1.md` (d172ac8a19). Rows with file and line:
`PREMISES.tsv`. Runs: `nwt5.out`, `nwt5_MUTATE.out` (exit 1). Round one is kept in the `_ROUND1` files. An "open" gate means unknown, not passed.

## Old and new counts (22,727 combinations; `compare_rounds.out`)

| | theorems only, round 1 -> 2 | with graded members, round 1 -> 2 | the same, MUTATE |
|---|---|---|---|
| crossed out | 2,968 -> 2,968 | 12,010 -> 12,592 | 11,134 -> 12,154 |
| still standing | 19,759 -> 19,759 | 10,717 -> 10,135 | 11,593 -> 10,573 |
| no gate forced to fail | 12,965 -> 12,965 | **2,132 -> 784** | 2,484 -> 850 |
| 3 or fewer forced fails (form B has 4) | 19,398 -> 19,398 | 9,456 -> 8,635 | 10,541 -> 9,301 |

The table has 88 rows, 17 of them new (S38 to S54). All 17 are graded members, not theorems, so the first column cannot move. The second
column lets one member's failure stand for its whole cell. That is wider than the sources allow, so it is pessimistic and **not** a closure.
Cell counts depend on how finely the choices are cut; they are not odds.

**Controls hold.** Form B survives with exactly its four fails (G0b, G2, G10c, G11a); LCDM with its own (G2, G7, G10c, G11a).

## What the 784 have in common

| cold component | combinations | what the record has |
|---|---|---|
| leak switched by acceleration, or by expansion | 150 each | no leak built. SET1 graded a component settling to a local-field pressure in place of the law: fails SPARC |
| leak switched by a density band | 150 | no leak built; a band as plain stiffness fails clusters (MC1) |
| leak with no switch, beside a constant stiffness | 150 | no leak built; the constant stiffness alone is closed (T14) |
| a separate cold field switched by a count of streams | 114 | not built. The count was tried on the clock's charge (CSK1, CPF1, CKC1), on the law (WL1) and as an outlet (NOGO1's list) |
| the clock's own charge, stiff in a density band | 70 | not graded; HSX3 left a separate field with a band NOT EVALUABLE |

All 784 are one kind of theory: extra gravity, not changed inertia. They survive because these switches have no row, not because anything passed.
Part of this is built in: the row on the ultra-diffuse discs (S33) is not applied to leaks, counts, times and bands, which are not on its source's list.

**Built and failed, now in the table:** uniform decay (LD1, CMB lensing); conversion by own or cold-gas density (SS1, BG1, clusters);
conversion by halo depth (SS2, SS1-H, SS1-I, clusters; SS3, Bullet); a kick at release (CK1, fast spirals); outlets at stream crossing (NOGO1's list);
late heating (CE2, SS4, clusters); a depth-switched smoothing length (PJ1, clusters, growth, forest); a count carried by the clock itself (CKC1);
a density band as stiffness (MC1, clusters); memory along the clock's flow (FA3, growth); settling to a local-field pressure (SET1, SPARC).

## The new top five

Frozen order: fewest forced fails, then fewest added numbers, then most gates met. None has a forced fail, and none is attractive. Form B
uses 5 numbers on the same count. Each needs one of the unbuilt cold components above as well (cheapest: the separate field switched by a stream count).

| | theory | numbers | the one computation that decides it | has a lane built it? (keyword search, `grep_top.out`) |
|---|---|---|---|---|
| 1 | Three-potential gravity (TRIMOND type) | 5 | Fix the galaxy law, then solve the Sun and a wide binary in the same Galactic field: Saturn tide under 5.2e-27 s^-2 with the binary boost in the band? | No, outside this swing. Named only: ARA3 `LOCK_ESCAPES.md`, `REFEREE_ARA2.md`. A cousin, generalised QUMOND with a tidal switch, was built (KT40, GQS1) and is unstable in cold sheets. NWT6 has opened it; its results were not used |
| 2 | Nonlocal gravity with a preferred rest frame, reading ordinary matter only | 5 | Rerun NLW1's step (ii) with the inverse operator in the local rest frame: is the law still there today and at z = 0.5? | This version no: listed as open by FPP2 and FQ1. **A relative yes:** memory along the clock's flow (FA3) failed growth. NLX1 (no rest frame) is dead |
| 3 | Berwald-Finsler geometry | 5 | Derive light bending from its field equation: does lensing mass equal dynamical mass? | No. Three files name it; FPP2 says "not covered". Only the Randers type was tested |
| 4 | One-field law reading ordinary matter only, with a field-switched length | 6 | A cold field stiffened by a stream count, on SPARC, KiDS and X-COP: is the pull still counted twice? | The law part **yes** (SHO25 model A). With its own cold field, HSX3 tried an acceleration key, density, band and dust: four NO-GO, one undecided. A count key no |
| 5 | Split field with two free functions | 6 | One function of two arguments, convex everywhere, giving the galaxy law and the binary band? The band would be an input, not a prediction | No ("not in the record", `LOCK_ESCAPES.md`). **Its one-function version was built** (ARA3 isotropic external field) and fails wide binaries |

**Number 4 carries a known problem.** At the Sun's measured field no near length passes (HSX `SYNTHESIS.md`:80-82); round one passed it over for
that. It returns only because the changed-inertia entry fell. It meets 4 gates in the table; the others meet none, or one.

**Dropped from round one: changed inertia for matter plus a separate field for light.** If gravitational waves do not feel the light field, light from
GW170817 arrives 3.5e7 s (alt 3.9e7) late against 1.7 s measured (S54, from DEC1). A version whose gravitational waves share that field is not covered.

Still passed over by judgement, not by a row: the vector and superfluid cells with a sharp transition (4 numbers). Their weak limit is the
one-field law whose sharp version fails binaries and Pal 4, and the superfluid fails G7, G10c and G11a on RVL1's card.

## The heaviest premises (pessimistic run)

Weight = combinations that return if the row is dropped, plus those that enter the short list.

| row | weight | what it says | how solid |
|---|---|---|---|
| S26 | 7,236 | charge made by the vacuum has the wrong shape and price | exact for a vacuum payer; its weight comes from one choice crossed with every key |
| S14 | 4,288 | a law wave slower than light would drain cosmic rays | strong numerically, found after the run; escaped by a coupling cut off below about a TeV |
| T14 | 1,024 | no single constant stiffness | solid |
| S54 | 876 | light would lag gravitational waves | large margin; computed for a disformal light cone, not for changed inertia itself |
| T01, T02 | 732 each | no time-local action, no single fixed kernel, for changed inertia | published theorem; structural argument |
| S33 | 730 | nothing on the tested list separates ultra-diffuse discs from spirals | data; changes the card of 3,256 combinations, the most of any row |
| S08, S09, S10 | 538 each | nonlocal and f(Q) members lose the law or weaken gravity | S08 is the softest here (post hoc, quarantined lane) |

Nine rows change nothing if dropped alone (S22, S39 to S44, S47, S48); all but S22 are leaks or late heating where two or more lanes agree.
The contested ultraviolet premise would remove 861 more; it is in neither run.

## Lanes read that add no row

- **Same cell as a row already there:** CK3, TK1, AKD1, SMF1, WV1, KR1, KR2, KD1, SLR1, SLR2a/b, CPF1, SNK1, QX27, QX28, QX29, and the outlet lanes DSW1,
  STP1, RAD1, SHK1 to SHK4 (one row, S46).
- **No verdict, partial, or fragile as frozen:** SS5, CK4, AK1, VSH1, QX7, NED2, CSK1, FMC1 to FMC6. CK2 found no term that gives CK1's kick.
- **Particle relics, already covered:** HC1, WM1, EW4.
- **Off the eight choices** (a host property, or a switch on the law itself): SRH1, QX6, QX12, QX13, QX22 to QX25, SK1, SQ1, TS1, BI1, WD1, TDK1, WL1.
- **Not found:** no folder named SLR3 or PDL1 exists in the November closure folders.

## Limits

- Second blind reader, 12 new and 8 old rows: 11 MATCH, 9 TOO WIDE, 0 WRONG. All nine were reworded; no graded fail was reversed. S50 and S54 were
  changed or added after that and not reread blind.
  Of the 71 theorem and member rows, 31 have never been read by a second reader; the author reread them. At this rate about a dozen may be a little wide.
- S54 and the narrowing of S50 came after the list had been seen (`DEPARTURES.md` D9, D10).
- "Never built" rests on a keyword search of *.md files. A lane that used other words, or left no note, would be missed.
- "Met" gates were met by different theories under different settings and cannot be added up into a pass.
- No Lean was written and no physics computed. kappa stays an input in every combination.

NWT; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
