# NWT5: the choices, their values and the encoding rules (frozen before any solver run)

2026-12-21. Parent: `../FROZEN_CRITERIA.md`, which outranks this file. Information only; adopts nothing; moves no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings (canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled.
A theory here is a tuple of eight choices. No physics is computed; the lane only combines what the record already says.

**Not blind.** The author read the record's no-go files before writing this and already suspected open cells: a split field
with two free functions, three-potential models, Berwald-Finsler geometry, a law field with no wave, a cold field stiff in a
density band, a clock-borne steep high-pass stabiliser, a count key, an open system with an outlet, a preferred-frame
nonlocal law, and inertia for matter plus a field for light. No solver was written or run and no count made before this file.
Prior art: `closure_2026_12_07/FPP1_first_principles_phase0/FPP1_AXIOM_MATRIX.md` (five axes, by hand).

## 1. The choices

| axis | value | plain meaning |
|---|---|---|
| PULL (what gives the extra pull) | MG | the field equation of gravity is changed; matter and light feel one metric |
| | MI | inertia is changed; the metric is sourced by baryons only |
| | MIL | inertia is changed for matter, and a separate field is added for light |
| | MIX | a one-parameter mix of MG and MI |
| | HALO | gravity is general relativity; the law is the settled profile of a component that gathers around baryons |
| | NONE | no law; general relativity plus baryons plus (maybe) a cold component |
| FIELD (static structure; MG) | AQ | one potential, one equation (AQUAL or QUMOND type, filtered or not) |
| | SPLIT | an isotropic split field with two free functions |
| | TRI | three potentials (TRIMOND type) |
| | VEC | scalar plus vector (AeST, TeVeS type) |
| | BIM | two metrics |
| | NLR / NLP / NLC | nonlocal: Ricci type covariant / with a preferred rest frame / Weyl type |
| | FQ / PAL | f(Q) non-metricity / Palatini f(R) |
| | FINS / FINB | Finsler with one shared cone or Randers / Berwald type |
| | RESP | exact Einstein equations plus a response tensor that is not from an action |
| | PHON | a phonon force in a superfluid |
| FIELD (MI, MIL, MIX) | LOC / FIXK / STATEK | local in time / one fixed memory kernel / a kernel that depends on the state |
| FRAME (time structure of the law's field) | LI | Lorentz invariant, no preferred frame |
| | SUBU | preferred frame, its wave slower than light, no low cut-off of the coupling |
| | SUBC | the same, coupling cut off below about a TeV |
| | SUP | preferred frame, answer faster than light or instantaneous on each slice, clock still dynamical (form B) |
| | NOWAVE | preferred frame, a pure constraint: the law's field has no wave of its own |
| SCREEN (how the Solar System is kept Newtonian) | NO | nothing added |
| | SHARP | a sharper transition function instead of the simple law |
| | LENS / LENL | one fixed length below about 0.1 pc / of about 22 pc or more (form B) |
| | SELF | a second field screened around each mass (Galileon, k-mouflage) |
| | FLD | a length that is switched by the external field |
| | MOT | motion through the medium switches the law off |
| COLD (the cold component) | N | none |
| | SEP | a field of its own, coupled to the metric |
| | CLK | the clock's own conserved charge (form B) |
| | CRE | charge made by the vacuum |
| | OPN | an open system: the component can lose energy or charge to something else |
| | PART | a particle species |
| SRC (what the law reads) | TOT / BAR | all gravitating mass / baryons only |
| KEY (what tells the cold component where to stay out or stay in) | DUST | nothing: it clusters like dust |
| | RULE | placed by hand (rule 6) |
| | CONK | one constant stiffness |
| | ACC / EXP / DEN / DEP | stiffness keyed on acceleration / expansion / a one-valued function of local density / potential depth |
| | BAND | stiff only in a band of its own density |
| | TIME | keyed on clock time only |
| | CNT | keyed on a count (number of streams or a conserved number) |
| STAB (stabiliser of a field-switched screen on a clock) | 0 / LAM / HP | none / constant lambda K^2 / a steep high-pass term |

**Which tuples are written down (well-formed), nothing else is dropped.**
- W1. HALO, NONE: FIELD, SCREEN, SRC are "-". NONE and COLD = N is plain general relativity and is kept.
- W2. MI, MIL, MIX: FIELD is LOC, FIXK or STATEK; SCREEN is NO, SHARP or MOT; FRAME is LI or SUP.
- W3. MG: FIELD is one of the 14 MG values, any SCREEN. FRAME: VEC and NLP need a preferred frame; NLR, NLC, FQ, PAL, FINS,
  FINB, RESP are LI; BIM and PHON are LI; AQ, SPLIT, TRI may take any FRAME.
- W4. COLD = N: SRC and KEY are "-". HALO needs COLD other than N.
- W5. COLD = CLK needs a preferred frame with a dynamical clock (SUBU, SUBC or SUP). HALO and NONE: FRAME is LI, or SUP if
  COLD = CLK.
- W6. COLD = PART has KEY = DUST; COLD = CRE and COLD = OPN and SEP and CLK take every KEY.
- W7. STAB is "-" unless PULL = MG, SCREEN = FLD and FRAME is not LI and not NOWAVE; then 0, LAM or HP.

The transition function other than SHARP, and the value of kappa, are not axes: kappa is an input everywhere (SHO).

## 2. How a recorded result enters

One row in `PREMISES.tsv`: id, kind, type, plain statement, scope as the source states it, file:line, condition, effect.
The condition is a conjunction of "axis in {values}". The effect is one of
- **X**: no theory of this cell can exist or carry the law at all (inconsistent, no action, ghost, cannot give the law);
- **F gate, gate...**: every theory of this cell fails these gates;
- **M gate, gate...**: a member of this cell was shown to meet these gates (a possibility, never a proof; used only to
  separate "open, never computed" from "open, one member meets it", and to break ties).

Types:
- **T** (theorem): the source proves it for the class, possibly with a measured bound as a hypothesis, or it follows from the
  definition of the choice and the gate's own text. Used in run A and run B.
- **S** (member sense): the source graded one or several constructions, a menu, or a conditional class. Run B only. In run B
  the graded members' word is taken for the whole cell. That is wider than the source allows. So run B's list is
  the PESSIMISTIC list: "not even a built member failed". It is never a closure. The condition is still written as narrowly as the
  axes permit.
- **C** (a rule of Carl's): reported in its own column. The no-particle gate G7 is the only one. Used in both runs.
- **U** (premise P-AADNR about the ultraviolet completion): in neither run; its effect is reported as a side count.

Encoding rules: the narrower reading when in doubt. Nothing on the record's retraction list is encoded. SHO8 is refuted and not
used. A result shown on one footing only is not encoded as F (it is named in the scope column). Post hoc or fragile
results are at most S. An effect F on a gate is written only if the source or the gate text names that gate or its data.
The 17 gates are those of `SHO16_review_gates/CLAUSES.md` (G0b, G1-G9, G10c with G10a as its sub-row, G11a, G12, G13a, G14, G15, G16).
A fail of the sub-row G10a counts as a fail of G10.

## 3. What is counted

For each run and each well-formed tuple: EXCLUDED if any X row applies; otherwise it SURVIVES, with its set of forced-fail
gates and its set of open gates. The number of survivors is printed by number of forced fails. The **short list** is the
survivors with fewer forced fails than form B has (three or fewer). "No forced fail" often means "nobody computed it"; that is said
beside every such cell.

**Controls** (a failure stops the lane): in run B form B = (MG, AQ, SUP, LENL, CLK, TOT, RULE, -) survives with exactly
{G0b, G2, G10, G11}; LCDM = (NONE, -, LI, -, PART, -, DUST, -) survives with exactly {G2, G7, G10, G11}, its recorded fails
(RVL1 with LFX1's fragile G13 pass). In run A both survive with subsets of those sets.

**Leave-one-out.** Each T, S and C row is dropped in turn in run B (and each T, C row in run A). Weight = number of cells that
become not excluded, plus number of cells that enter the short list. Ties: number of cells whose forced-fail set changes.

**Ranking for real lanes.** Run B survivors not already built. Order: fewest forced fails, then fewest added numbers, then most
gates met by a member (M rows). One cell per (PULL, FIELD, COLD, KEY) group, at most five; a cell that differs from a better one
only in a choice nobody can test is not listed twice. A lane needs a named deciding computation or the cell is dropped with the reason.
Added numbers: law 1 (a0); any cold component 1; SHARP, LENS, LENL, SELF, MOT 1; FLD 3; SPLIT 2; TRI 1; NLR, NLP, FQ, FINB,
RESP 1; MIL 1; MIX 1; STATEK 1; CONK, ACC, EXP, DEN, DEP, TIME, CNT 1; BAND 2; RULE 1; LAM 1; HP 2; SUBC, SUP 1 (a low cut-off
scale); OPN, CRE 1 (a rate).

**MUTATE.** (a) the heaviest T row is dropped, (b) the X row on local modified inertia is flipped into an M row. The survivor counts and
the list must change and the script must exit 1; output to `nwt5_MUTATE.out` / `.json`.

**Blind reader.** 20 rows drawn with a fixed seed (20261221) from the T and S rows; the reader sees the plain statement, the scope and
the source file, not the condition or effect, and says MATCH, TOO WIDE or WRONG. Fixes go into `DEPARTURES.md`, then the
solver is rerun.

NWT; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
