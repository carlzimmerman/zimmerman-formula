# SYN4 CANDIDATES: which working parts fit in one theory (committed alone, before any script)

Spec: `../FROZEN_CRITERIA.md` (99b687b7d8), row SYN4. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical / alt, graded side by side, never pooled. **A set without a recorded conflict is "not known to fail". It is never a pass.**
Not blind: every source below was read before this file was written, so the outcome is expected, not predicted.

## 1. Parts

Slots: a theory holds at most one LAW, one CLOCK rule and one COLD carrier. ADD-ONS are free, but some need another part.

| id | slot | part | source lane | review |
|---|---|---|---|---|
| FB | law + clock + cold | form B as on the card: the law on a clock that carries the cold share as its own charge (control) | card | card |
| MAT | law | model A's law without its screen: reads ALL mass, on the clock's lapse (SHO25 / SHO30 / NWT3 E4) | SHO30, NWT3 | SHO31 for the static part |
| A9 | law | NWT9's action: law reads baryons only, cold on its own lapse, with NWT26's range term, n 6 to 10 | NWT9, NWT26 | NWT9 reviewed; NWT26 not |
| T3N | law | nonlocal law on the preferred slice, reach 2 to 3 Mpc | NWT8 | no |
| TRI | law | three-potential law, reads all mass | NWT6 | reviewed |
| RND | law | round relation with the settling cloud | SHO39 | running |
| HBI | law | inertia formula | HBI1 | audited |
| LAM | clock | -lambda K^2 with lambda 9.2e-4 to 1.3e-3 | SHO30, NWT26 | NWT26R running |
| PIC | clock | the leaf condition put on the momentum: no clock wave at all | NWT3 | no |
| GEO | clock + cold | free geometric clock: general relativity plus a cold leftover | NWT23 | no |
| CFREE | cold | separate ordinary cold component | DCS1 | record |
| CWALL | cold | separate cold component that cannot pass 60 to 70 rho_crit | NWT7 | no |
| CPROF | cold | separate cold component in NWT14's fitted profile (A if the law reads all mass, B if baryons only) | NWT14 | no |
| LIQ | add-on, needs CWALL | the liquid as cause of the wall, with a field that removes heat | NWT4 | reviewed |
| SCR | add-on, needs LAM, PIC or STB | model A's two-variable screen | SHO25, SHO31 | reviewed |
| STB | add-on, needs FB | steep high-pass stabiliser for a clock-borne charge | HSX2 | HSX only |
| MBF | add-on, needs FB | a body that carries its gathered charge keeps its law | MBF1 | MBF2 running |
| IN16 | add-on, needs FB | one input for 5.41, handed to the clock per baryon | NWT16 | reviewed |
| SWI | add-on | constant switch between 253/266 and 405/425 km/s | FLP1, CCF1 | no |

LAW parts A9 and MAT need a CLOCK. A set is COMPLETE if it has a law and a cold carrier (and a clock if its law needs one).
Not parts, because the lane found nothing that works: NWT1, 2, 10, 11, 12, 13, 15, 17, 18, 19, 21, 22, 24, 25, NXI1, and NWT4's plain drop. RUNNING, not
used as results: NWT20, NWT26R (blind step only), NWT27, NWT28, NWT29, MBF2, SHO39, the other SYN lanes, GAP1. NWT14 is used, marked UNREVIEWED.

## 2. Conflict rule

- **HARD**: a source, with file and line, says the two need incompatible things. It excludes the pair. The row carries the scope in which the source says it.
- **GATE**: the pair was graded together and a gate word failed. It does not exclude; the gate is marked LOST.
- **SCOPED OUT**: a source states a conflict, but its scope does not cover this pair. Listed with the reason; not used.
- **DERIVED**: my own argument, marked so, not a record statement. It excludes, and the run is repeated without the derived rows.
- The script checks that every quoted phrase stands on the cited line, and stops if it does not.

## 3. Gate and ranking rule

Gate words come from `GATES.tsv`, one row per graded combination: HELD, LOST, OPEN. For each gate the script takes the rows whose combination lies inside
the set and keeps those not contained in a larger such combination; LOST wins over OPEN over HELD. No row = OPEN. Rows carried from a neighbour theory are
marked CARRIED. HELD means "would hold if every stated condition held". G13a is never HELD (NWT15: unclear for any theory), G10c, G15, G16 cannot be held today.
Ranking of complete maximal sets: most HELD on the worse footing, then on the better one, then fewest LOST, then fewest fitted numbers, then fewest unreviewed parts.
Sets that differ only in add-ons that change no gate are listed once. The five best with different law, clock or cold carrier get a deciding computation.

## 4. Controls and MUTATE

Control: {FB} alone must return LOST = G0b, G2, G10c, G11a exactly and HELD = the card's nine passes. This tests the bookkeeping, not form B. SHO30 (MAT, LAM, SCR, CFREE) must
lose G11a, G13a and G14. `MUTATE=1` drops the HARD conflict FB with LAM: the list must change, exit 1.

## 5. Hidden conflicts to work out by hand for the best two sets

The same clock asked for two things; the cold part counted twice; growth within 2 per cent; health in deep wells; a cap before z about 5. Numbers from stored
lane values only.

## 6. Expected

Best set: A9 with SCR, a leaf rule and a separate cold carrier. Expected leaf rule PIC (0.6) rather than LAM. HELD 8 or 9, no more than form B's nine: 0.8. G11a is LOST on
canonical for every complete baryon-only set: 0.95. A set that holds 12 on both footings: 0.03. If PIC with A9 comes first, I expect it was never computed (0.8), because NWT3 closed
baryon-only laws on G4 with a second metric that also bends space, and NWT9's second metric changes only the cold part's lapse.

Termination line: SYN; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
