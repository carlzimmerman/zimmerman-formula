# SYN4 RESULT: which working parts fit in one theory

**The best join on record, which nobody has computed: NWT9's baryon-only law with NWT26's shrinking reach, on NWT3's instant clock instead of a clock with its own wave,
with model A's screen and a separate cold component.** It is not known to fail as an action. It is **not a pass**. As a whole theory it holds 8 gates of 17 on both footings if
every condition holds, one fewer than form B's 9 on the card, and it still loses G11a with every cold component that has been graded, except one fitted profile on alt.
No set holds 12 as graded today. No complete theory was found.

> **ADDED LATER the same day (NWT28, reviewed as NWT28R, 326defaa8b).** Every set below with a law that reads baryons only, a reach past about 60 kpc and a cold part that gathers normally should carry one more fail. Counting puts about 25 M_b of cold
> around a 6e10 Msun galaxy, and with the law on top the rotation and outer lensing rows (G10a, G11a) miss widely. That includes the best join. The frozen words of NWT28 are BETWEEN (canonical) and BUDGET TOO LARGE (alt); the canonical one escapes only
> because nine errors are stacked one way. The count "8 gates of 17" below was made with 6.41 M_b and is too high for this set. A law of short reach is not covered (NWT31).

UNREVIEWED. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt, never pooled.
"Held" always means "would hold if every stated condition held".

## In plain words

Several lanes each solved one problem and left another. Two of them fit together better than either lane knew. NWT9 made the extra pull listen to ordinary matter only, but its
clock has a wave of its own: that wave speeds up growth, loses fast bodies, resonates, and may go wrong inside clusters. NWT3 built a clock without a wave, but its extra
pull listened to all mass, and structure grew five times too fast. Put NWT9's law on NWT3's clock and each cures the other's fault, on paper. NWT3 had closed "ordinary matter
only" because light and gravitational waves would travel at different speeds. That holds for its own construction, where a second geometry carries matter and light. In
NWT9 the second geometry carries only the cold part, so the argument does not reach it.

What the join does not cure is the cold component. Nobody knows why it would sit around galaxies the way the lensing data ask.

## The best five sets (of 40 complete ones, `SETS.tsv`)

SCR is in all of them. The switch (SWI) can be added to any and changes no gate.

| rank | law | clock | cold component | held | lost | open | fitted beyond kappa, 5.41, L* |
|---|---|---|---|---|---|---|---|
| 1 | baryons only (A9) | instant (PIC) | NWT14's profile | 8 / 9 | G10c, G11a / G10c | G0b G7 G8 G12 G13a G15 G16 | 6 + 28 for the profile |
| 2 | baryons only | with its own wave (LAM) | NWT14's profile | 8 / 9 | the same | the same | 7 + 28 |
| 3 | baryons only | instant | capped at 60 to 70 rho_crit, liquid as cause | 8 / 8 | G10c, G11a | the same | 8 |
| 4 | baryons only | with its own wave | the same | 8 / 8 | G10c, G11a | the same | 9 |
| 5 | all mass (MAT) | instant | NWT14's profile A | 8 / 8 | G10c, G14 | the same | 4 + 28 |
| 7, beside | form B | its own | its own, with stabiliser, screen and carried charge | 8 / 8 | G0b, G10c, G11a | G8 G12 G13a G14 G15 G16 | 6 |

- Held in ranks 1 to 4: G1, G2, G3, G4, G5, G6, G9, G14. In rank 5, G11a in place of G14.
- **Ranks 1 and 2 are a target, not a theory.** Their profile is fitted with about 28 numbers, passes G11a on alt by 0.14, and fails the second lensing stack.
- G2 is held only if the Galactic field is read at 1.778 to 1.90 (1e-10 m/s^2). At the measured 2.32 no length passes (HSX).
- Form B's G7, G8 and G0b differ from "open" partly because the new sets were never graded there. If all three came out well, ranks 1 to 4 would hold 11, rank 1 on alt 12.
- The set scores rest on carried rows: model A's screen was computed on its own clock, not on the instant one.
- T3N, TRI, HBI and RND sets hold 3 or fewer. TRI fails the planets, HBI fails by its own mechanism, and no gate reads RND.

## The one computation that would decide each

Times are mine, for one agent session; reviews extra.

| set | computation | already done? | work |
|---|---|---|---|
| **1 and 3, the shared core** | Write NWT9's action with NWT3's condition on the momentum. Count its modes on an uneven background **with cold matter on its own lapse**; then growth and the static galaxy from the same equations. A third mode, or a lapse equation without a solution, ends it | **No.** NWT3 counted E2 and E4 only, with one metric or with matter and light on the second. Searched: gauge-fixed, VCDM, minimally modified, instantaneous, own lapse | about half an hour, reusing NWT3's lattice count |
| 1, its cold part | one profile on both lens stacks and Li et al. | **RUNNING: NWT29** | - |
| 2 and 4 | the static well of a real cluster with the clock's K free to respond, and its waves | **RUNNING: NWT26R** has a script for it; not used here | - |
| 3 and 4, their cold part | whether the cold part's natural amount fits at all | **RUNNING: NWT28**. After it, if it survives: a liquid with a finite drop sitting in Newton's wells only, on rotation, lensing, all G13a keys and X-COP. NWT4 excludes that case from its own scope | about 20 minutes with NWT7's harness |
| 5 | growth with an all-mass law and the shrinking reach | **Done here: it fails**, below | a blind repeat, minutes |
| 7 | form B's moving body with screen and stabiliser in place | No: MBF1 leaves the filter out; MBF's criteria (line 79) plan it if the law survives motion, and MBF2 is running | hours; needs a new static solution first |

## Hidden conflicts worked out (`syn4_algebra.py`, exit 0)

**1. One clock, two demands.** MBF1 needs a clock whose charge flows and lambda = 0. NWT9 needs a clock with the same expansion everywhere. They cannot be the same field with lambda K^2
(SHO30, MBF1). With the instant clock they clash as well, by my own argument: the condition removes the clock's momentum, which is where form B keeps its cold share.
So form B's good moving-body result cannot be lent to the baryon-only sets. They do not need it: with the instant clock the law holds in motion.

**2. Deep wells.** The range term makes long waves lose their restoring force where n(n+1)/2 e eta^2 passes a limit. With the free clock the limit is lambda, 9.2e-4. With the
momentum fixed, K keeps general relativity's own stiffness and the limit is **2/3**.

| place, n = 10 | value | free clock | instant clock |
|---|---|---|---|
| cluster, z 1 | 0.023 / 0.027 | 25 / 29 times over | 29 / 25 times under |
| galaxy, z 2.5 | 0.008 / 0.010 | 9 / 11 over | 79 / 67 under |
| cluster, z 2.5 | 0.20 / 0.24 | 217 / 261 over | 3 / 3 under |

The 2/3 is a half-page argument for a frozen background, not a health proof.

**3. Growth** (line 2 per cent; NWT26's reach edge):

| n | baryon-only law, instant clock | the same with lambda's own 0.56 to 0.74 (provisional) | all-mass law |
|---|---|---|---|
| 6 | 1.26 / 1.39 (gas 4.7 / **5.2**, line 5) | 1.8 to 2.0 / 2.0 to 2.1 | **42 / 47** |
| 8 | 0.84 / 0.93 | 1.4 to 1.6 / 1.5 to 1.7 | **28 / 31** |
| 10 | 0.64 / 0.71 | 1.2 to 1.4 / 1.3 to 1.5 | **21 / 23** |

So the baryon-only sets stay inside the line with either clock at n 8 and 10. The instant clock no longer depends on the disputed 0.7 or 1.4.
**A law that reads all mass does not**, even with the reach cut to 0.5 Mpc (3.9 / 4.3 at n = 10). Set 5 therefore cannot be saved by the shrinking reach. This is new, for this recipe only.

**4. Is the cold part counted twice?** Not in sets 1 to 4: the law's source is baryons alone (NWT9, exact). The price is that stars and cold matter fall differently, by 2.0 to 3.5 times in the
outer Milky Way. That is flagged in NWT9, has no gate, and the instant clock does not remove it.

**5. The cap.** The smooth cold part is denser than a wall of 60 to 70 before z = 5.1 to 5.4. The wall must be a change of phase, and its heat must go somewhere. Inner clusters ask
for a wall above about 260 and outer ones below about 80 (NWT7), so a fixed wall fails X-COP whatever the clock is.

## The strongest reason the best set may fail

**The cold component, not the action.** On canonical NWT14 (unreviewed) certifies that no smooth profile within the fair share meets G11a with a baryon-only law: at best 84.0 against 73.68.
NWT28's record check also points out that DCS1 already put heavier halos, from a published stellar-to-halo relation, around SPARC with this law: rms 0.220 / 0.229 against 0.0660. If cold matter gathers as growth asks,
the baryon-only reading loses rotation too. That would close sets 1 to 4 whatever the mode count says. NWT28 is the lane to watch, and it should finish first.

## Controls and limits

- Form B alone returns exactly G0b, G2, G10c, G11a lost and 9 held (a check of the bookkeeping). SHO30's theory loses G11a, G13a and G14 as recorded.
- All 28 quoted phrases in `CONFLICTS.tsv` stand on the cited lines (checked by script). MUTATE (one conflict dropped): one new set, exit 1. MUTATE of the algebra: exit 1.
- Dropping my two DERIVED conflicts changes no set.
- **Four stated conflicts were set aside as out of scope**, each with its reason in the table. The one that matters is NWT3's "baryons only and G4 exclude each other here".
- A conflict nobody wrote down is not in the table. Pairs without a row are unknown, not compatible.
- Not used, still running: NWT20, NWT26R's final word, NWT27, NWT28, NWT29, MBF2, SHO39, the other SYN lanes, GAP1.
- No Lean file: nothing here is an exact new theorem worth one before the action is written.

Files: `PARTS.tsv`, `CONFLICTS.tsv` (readable alone), `GATES.tsv`, `SETS.tsv`, `build_tables.py`, `syn4.py`, `syn4_algebra.py` and their outputs, `DEPARTURES.md`.

SYN; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
