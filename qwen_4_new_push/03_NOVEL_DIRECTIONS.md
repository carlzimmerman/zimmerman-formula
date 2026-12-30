# 03 — Novel directions: synthesis, geometric closure, reframing (hypotheses, not results)

Carl asked for "open doors to finish the theory in a new and novel way by synthesis or geometric
closure or reframing of existing math from any field." This file is that ask. **Every direction
below is a HYPOTHESIS with a kill condition, never a result.** Nothing here is adopted, deposited, or
graded. The discipline is the record's own: a derivation must output the target with nothing chosen
on the way; a near-hit is not a derivation; and a direction that reparameterises a fitted number is
theatre, so each direction is checked against that bar first.

**The bar every direction must clear** (from `kappa_1000/README.md` and the a0-prefactor campaign):
a route is DEAD if a step is false, if empty space does not do what it needs, or if the scale drops
out or depends on the size or mass of a body. A route is FREE if it holds but something has to be
chosen — and then kappa is whatever that choice makes it, which is the fitted-number situation again.
A route is a DERIVATION only if it names the number with nothing chosen.

---

## D0 — the honest preface: what "stuck" actually means

The program is not stuck on a calculation. It is stuck on **three fitted numbers** (kappa = 1/2, the
share 5.41, L*) and **three structural failures** (satellites, the Milky Way's disc, galaxies inside
clusters), and the record says so in as many words: **"nothing here derives kappa, 5.41 or what the
dark energy is."** `CLO1/RESULT.md:63`

So a "novel way to finish the theory" has to move one of those six. The directions below are grouped
by which they move. D1 and D2 are the hard ones (the fitted numbers); D3 is the cheap one (the share);
D4–D5 are the mathematical ones (the spine). **No direction below is a route to closure by itself** —
CLO1's ceiling ("a tie and not a win") holds until the fitted numbers move.

---

## D1 — kappa = 1/2 as a selector problem, not a mechanism problem

**What the record has closed.** 1,000 routes (`kappa_1000/`) on top of 1,052 earlier attempts: "NO
DERIVATION FOUND." Every standard door (holographic, entanglement, QFI, Euclidean heat-kernel,
Unruh–DeWitt, Smarr, quantum cosmology, Mach, spectral, information) returns a value in
{0, 1/(2π), 1/π, 4π/3, Z, Z/2, π, …}, never 1/2. Every "invented principle" door (Horizon Trace
Equipartition, Ricci-fraction, MAXF-P, Verlinde+HTE, LQG minimal spin, fractal heat-kernel) collapses
to the **one** equation κ² = 1/N_eff with N_eff = 4. The minimal basis is **two axioms**: a share/clock
law with one free normalisation, plus its critical value. The π-budget theorem: any derivation of
κ = 1/2 must be π-free, and 1/2 ∉ πℚ. *(Survey synthesis of the a0-prefactor campaign; see the
`lane-algebra-pitfalls` skill's a0-prefactor reference.)*

**What is genuinely still open.** The collapse leaves exactly two live handles, and the record names
them: **"Distinct predictions require a new selector (N_pol = 4, d_s = 2, j = 1/2) or an off-dS
extension, never a reparameterization of 1/4."** So the open door is not "find another mechanism" —
that family is exhausted — but **name a principle that SELECTS one of those handles unconditionally.**

**The novel synthesis (hypothesis).** Treat κ = 1/2 as a **field-space shape** problem rather than a
mechanism problem. The record's own handle: the share fixes only the rms/mean ratio R of the a0-sector
magnitude, **not the distribution**. Jensen gives a floor κ ≥ √(2/(3π)) = 0.4607; the target is
R* = √(3π/8) = 1.0854, and a **two-point on/off magnitude** (A with probability p, else 0) with
p* = 8/(3π) = 0.8488 hits R* and κ = 1/2 exactly. The Gaussian is the max-entropy realisation of the
same R, **not a unique shape**. So the hypothesis is:

> **H1 (shape selection).** There is a variational or maximum-entropy principle over the a0-sector
> magnitude distribution — subject only to the share constraint that fixes R — whose unique selected
> shape is the one with R = R*, hence κ = 1/2. The principle must not assume Gaussianity, must not
> assume D = 4, and must be π-free.

**Why this is not already closed.** The record closed the *mechanism* routes and showed the
distribution is not fixed by the share. It did **not** run a shape-selection principle over the
distribution. The two-point/p* family is on record as a *consistent reading*, not as a *selected* one.

**Kill condition.** If the shape principle's selected distribution is the Gaussian (or any shape with
R ≠ R*), or if selecting R* requires choosing D = 4 or an external field, H1 is DEAD by the record's
own bar — it would be a reparameterisation of the fitted 1/4. Also DEAD if the principle is not
π-free (π-budget theorem).

**Honest odds.** Low-to-moderate. The mechanism family is exhausted, which is exactly why the shape
handle is the only one left — but it is narrow, and the record's KNP1 result (halos settle on their
law for any κ from 0.09 to 0.6) means the data will not pick the shape for you. **Cost: L.**

---

## D2 — the structural heart: "charge would have to know which halo it belongs to"

**What the record has established (CLO1, the deepest statement).** "one push shared by everything
cannot be right at any strength between halos. If charge feels 0.2 of another halo's push, satellites
come apart. If it feels less than 0.83, two equal halves that have merged pull too hard (0.49 for a
lesser halo of 0.15). The two never meet. **So charge would have to know which halo it belongs
to.**" `CLO1/RESULT.md:25`

This single sentence is the structural heart of the whole theory. It is a two-sided constraint with
**empty intersection** — no shared push strength satisfies both the satellite bound and the merger
bound. The record has tried, and closed: every halo with a push of its own (HOP1, HOP3); touches only
between streams (STO2); the bigger-halo-lies-low rule (OWH8); the local-energy rule (OWH10).

**What is genuinely still open.** The two CLO1 survivors on alt — "the cold part remembers its shape"
and "lets slow parts pass" — both **hang on galaxies inside clusters** and have **never been run as
one law.** `CLO1/RESULT.md:39-52` And the record has not tried a *geometric* reframing of "knowing
which halo."

**The novel synthesis (hypothesis).** The push is currently a field on spacetime that every calm charge
makes and feels. The failure is that this field is **halo-blind**: it cannot tell a charge's own halo
from another's. A reframing from gauge theory / topology:

> **H2 (halo identity as structure).** Give the charge a **halo label** that is not a fitted rule but
> a structure of the theory itself — either (a) the push is a **connection on a bundle** whose fibre
> is the halo, so "which halo" is which section the charge lies in, or (b) the charge's halo identity
> is a **topological invariant** (a winding or linking number) conserved by the law of meetings. Either
> makes the push local to each halo **by construction**, which is exactly what the empty-intersection
> constraint demands, without adding a fitted number.

**Why this is not already closed.** "Each halo its own push" (HOP1/HOP3) was tried as a **rule**, and
it failed because the halos do not merge back to the law and the satellites are not saved. H2 is
different: it is not a rule bolted on, it is a **reframing of what the push is**, so that locality is
structural. The record has not run a bundle/connection or topological-invariant reframing.

**Kill condition.** If H2's bundle/connection reduces, on substitution, to the shared push (adds no
new locality structure), it is closed by CLO1's existing no-go. If the topological invariant is not
conserved by the law of meetings, or if it requires a new fitted number to define, H2 is DEAD by the
record's bar. If the reframing does not survive the **satellite** test (the one that kills HOP1), it is
DEAD.

**Honest odds.** Moderate, and this is the highest-leverage door. It attacks the structural heart
directly, and the record's own CLO1 points at it ("charge would have to know which halo"). But it is
speculative: no lane on disk has tried it, and the adjacent "own push" doors are closed. **Cost: M.**
**This is the direction I would run first after FINAL3.**

---

## D3 — the 5.41 share: the cheapest unrun door (FINAL3)

**What the record has established.** The share 5.41 is fitted to the microwave background. Five routes
R541A–R541E are EXCLUDED or TRADES. `THE_WHOLE_THEORY.md:171`; `DOORS.md:206`

**What is genuinely still open.** **FINAL3** — "derive the share instead of imposing it." Its
PREREGISTER is complete and committed; the script `close3_share_check.py` exists; **the lane has never
been run.** DOORS.md calls it "the cheapest unrun door in the whole push."
`DOORS.md:351-352`; `closure_2026_11_11/FINAL3_share_derivation/`

**The novel synthesis.** None — this is not a synthesis, it is **the one door that is open, cheap, and
named.** The preregister already states what is conserved (the cold component's charge), what to
integrate over (the formation history), and what to grade against (the three lanes that used the frozen
number). The work is to run it.

**Kill condition.** The preregister's own: if the derived share X_s(z, M_b) does not reproduce the
three lanes' frozen number within their errors, FINAL3 FAILS and the share stays fitted. (PD1's own
result already says "neither share reproduces the source's numbers," so the prior is not encouraging —
but that is exactly why it must be run as frozen, not assumed.)

**Honest odds.** The preregister is honest that PD1's brackets show KiDS rejects both 10.82 and 5.41,
so the derived value may not land. But this is the cheapest door and the only one that is **runnable
today** with committed code. **Cost: M. Run it.**

---

## D4 — the derivation spine's continuum rows: a Mathlib gap, not a physics gap

**What the record has established.** 28 of 35 spine rows PROVED; **3 OPEN: S12d, S14b, S18.**
`ALL_LANES:64,66`. S14b needs unbounded closed quadratic forms, the representation theorem, the
Friedrichs extension — **none is in Mathlib.** S2b's continuum twin needs Orlicz–Sobolev machinery,
also not in Mathlib. `SPINE.md:305-320`

**What is genuinely still open.** These are **missing-Mathlib-piece** doors (type (b) in the spine's
own closure checklist), not physics doors. S12d is a **decision** door: candidate postulate P18M
(mirror holder) exists, is graded on data, but is **not adopted** — it needs Carl to accept or reject
it. `SPINE.md:324-360`

**The novel synthesis.** A reframing is possible but it is a **Lean/Mathlib** reframing, not a physics
one: the three open rows are all about the **continuum limit** of a discrete/lattice theory or about a
**held clock**. A single geometric principle — "the halo as the continuum limit of its lump
structure," or "the clock as a geometric foliation rather than a field" — might discharge S2b, S14b and
S12d together. But the record is explicit that these are Mathlib gaps, and a physics reframing will not
fill a Mathlib gap.

**Kill condition.** If the reframing does not actually supply the missing Mathlib pieces (Orlicz–
Sobolev, closed forms, Friedrichs), it is DEAD — it would be a reinterpretation, not a closure. S18 is
the hole of ordinary gravity, so **no evidence for the law** can hang on it; do not spend effort there.

**Honest odds.** Low as a physics door; the value is bookkeeping (closing the spine's count). **Cost:
L.** **Lower priority than D1–D3.**

---

## D5 — the "even clock": borrowed, not derived

**What the record has established.** Since 26 December the action carries an **even clock** (the push
has no ripple of its own in any place tested). But the record is explicit: **"The even clock is
borrowed: one more condition on the slices is how others keep a theory with a preferred clock at two
waves."** `THE_WHOLE_THEORY.md:31,78` And it is **"not a proof."**

**What is genuinely still open.** The even clock is a **condition**, not a derived structure. A
geometric reframing — "the clock is not a field but a geometric structure (a preferred foliation from a
deeper geometry)" — might derive it. But the record has not tried this, and the even clock's health
gate G8 is **NOT DECIDED** (a control missed). `THE_WHOLE_THEORY.md:155`

**The novel synthesis (hypothesis).**

> **H5 (the clock as geometry).** The "now" that the theory needs is not a field with an equation but a
> **geometric structure** — a preferred foliation selected by a principle (e.g. the foliation that makes
> the push ripple-free, or the foliation that keeps the expansion even). Deriving the foliation from a
> geometric principle would replace the borrowed condition with a result.

**Why this is not already closed.** The record's what_is_time lane (WT-01…09) asked "which time
structure the axioms force," and WT-07 — the one whose question is live — was **closed unfinished, no
verdict.** `what_is_time/README.md:56-62` So the question is open, but no lane has answered it.

**Kill condition.** If the geometric foliation is equivalent to the field clock (adds no new
structure), H5 is a reinterpretation, not a derivation. If it does not survive the G8 health gate, it
is DEAD. If WT-07's unfinished run (which fails its own controls K1, K3, K4) is revived and still
fails, the question stays open but unanswered.

**Honest odds.** Low-to-moderate. The question is genuinely open (WT-07), but the record's own
what_is_time lane stopped without a verdict, and the even clock is a condition the theory already
uses. **Cost: M.** **A "nice to have," not a route to closure.**

---

## The synthesis: can one principle move all six?

Carl asked for "synthesis." The honest answer is that the six stuck points (three fitted numbers,
three structural failures) are **not obviously one problem**, and no lane on disk has found a single
principle that moves more than one. But there is one synthesis worth naming, because it is the only
one the record's own results point at:

> **The shared-push problem is the same problem as the fitted-κ problem, in two costumes.** CLO1's
> empty-intersection constraint ("charge would have to know which halo") and the κ collapse (all
> routes give κ² = 1/4, two axioms) are both statements that **the theory's one free normalisation is
> doing too much work.** The push's strength (κ) and the push's locality (which halo) are the same
> underdetermined degree of freedom seen from two sides.

**H6 (the synthesis hypothesis).** A single principle that fixes the push's **locality structure**
(D2/H2) would also fix its **normalisation** (D1/H1), because both are the same flat direction. If
locality is structural (a bundle, a topological invariant), the normalisation is no longer free — and
κ = 1/2 would be a **corollary** of locality, not a fitted number.

**Why this is worth stating and why it is not a result.** It is the only synthesis the record's own
results point at: CLO1 says the push must be local, and the κ campaign says the push's normalisation
is free. If those are the same degree of freedom, one principle closes both. **But no lane has tested
this.** It is a hypothesis, and its kill condition is the same as H2's: if the locality structure
reduces to the shared push, or requires a new fitted number, the synthesis is DEAD and the two problems
stay separate.

**Honest odds.** This is the most interesting open question in the survey, and the least tested. It is
also the most likely to be theatre if not run carefully — so it must be run as a **falsifiable
hypothesis with H2's kill condition**, never as a derivation. **Cost: L.**

---

## What I would actually do, in order

1. **D3 / FINAL3** — run the share derivation. Cheapest, named, runnable today with committed code.
   Even a FAIL is a result (it would confirm the share is genuinely free).
2. **D2 / H2** — the bundle/connection or topological-invariant reframing of "charge knows its halo."
   The structural heart; the record's own CLO1 points at it; no lane has tried a geometric reframing.
3. **D1 / H1 + D6 / H6** — the shape-selection principle for κ, and the synthesis that locality and
   normalisation are one degree of freedom. The hardest, but the only one that could move the fitted
   κ.
4. **D4 / D5** — the spine's continuum rows and the even clock. Bookkeeping and "nice to have"; do
   these only after 1–3.

**The ceiling, restated so it is not forgotten.** CLO1 §5: even if D2 and D3 were done, **"it would be
a tie and not a win."** The usual picture passes the same tests with one fitted number. Two facts fail
for every picture alike. **And nothing here derives kappa, 5.41 or what the dark energy is.**
`CLO1/RESULT.md:63` The directions above are what stands between the record and the next word — not a
route to closure. Any of them that claims more than that is theatre, and this survey will not write it.
