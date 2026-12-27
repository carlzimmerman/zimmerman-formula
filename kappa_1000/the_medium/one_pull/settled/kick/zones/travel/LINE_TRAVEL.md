# Can a zone travel with its galaxy? Rule and lines, written before the runs (27 December 2026)

**Question.** The clock with the kick is right for lone galaxies and clusters and wrong for gas discs inside clusters, at [any switch time](../SWITCH.md), and the cold dark energy those galaxies have driven out [does not come back](../BACK.md). The cause is always the same: the zone in which the law is on belongs to a *place*, and the galaxy moves on. What if the zone goes along?

**This is a repair after a failure.** Whatever comes out can at most be called open, not adopted.

## What is known already

With the whole zone simply carried along by hand ([row "carried"](../fall_sum.out), [discs](../discs_rows.out)) the hearts are right and the discs too (-0.03 dex, 1.4 errors). A cluster filled with whole zones is STRAINED (0.44). So the question is what could carry a zone, how large it then is inside a cluster, and what that costs.

## Three ways, by hand ([ways.py](ways.py), [ways.out](ways.out))

1. **The clock itself goes along. NO.** A moving bubble of clock closes ahead and opens behind. This clock may only rest where that stays under 0.008 km/s per kpc. At 1,500 km/s it is 234 times too much even if spread over the whole cluster.
2. **Ordinary matter carries the mark "law on". NO.**
   - The wind in the cluster leaves a galaxy its own gas only out to 3 to 7 kpc (standard rule: density of the cluster's gas times speed squared against the galaxy's hold).
   - The law on costs energy there. That weighs on the marked gas like a pressure 2 to 3 times that of the cluster's gas, so marked gas would be squeezed together.
   - What is stripped keeps its mark. 0.42 to 0.77 of a cluster was once in lumps with the law on; the cluster may hold 0.40 to 0.48.
3. **The switch reads how heavy the matter around is, at the place itself.** From the pull g and the tide s of ordinary matter:

   M = g^3 / (G s^2)

   Beside a point this is its mass, at any distance. Inside a spread-out lump it is M(<r)/(1 - slope/3)^2. Near a galaxy in a cluster the galaxy makes the tide, so the place reads light. Between galaxies it reads the cluster. **Such a zone goes with the galaxy by itself, without memory and without a switch time.** This way is run.

## The rule that is run

- The law is on where matter has settled *and* M reads under a mark; off where M reads over it. A smooth step in log M, on below 10^12.0 and off above 10^12.3 Msun. In between the clock's own order: first the cold pull is counted (h from 0 to 1/2), then the law comes on (1/2 to 1).
- **The mark is set by hand, and between two things I know.** Lone galaxies up to the heaviest measured discs (10^11.5 Msun) read at most 10^12.1. The lightest of the [20 groups](../../clusters/README.md) reads 10^12.31 at R2500, and groups must stay dark. That is the whole room: a factor of two, and I use all of it for the step, because a softer step pushes less. Lone galaxies of 1e12 Msun read 10^12.5 and lose the law in their outer parts.
- Lone galaxies up to 10^11.5 Msun stay as in the kick's runs.
- No price is asked for lighting. The energy it costs shows up in the push.

## The push

What reads matter must push back on it, as with [the kick](../../LINE_KICK.md). With e the clock's energy (times 4 pi G) at a place, e' its change with h at a fixed pull A,

- e' = 2 A.g_c for h under 1/2, and 2 a0 (-A + 2 a ln(1 + A/a) - A/(1 + A/a)) above, a = a0 (2h - 1),

moving a bit of ordinary matter changes g and s, so it feels a potential psi with

- div grad psi = div [3 u g/g^2 + div(2 u t/(t:t))], u = e' dh/dlnM, t the tide without its trace, s^2 = t:t/6.

By hand it is a trough as deep as **5 times the heat of the cluster's gas**, for every galaxy and every distance alike. Getting it down to a third of the heat would take a mark near 5e9 Msun, and lone galaxies need 1e12.

## Lines (canonical and alt, never pooled)

Stills at 2,000 to 1,000 kpc from the centre, every 125 kpc: there is no memory, so nothing needs to be followed. Cluster 10^14.25 Msun of ordinary matter; galaxies of 1e10, 10^10.5, 1e11, 10^11.5.

| | number | word |
|---|---|---|
| **T, groups and clusters** | the measured pulls of [clusters](../../clusters/LINE_CLUSTERS.md) against the pull with the switch read from each one's *measured* ordinary matter | CURED, STRAINED, NOT CURED, as there |
| **Z1, the cluster** | 0.44 times the share of its lone zone that a galaxy has on, worst mass | SAFE under 0.40, STRAINED to 0.64, NOT SAFE above |
| **Z2, hearts** | pull at the half-light radius, mean of the three heavier masses, against +0.005 +- 0.03 dex | PASS within 2 errors, STRAINED to 3, FAIL beyond |
| **Z3, gas discs** | log line width of the 52 discs, three in four inside, against +0.001 +- 0.022 | the same |
| **P, the push** | depth of the trough over the heat of the gas there: in the edge (0 < h < 1) the depth that a tenth of the volume exceeds, mean of the three heavier masses and all distances | PASS under 0.3, STRAINED to 3, FAIL above |

Z2 and Z3 are read without the push; with it is told beside. **Why these lines for P:** gas in balance piles up by exp(depth). Coma's gas is smooth to 5 per cent on 30 kpc and 7 to 10 per cent on 500 kpc (Churazov and others 2012, [arXiv 1110.5875](https://arxiv.org/abs/1110.5875), from its summary). Edges fill about a hundredth of a cluster. At 0.3 they roughen the gas by a few per cent, which is allowed. At 3 the gas is 20 times denser there, and not even gas that streams past at the galaxy's speed gets out.

**The words**

- **IT WORKS:** T CURED, Z1 SAFE, Z2, Z3, P PASS, in both programs.
- **THE ZONE TRAVELS, BUT ITS EDGE PUSHES TOO HARD:** T, Z1, Z2, Z3 without a FAIL, NOT SAFE or NOT CURED, and P FAILS, in both.
- **THE ZONE IS TOO SMALL:** Z2 or Z3 FAILS in both. **IT BREAKS THE CLUSTERS:** T is NOT CURED or Z1 NOT SAFE.
- **STRAINED:** anything between, where the programs agree. **CANNOT TELL:** they give different words, or their pulls differ by more than 0.05 dex at the half-light radius or 0.10 at 10, 20 or 30 kpc.
- **FRAGILE** if a row changes the word: all matter read instead of ordinary matter (step 10^12.75 to 10^13.25: lone galaxies up to 10^11.5 before their law comes on read at most 12.75 to 13.6, the lightest group 13.28); mark half and twice; a step a third as wide; cold pull and law switched together; clusters of 1e14 and 10^14.5; the galaxy without any cold matter, or with all of it; its own gas stripped down to stars and disc; one disc in two inside; grids twice as fine.
- **Told beside, no vote:** the same for marks from 1e8 to 10^13.5 Msun: is there *any* mark that passes Z3 and P?

**Known answers, both programs, before any row counts:** (a) a point reads its own mass, and a tide taken from the pull by differences gives the same reading, to 2 per cent; (b) alone, the code gives the lone galaxy's pull, to 2 per cent; (c) the push: put a small lump of 1e6 Msun beside a galaxy, add up the clock's energy again with the pull A held, and compare with 1e6 Msun times psi, to 5 per cent.

## Not blind

I know the discs, the groups and clusters, the whole-zone rows and my by-hand numbers above.

**Expected:** T CURED 0.7. Z1 SAFE 0.98, Z2 PASS 0.95, Z3 PASS 0.6, STRAINED 0.2. P FAIL 0.9. The word: TRAVELS, BUT PUSHES TOO HARD 0.65; TOO SMALL 0.15; BREAKS THE CLUSTERS 0.05; CANNOT TELL 0.1; WORKS 0.01.

Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.
