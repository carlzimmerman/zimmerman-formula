# Owner decision, 2026-12-03d (about 12:00 UTC): DR4CS1's one unexplained cone source

Written by the DR4CS1 side session on the owner's answer in its own chat; committed alone, before any shell velocity is
unsealed. It edits no frozen file. kappa = 1/2 FITTED; footings never pooled; not theory closed.

## State when the decision was taken

The DR4CS1 shell build stopped at the cone-completeness check DP10 (decision 2026-12-02d section 1): of 102,819 stage-A
sources inside the pairs' exact 30 kAU cones, 1,235 were not in the bulk cone file (W3); 1,234 are ESA-added
source-environment children (explained by the decision's rule) and 1 is a main-catalogue source, so the verdict read
"STOP: unexplained missing sources". Decision 2026-12-02d: any other missing source stops the chain for the owner.

## The question and the owner's answer (verbatim, the option he selected)

Shown: "How should the one unexplained cone source be handled?", with the session's recommendation to identify the one
source first, use the cones if it is explained, and otherwise drop only the pair(s) whose cone holds it under the DR4CS1
criteria section 6.
Answer: **"Identify it; else drop its pair"**

## The identification (`closure_2026_12_03/DR4CS1_shell_250_500pc/fetch_build/dp10_identify.py` / `.json`; positions,
ids and parallaxes only, no velocity read)

- Source 2284298873439076864 (comp bits 0, processing code 1: an ordinary main-catalogue source), in the cone of pair 5444,
  component 2.
- Its angular distance from that component is 108.8737 arcsec against a cone radius of 108.8826 arcsec: 0.99992 of the
  radius, 9 milliarcseconds inside the edge. The bulk cone read holds this source (it is in the cone file under another
  pair); it falls on the other side of the edge in that read's arithmetic. A cone-edge precision effect, not a missing
  source.
- It cannot change cut 13 for pair 5444: its parallax is 2.572 mas (about 389 pc), while the cone radius puts the pair at
  about 275 pc (3.63 mas), so it is not a consistent third star.

## What is decided

The source is **explained** (cone-edge precision, no bearing on cut 13), so the cones are used as fetched and no pair is
dropped. The DP10 step is marked passed-as-explained with this decision and the identification JSON recorded beside its
own (unchanged) output; DP10's own verdict text is kept as printed. Recorded as a departure in the lane's DEPARTURES.md.
