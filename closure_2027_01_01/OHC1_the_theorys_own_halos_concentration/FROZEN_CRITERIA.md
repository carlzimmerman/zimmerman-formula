# OHC1: are the theory's own halos diffuse enough to stay unlit?

2 January 2027. Committed alone before any run of the lane. Information only; adopts nothing; moves no gate word; only Carl adopts. kappa = 1/2, 5.41 and L\* FITTED. Footings never pooled. Cold dark energy, never a particle.

## Question

PUL1's fit holds only if each of the 143 gas-rich ultra-diffuse galaxies has a concentration below its c_top (3.2 alt, 2.7 canonical, in the middle). HSH1 and LBH1 found that ordinary simulated halos are near c200 = 11, about 5 sigma too concentrated, and neither spin nor late birth moves them there. The way left is that the cold field in this theory makes its own halos less concentrated. That can be tested in the theory's own growth program.

In this theory an unlit body has no push. By the clause, a touch takes energy only where the push is on, so an unlit body also has no loss. A body that grows unlit is therefore UNL5's row `ka` (push never on, no loss), in UNL3's program (GWP1's core). That row is the theory's own way of growing an unlit body. So the question is: grown that way with PAM1's amount, does its cold field stay below the threshold, with concentration below c_top? Or does it pull past D0 a0, so that the push must turn on and the body is lit?

## What is run

- **Program:** UNL5's `unl5.py`, not a line changed, imported with its work folder set to `_external_data/ohc1`. Its `galaxy()` and `run()` run UNL3's compiled program.
- **Body:** UNL3's body D, 1.4e9 Msun with half inside 4.5 kpc, like the 143.
- **Supply:** 33.2 times the ordinary mass for the runs that count. That is PUL1's middle X, PAM1's cold mass over the ordinary mass of the 143.
- **Histories and motion:** the library's six histories (collapse early or late; body grown at 1.5, 3 and 6 Gyr). Four sideways motions, j = 0.2, 0.35, 0.5 and 0.7.
- **Rows:** row `ka` for the runs that count. Row `main`, the theory as it stands (the push where the pull reaches D0 a0, touches, clause), is shown at j = 0.35 and 0.7.
- **The runs that count:** 24 for each footing, row `ka`, supply 33.2.
- **What is read from each run at the end:**
  - g2 = the cold field's own pull at 2 kpc (the innermost reading), over D0 a0. This is a floor on its largest pull, since the pull rises inward.
  - c_fit = the NFW concentration that best fits the cold pull from 2 kpc out to the last read radius, least squares in log g. Cold mass is 33.2 x 1.4e9 and r200 is at 200 times today's critical density, as UNL1.
  - c_top = UNL1's own `c_top` for that body.
- **A run is unlit** if g2 < 1 and c_fit < c_top.

## Words, for each footing

U is the share of the 24 runs that are unlit.

- **THE THEORY'S OWN HALOS STAY UNLIT:** U >= 0.9.
- **PARTLY:** 0.5 <= U < 0.9. The page says for which j.
- **THEY LIGHT UP:** U < 0.5.
- **FRAGILE** if supply 20.7 or 59.9 (PUL1's 16 and 84 per cent) gives another word on the 12 runs at j = 0.35 and 0.7, against the word of supply 33.2 on those same 12.
- **NOT EVALUABLE** for a footing if a known answer fails.

## Known answers

1. UNL5's stored run alt:ka:5.41:0.7:4 is run again in the new folder. Its cold pull profile must match to 1e-9 relative.
2. The NFW fit on a made-up NFW pull profile with c = 5 gives back 5.00 to 0.01.
3. UNL1's `c_top` for this body is printed beside PUL1's middle.

## Sabotage, which must bite

Both are run. The one that counts is the one that should turn the word:

- If the word is THEY LIGHT UP or PARTLY: supply 1.1 (33.2 / 30), row `ka`, j = 0.35 and 0.7, must give STAY UNLIT on those 12.
- If the word is STAY UNLIT: supply 332, the same runs, must give THEY LIGHT UP.

## Shown, no vote

1. c_fit against c_top and against the ordinary c200 of Dutton & Macciò 2014 at that mass (about 11).
2. g2 and c_fit by j.
3. P8 (pull at 8.2 kpc over the law's, last 1 Gyr) of the `ka` runs and of the `main` runs, against the 143's measured range. This is PUL1 in motion for unlit runs.
4. Cold mass inside 60 kpc over the supply: how much has fallen in by today.

## Known before this page; expected

Not blind. I know UNL5's two stored `ka` runs at supply 5.41: g2 = 1.47 at j = 0.2 and 0.82 at j = 0.7. I also know that UNL3 and UNL5's `main` runs at supply 20 and 54.1 have a cold pull near four times the threshold at 2 kpc. Six times the supply should push g2 well above 1 at every j.

Expected: THEY LIGHT UP 0.85, PARTLY 0.1, STAY UNLIT 0.05.

## What this cannot say

- One program, round bodies, one sideways motion per run, the ordinary matter put in by hand.
- No win over ordinary halos.
- Adopting anything is Carl's.

Termination line: OHC1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
