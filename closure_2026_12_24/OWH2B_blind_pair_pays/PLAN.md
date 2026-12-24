# OWH2B: blind second program for the law in which the pair pays. Plan, written before any run

2026-12-24. Written from a page of rules alone, handed over without results. No page, program, output or stored run of OWH1, OWH2, HOP1 to HOP4 was opened, except the frozen pages of HOP1, HOP2 and HOP3 earlier today. Not blind to: my own HOP1B and HOP3B runs.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.

## The law, as given

1. Calm charge pushes only charge of its own mark. Gravity is common.
2. A touch slower than w_b: inside one mark always. Between two marks only if both move faster than a sixth of (G M a0)^(1/4).
3. In a touch between two marks the one with the larger gain in depth takes all the warmth and goes over, if the gain is not negative and the warmth of the pair pays: its own purse first, the rest from the partner's.
4. A calm bit slower than the line, where the other mark holds the greater part of the calm charge, goes over if the gain is not negative and its own purse alone pays.
5. Charge never inside R before the merger takes, as it first comes in, the mark that then holds more calm charge inside R.
6. From w_b on, any two charges break as before.

Masses, histories, line, read radii, time and the 7 of 8 as in [HOP3B](../HOP3B_blind_two_halos/PLAN.md). Words: THE TWO BECOME ONE / ALL BUT ONE (named) / THEY DO NOT (two or more, named) / NO WORD (control or a known answer fails, or runs are missing).

## How I do it

- **Program:** HOP3B's shell program with these rules in place of HOP3's (`owh2b_gal.c`).
- **The pair pays:** the price is the exact gain of the field energy of both pushes when that one shell changes its mark, as in HOP3B. The changer's purse is emptied first, then the partner's. If the exact price comes out below zero, the difference goes into the changer's purse, so the books stay whole.
- **Rule 4** is asked of every calm shell each time touches are done (every fourth step). "Place" is the place of the touches, a round layer about 5 per cent wide in radius; the shares are counted anew after each change.
- **Rule 5:** R is today's edge, the R of the vote, in kpc. Charge outside gets its mark by lot like the rest at 7 Gyr, and keeps it until it first comes in. The mark it takes on entry is free, as the rules name no price; I add up the energy this gives or takes and report it.
- **The energy of the merger.** Just before the marks are laid I take the energy of the calm charge inside R: motion, gravity among itself, gravity with the ordinary matter that is in the galaxy then, and field of the push. Then I lay the marks, and take the field energy again. The energy to give is (1 - 2^(-1/2)) times the size of the first, plus the drop in field energy. Every calm shell inside R gets a random velocity, each of three directions from one bell curve of one width; the width is solved so that the energy given, cross terms with the old motion counted, is exact. Purses are left as they are, and are not counted in the binding, as the brief does not name them.
- Shells inside R that fall in for the first time get the motion too, and count as turned from then on.
- **Control:** one mark throughout, the first part of the energy only, 1e10 and 1e11 Msun, both footings, 7 of 8.
- **Known answers:** (1) no second mark and no energy: HOP3B's program without its clause, to the last digit, both built with strict sums; (2) a lone ball that gets its two marks and its energy after 3 Gyr: the jump of the books is the energy meant to be given, and the books hold to 0.01 of the field's energy before and after, no purse below zero; (3) **sabotage:** rules 3 and 4 switched off, must not be on the law.
- **Order:** 1e10 and 1e11 with the control, then 3e11, then 1e9. A failure or a win near the line is looked at with another seed, more shells and finer steps, as time allows.
- **Beside:** share of the losing mark inside R at 12 Gyr.
