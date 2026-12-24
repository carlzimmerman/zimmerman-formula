# GLOBAL-072, Total absorption as a sum rule on the push: DEAD

The two rules are not two conditions. One is true for every a0, the other can never be met, and where they do say something they say it about the same product.

**The idea.** Two rules add up a response over everything: "all that is sent out is absorbed somewhere in the future" and "a loop that obeys cause and effect cannot be quiet at all frequencies" (Bode). Use both on the waves of the push. Two rules, two unknowns: the density of calm charge and a0.

**The chain** (Gam = a0/c is the rate of the response, X its strength, which goes with the density; units H_L = 1; [program](GLOBAL-072.py), [output](GLOBAL-072.out)).
1. One-pole response: X Gam/(s + Gam).
2. Bode: Int ln|S| dw = 3 pi H, with expansion as the runaway part of the loop, at rate 3H.
3. Absorption: the loss added up along the light cone, while density thins as e^(-3Ht), must be complete.

**What the calculation gives.**
- **Bode's rule is an identity.** With the runaway part in the loop the integral is 3 pi H for *every* strength and *every* a0 (four pairs tried, two ways of adding up). It chooses nothing. The loop only has to settle, and that needs a0/c above 3H: **kappa above 8.7** canonical / 7.2 alt. With one runaway mode of rate H, as the parent row OPT-003 also allows, above 2.9 / 2.4. At a0/c near H/6 no strength at all settles it.
- **Without the runaway part** the integral is -(pi/2) X Gam. That is negative, so it never equals +3 pi H.
- **Absorption is never complete.** The loss of a wave's height adds up to at most X Gam/(6H). That is finite for any strength, because space thins out. The row's quickest kill holds.
- **Both rules see only the product X Gam.** Suppose one drops the sign in the second case and calls a loss of one unit "complete". Then both rules say X Gam = 6H, the same thing twice. a0 alone stays free.

**A trap.** Put X = 4 pi G rho_calm/Gam^2 into that one equation: a0/(c H_L) = rho_calm/(4 rho_DE). With today's mean density kappa = 0.28 / 0.23, close to the wanted number. But it was made by dropping a sign and by choosing "one unit". It also moves with the density: 0.035 when space has doubled, 2.2 at redshift 1. It is today's ratio of cold to dark energy, nothing deeper.

**And there is no such wave.** In the theory the push's flux is fixed at each moment by where the calm charge is. It has no waves of its own. For small, slow ripples in evenly spread calm charge the push cancels the charge's own gravity to first order (E = D), and below its threshold it is silent. So nothing is left that could swing or absorb. The rate a0/c was put in by hand.

**What carries the row:** the one-pole response with rate a0/c, and "complete" read as a finite amount.

**How sure:** very sure that the two rules do not fix a0 for a one-pole response. A response of another shape would bring its own free numbers; not worked. Done by one worker, without an independent check.
