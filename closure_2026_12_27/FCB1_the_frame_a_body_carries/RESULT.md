# FCB1: a body does carry the preferred frame along, but that does not save the covariant modified-inertia paper's action

2026-12-27. Rules: `FROZEN_CRITERIA.md`, committed before the calculation. Not blind. AI-assisted, not peer reviewed.
The paper: "A local, generally covariant field theory of modified inertia", version 9 (10.5281/zenodo.25697849).

## Result

**NO SETTING WORKS**, for all three functions, both a0 values and all nine memory times; no variation changes it. **THE SUN LOSES THE LAW**
in its orbit round the Galaxy, at any setting.

SRM1 left the action one way through: a preferred frame that moves with the Sun. The equation of the frame around a body, which the paper's
Sec. 5.2 leaves open, is solved here to leading order. A moving body does carry the frame. But the law acts on the motion of a body *through* the
frame, so a body that carries its frame loses the law. The Sun would have to carry it, and a star like the Sun without planets must not.

| Function inside the action | largest lambda - 1 at which the Sun passes | smallest lambda - 1 at which a lone star keeps half the law | apart by at least |
|---|---|---|---|
| alpha = 2 | 3e-20 (alt 4e-20) | 1.2e-8 (alt 2.9e-8) | 4e11 (alt 8e11) |
| exponential as the law of rotation curves | 6e-20 (alt 7e-20) | 1.0e-6 (alt 1.2e-6) | 2e13 (alt 2e13) |
| exponential inside | 2e-22 (alt 2e-22) | 9e-7 (alt 1.1e-6) | 4e15 (alt 7e15) |

The star is a polytrope of the Sun's mass and radius. For a uniform ball the gaps are still at least 1e10. The frame far from the Sun is at rest with the
Galaxy, as fixed in the rules.

- **At the setting that suits a lone star, the Sun hardly carries the frame:** by less than 1 part in 10,000 of its speed. It then moves
  through the frame at 230 km/s, where SRM1 finds that every function fails.
- **The Sun itself does not follow the law.** The planets pull it at more than 1,100 a0, so it keeps at most 2.4e-5 of the extra pull that the law gives
  a lone star at the same place. Stars with and without planets like ours would orbit the Galaxy differently.
- **At the largest lambda - 1 that the paper allows, 1e-7, lone stars lose most of the law:** they keep 10 to 12 per cent of it with either exponential
  function. (For alpha = 2 the law adds only 1 to 2 per cent at this place, and what carrying leaves is not the law but nearly a constant.)
- **A galaxy made of stars cannot carry the frame either** (no vote; found after the rules were fixed). Version 9's notice 4 leaves this open. Each star holds the
  frame near itself, and its pull on the wider frame levels off. A spiral of 6e10 Suns within 5 kpc therefore carries the frame at no more than about a
  quarter of its own speed, however small lambda - 1 is. Gas is spread out and is not limited in this way.
- **Steady rotation carries nothing**, because the frame's velocity is a gradient.

## The equation

With delta = lambda - 1, U the velocity of the frame (a gradient), q = 1 - mu:

- L = -(delta c^2 / 16 pi G) (div U)^2 - (1/2) q rho |v - U|^2 per volume.
- Uniform ball, p^2 = 6 q G M/(R c^2 delta): the frame passes it at F = 9 (p coth p - 1) / [(6 + p^2)(p coth p - 1) + p^2] of its speed.
- Weak carrying, any round body: 1 - F = (4/3) q (binding energy) / (M c^2 delta). Strong: F goes to 3 R c^2 delta / (2 q G M).
- What is left of the law: q becomes H = q F. For strong carrying H no longer depends on q, so it is a constant change of inertia, not a law.
- Gravity alone (mu = 1) carries the frame by at most 1.3e-5 of the Sun's speed.

## Why the result can be trusted, and how far

- A second derivation, by another author (an AI agent that had not seen this formula), gives the same closed form. Ten numbers agree to 7 parts in a
  million (`fcb1_compare.out`). It had seen the titles of recent commits, which hold no formula.
- The closed form agrees with a numerical minimum of the energy to 4e-9. With carrying switched off, SRM1's program gives the same numbers to 7e-9.
- In the first runs several checks failed: a factor 2 counted twice in the numerical energy, lost digits in two places, too coarse a grid at the
  surface of the star, and four checks that were set up wrongly. Each was mended at its cause. The words were the same before and after.

**What it leaves out**

- Leading order in v/c and G M/(R c^2), and steady motion. The second derivation puts the corrections at about 1e-6.
- Each star counts as one body with one mu, as in the paper's Sec. 10. Atom by atom, the law would be gone for every star (SRM1).
- At the tiny settings in the second column, nearby gas would also carry the frame, so the frame around the Sun need not be at rest with the Galaxy. That can
  shift that column, not the word: at the settings in the third column only matter spread over hundreds of parsecs or more could do it.
- The paper takes 1e-7 as the limit on lambda - 1. The second derivation finds that the effects behind it depend on eta first, so a larger lambda - 1 may be
  allowed. That helps lone stars and makes the Sun and the galaxies worse.
- Forces between stars through the frame are not worked out. At lambda - 1 = 1e-7 and 230 km/s they would be about 6 (1 - mu)^2 times their gravity.

## Files

`fcb1_frame.py`, `.out` (equation and body); `fcb1_sun.py`, `.out` (Sun, star, galaxies); `fcb1_compare.py`, `.out`; `second_reader/` (the other derivation, as
written; in `a_symbolic.out` the line "weak F" is a known fault of the algebra program, mended in `c_fix.py`).

Information only; adopts nothing; no gate word moves; kappa = 1/2 is FITTED; footings never pooled.
