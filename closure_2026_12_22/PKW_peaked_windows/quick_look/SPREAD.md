# "Spread windows": a variant that solves one bind and fails real galaxies

**FAILS G10a and G10b on both footings.** Written down so that nobody has to try it again. One program, unreviewed, not blind, no freeze.

**Why it was tried.** HFL4 shows that the peaked weight c = -s Lap(rho_s)/(3 rho_s), which brings the pull at the Sun down, also makes halos too round, because it drops windows centred beside a galaxy. The variant is c' = -s Lap(ln rho_s)/3. Exactly, c' = 1 - Var/(3s), where Var is the spread of the matter the window sees about its own mean. So c' is 1 at a lone lump wherever the window sits, 2/3 on a thread, 1/3 in a sheet, 0 in an even medium, and never above 1. Small ripples still feel nothing for m = 3.

| m = 3, canonical / alt | Sun, extra K_z/(2 pi G) (about 14 wanted) | far halo shape K | SPARC rms (line 0.0660) | tilt (line 0.15) |
|---|---|---|---|---|
| soft windows, m = 0 | 57.7 / 65.3 | 5.33 | 0.0765 / 0.0808 (coarse grid) | +0.26 / +0.22 |
| peaked | 15.8 / 18.1 | 2.09 | 0.0567 / 0.0570 | +0.16 / +0.13 |
| **spread** | 17.4 / 20.3 | **7.66** | **0.0709 / 0.0743** | **+0.47 / +0.37** |
| spread, m = 2 | 33.5 / 38.7 | 6.09 | 0.0677 / 0.0722 | +0.33 / +0.26 |

K is the strength of the far halo's l = 2 part as HFL4 defines it (5.33 and 2.06 there for the first two rows).

**Why it fails.** In extended bodies it takes away pull inside and adds pull outside. A Plummer sphere in weak fields has 0.37 of the round law's pull at 0.3 scale lengths (peaked: 0.71) and 1.39 at 8 (peaked: 1.05).

**Points in between do not help.** With c = -(s/3)[Lap rho/rho - lam |grad rho|^2/rho^2], lam 0 is peaked and lam 1 is spread. At m = 3, K is 2.09, 1.71, 0.99 and 7.66 for lam 0, 1/4, 1/2 and 1, while the Sun stays between 15.8 and 17.4 (canonical). lam = 1/2, the form built on the square root of the density, makes the roundest halos of all.

**Reading:** changing how windows are weighted moves the misfit from one row to another.
Files: `spread.py`, `spread_test.py`, `mid.py`, `family.py`, `sp4b.py` and their .out files. `chk4.py` and `chk5.py` are the coordinator's separate checks of PKW4 and PKW5; both agree with the lanes.
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; m chosen by hand; footings never pooled.
