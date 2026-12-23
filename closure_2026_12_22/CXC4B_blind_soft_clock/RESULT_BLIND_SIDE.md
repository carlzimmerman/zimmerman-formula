# CXC4 blind second program: the same collisions seen from the side

2026-12-23. The offset of 300 kpc lies along the line of sight. Plan and changed lines: `PLAN_SIDE.md`, written before the first graded run. What the first program found from the side is not known to me.

## Outcome

**The view matters, and it helps small halos.**

- **Plain clock, R 0.35 Mpc: WINDOW at both published speeds** (5.7 at 2,746 and 11.2 at 4,761 km/s). With cells 1.5 times finer it stays WINDOW (7.8 at 2,962 and 12.3 at 4,556). From above the same halos read SHUT at both speeds (65 and 88; CXC2 published 72 as its least).
- **Plain clock, R 0.5 Mpc: SHUT at both speeds** (206 and 213).
- **Soft clock, mu 5: SHUT at both speeds** (225 and 228). mu 6.3: SHUT at both (196 and 188).
- **Soft clock, mu 8: WINDOW by the letter at 2,719 and 3,080 km/s, but FRAGILE.** Finer cells (13.4 and 16.0) and twice the particles (13.5) all read CANNOT TELL, because the mass part goes from 10 to 12 up to 13 to 16, across its line of 11.8. I would call it CANNOT TELL. At 4,783 km/s it is SHUT (48).
- **Soft clock, mu 10: WINDOW near 3,440 and 3,870 km/s**, also with finer cells (10.9). At 2,671 it is SHUT by a hair (35.3), at 2,914 CANNOT TELL by a hair (16.3). But the map shows only ONE gas peak there, not the Bullet's two. The "gas behind" of the small half (about 570 to 620 kpc) is the distance to the other half's peak. I would not lean on it.

## Word per case, by the page's rules, kindest reading

| case | readings | least misfit (mass part) | same scene: map unsmoothed, 100 kpc, gas at 209/194 | word |
|---|---|---|---|---|
| plain clock, R 0.35, from the side | 5 | 5.7 (5.7) at 2746 km/s | WINDOW 6, WINDOW 13, WINDOW 3 | **WINDOW** |
| plain clock, R 0.5, from the side | 3 | 205.1 (65.3) at 2965 km/s | SHUT 73, SHUT 200, SHUT 199 | **SHUT** |
| soft clock, mu 5, from the side | 3 | 224.8 (92.8) at 2627 km/s | SHUT 101, SHUT 212, SHUT 208 | **SHUT** |
| soft clock, mu 8, from the side | 6 | 10.2 (10.1) at 2719 km/s | CANNOT TELL 12, CANNOT TELL 24, WINDOW 7 | **WINDOW** |
| soft clock, mu 6.3, from the side | 3 | 188.1 (64.1) at 4749 km/s | SHUT 73, SHUT 179, SHUT 180 | **SHUT** |
| soft clock, mu 10, from the side | 5 | 8.6 (8.1) at 3873 km/s | WINDOW 7, CANNOT TELL 15, WINDOW 1 | **WINDOW** |
| plain clock, R 0.35, from above | 3 | 64.6 (30.7) at 2760 km/s | SHUT 36, SHUT 62, CANNOT TELL 44 | **SHUT** |

## Every run

Galaxies 1.5e12, gas 0.17, cells 32 kpc if not said otherwise. Speeds in km/s on the sky for the side view. Masses in 1e9 Msun per square kpc. Range that counts: 2,565 to 4,977.

| case, 300 kpc off | start / free fall | sky speed | chi2 = mass + peaks | galaxy minus gas, main, small | lag main, small | gas behind, kpc | closest, kpc | lens peaks per half, main, small | residue, per cent | word |
|---|---|---|---|---|---|---|---|---|---|---|
| plain clock, R 0.35, from the side [cells 21.5 kpc] | 3.10 | 2962 | 7.8 = 7.7 + 0.1 | +0.25, +0.06 | 0.05, 0.05 | 154, 209 | 227 | 1, 1 | 0.0 | WINDOW |
| plain clock, R 0.35, from the side [cells 21.5 kpc] | 3.70 | 4556 | 12.3 = 10.6 + 1.7 | +0.17, +0.04 | 0.22, 0.12 | 183, 216 | 244 | 1, 1 | 0.0 | WINDOW |
| plain clock, R 0.35, from the side | 2.96 | 2376 | 6.2 = 6.0 + 0.2 | +0.26, +0.12 | 0.09, 0.02 | 126, 183 | 223 | 1, 1 | 0.0 | WINDOW (speed out of range) |
| plain clock, R 0.35, from the side | 3.08 | 2746 | 5.7 = 5.7 + 0.0 | +0.29, +0.10 | 0.01, 0.02 | 148, 189 | 227 | 1, 1 | 0.0 | WINDOW |
| plain clock, R 0.35, from the side | 3.70 | 4433 | 9.8 = 8.4 + 1.5 | +0.23, +0.06 | 0.17, 0.16 | 182, 219 | 246 | 1, 1 | 0.0 | WINDOW |
| plain clock, R 0.35, from the side | 3.84 | 4761 | 11.2 = 9.3 + 2.0 | +0.21, +0.04 | 0.20, 0.19 | 186, 222 | 249 | 1, 1 | 0.0 | WINDOW |
| plain clock, R 0.35, from the side | 4.60 | 6462 | 19.4 = 12.9 + 6.5 | +0.13, +0.01 | 0.40, 0.29 | 199, 238 | 263 | 1, 1 | 0.0 | CANNOT TELL (speed out of range) |
| plain clock, R 0.5, from the side | 2.24 | none | | | | | 201 | | 0.0 | no scene: falls back |
| plain clock, R 0.5, from the side | 2.52 | 1920 | 216.8 = 48.7 + 168.1 | -0.41, -0.57 | 1.48, 2.05 | 175, 225 | 215 | 1, 0 | 0.0 | SHUT (speed out of range) |
| plain clock, R 0.5, from the side | 2.73 | 2721 | 205.6 = 62.2 + 143.4 | -0.59, -0.71 | 1.38, 1.88 | 195, 241 | 224 | 1, 0 | 0.0 | SHUT |
| plain clock, R 0.5, from the side | 2.80 | 2965 | 205.1 = 65.3 + 139.8 | -0.64, -0.74 | 1.36, 1.86 | 199, 243 | 226 | 1, 0 | 0.0 | SHUT |
| plain clock, R 0.5, from the side | 3.41 | 4799 | 212.5 = 85.3 + 127.2 | -0.89, -0.89 | 1.31, 1.77 | 212, 252 | 246 | 1, 0 | 0.0 | SHUT |
| plain clock, R 0.5, from the side | 3.55 | 5137 | 210.7 = 88.4 + 122.3 | -0.92, -0.92 | 1.28, 1.73 | 216, 258 | 249 | 1, 0 | 0.0 | SHUT (speed out of range) |
| soft clock, mu 5, from the side | 2.00 | 206 | 171.7 = 33.8 + 137.9 | -0.12, -0.44 | 0.46, 2.24 | 108, 210 | 194 | 2, 0 | 1.2 | SHUT (speed out of range) |
| soft clock, mu 5, from the side | 2.42 | 2627 | 224.8 = 92.8 + 132.0 | -0.86, -1.07 | 1.57, 1.60 | 207, 249 | 216 | 1, 0 | 1.4 | SHUT |
| soft clock, mu 5, from the side | 2.50 | 2910 | 227.6 = 98.5 + 129.1 | -0.90, -1.13 | 1.56, 1.57 | 208, 253 | 219 | 1, 0 | 1.4 | SHUT |
| soft clock, mu 5, from the side | 3.14 | 4766 | 227.6 = 162.0 + 65.6 | -1.18, -1.81 | 1.33, 0.85 | 227, 496 | 242 | 1, 0 | 1.6 | SHUT |
| soft clock, mu 5, from the side | 3.25 | 5065 | 230.8 = 165.3 + 65.5 | -1.21, -1.83 | 1.33, 0.85 | 227, 496 | 245 | 1, 0 | 1.6 | SHUT (speed out of range) |
| soft clock, mu 8, from the side [cells 21.5 kpc] | 3.03 | 2683 | 13.4 = 13.3 + 0.1 | +0.15, -0.02 | 0.04, 0.06 | 145, 201 | 226 | 1, 2 | 1.5 | CANNOT TELL |
| soft clock, mu 8, from the side [cells 21.5 kpc] | 3.15 | 3041 | 16.0 = 15.5 + 0.5 | +0.12, -0.05 | 0.13, 0.06 | 155, 212 | 230 | 1, 2 | 1.5 | CANNOT TELL |
| soft clock, mu 8, from the side | 2.52 | 1086 | 5385.8 = 17.9 + 5367.9 | -0.02, +0.06 | 14.28, 0.28 | 13, 98 | 205 | 1, 3 | 1.5 | no scene: gas lag (speed out of range) |
| soft clock, mu 8, from the side | 3.03 | 2719 | 10.2 = 10.1 + 0.1 | +0.21, +0.02 | 0.04, 0.04 | 151, 222 | 226 | 1, 2 | 1.6 | WINDOW |
| soft clock, mu 8, from the side | 3.15 | 3080 | 12.0 = 11.6 + 0.4 | +0.19, -0.01 | 0.10, 0.05 | 166, 236 | 231 | 1, 2 | 1.8 | WINDOW |
| soft clock, mu 8, from the side | 3.81 | 4783 | 47.9 = 20.2 + 27.7 | +0.01, -0.09 | 0.40, 0.95 | 192, 241 | 249 | 1, 1 | 1.8 | SHUT |
| soft clock, mu 8, from the side | 3.95 | 5094 | 48.2 = 21.0 + 27.3 | -0.01, -0.10 | 0.43, 0.92 | 193, 241 | 252 | 1, 1 | 1.9 | SHUT (speed out of range) |
| soft clock, mu 8, from the side [particles x2] | 3.15 | 3151 | 13.5 = 13.2 + 0.4 | +0.13, +0.01 | 0.11, 0.06 | 148, 209 | 230 | 1, 2 | 2.2 | CANNOT TELL |
| soft clock, mu 6.3, from the side | 2.32 | none | | | | | 202 | | 1.3 | no scene: falls back |
| soft clock, mu 6.3, from the side | 2.61 | 1834 | 231.3 = 31.9 + 199.4 | -0.16, -0.34 | 0.95, 2.59 | 157, 223 | 215 | 1, 0 | 1.9 | SHUT (speed out of range) |
| soft clock, mu 6.3, from the side | 2.85 | 2716 | 195.8 = 42.7 + 153.1 | -0.33, -0.49 | 1.10, 2.15 | 187, 241 | 225 | 1, 0 | 1.4 | SHUT |
| soft clock, mu 6.3, from the side | 2.90 | 2863 | 190.2 = 44.7 + 145.5 | -0.35, -0.52 | 1.09, 2.08 | 189, 248 | 227 | 1, 0 | 1.5 | SHUT |
| soft clock, mu 6.3, from the side | 3.58 | 4749 | 188.1 = 64.1 + 123.9 | -0.63, -0.72 | 1.15, 1.84 | 206, 264 | 247 | 1, 0 | 1.7 | SHUT |
| soft clock, mu 6.3, from the side | 3.70 | 5043 | 187.5 = 65.9 + 121.5 | -0.65, -0.73 | 1.16, 1.81 | 209, 267 | 250 | 1, 0 | 1.8 | SHUT (speed out of range) |
| soft clock, mu 10, from the side [cells 21.5 kpc] | 3.15 | 3309 | 10.9 = 7.0 + 3.9 | +0.77, -0.06 | 0.38, 0.07 | 142, 583 | 229 | 1, 1 | 1.9 | WINDOW |
| soft clock, mu 10, from the side | 2.36 | 1847 | 2224.2 = 27.3 + 2196.9 | -0.25, -0.04 | 2.95, 8.65 | 59, 36 | 192 | 1, 1 | 2.5 | no scene: gas lag (speed out of range) |
| soft clock, mu 10, from the side | 2.83 | 2671 | 35.3 = 12.3 + 23.0 | +0.59, -0.22 | 0.93, 0.08 | 100, 622 | 217 | 1, 1 | 1.8 | SHUT |
| soft clock, mu 10, from the side | 2.95 | 2914 | 16.3 = 8.3 + 8.0 | +0.75, -0.11 | 0.55, 0.06 | 128, 597 | 221 | 1, 1 | 2.5 | CANNOT TELL |
| soft clock, mu 10, from the side | 3.15 | 3443 | 8.9 = 7.4 + 1.5 | +0.83, -0.09 | 0.24, 0.03 | 152, 570 | 229 | 1, 1 | 1.9 | WINDOW |
| soft clock, mu 10, from the side | 3.30 | 3873 | 8.6 = 8.1 + 0.5 | +0.81, -0.12 | 0.14, 0.01 | 159, 568 | 234 | 1, 1 | 1.9 | WINDOW |
| plain clock, R 0.35, from above | 2.96 | 2375 | 67.4 = 27.8 + 39.6 | -0.09, -0.27 | 0.77, 0.95 | 126, 196 | 223 | 1, 1 | 0.0 | SHUT (speed out of range) |
| plain clock, R 0.35, from above | 3.08 | 2760 | 64.6 = 30.7 + 33.8 | -0.13, -0.34 | 0.68, 0.91 | 145, 207 | 227 | 1, 1 | 0.0 | SHUT |
| plain clock, R 0.35, from above | 3.70 | 4362 | 86.6 = 43.2 + 43.4 | -0.32, -0.51 | 0.85, 0.96 | 193, 227 | 246 | 1, 1 | 0.0 | SHUT |
| plain clock, R 0.35, from above | 3.88 | 4771 | 87.7 = 46.2 + 41.5 | -0.36, -0.55 | 0.84, 0.93 | 198, 231 | 250 | 1, 1 | 0.0 | SHUT |
| plain clock, R 0.35, from above | 4.60 | 6246 | 84.0 = 53.4 + 30.7 | -0.44, -0.66 | 0.75, 0.78 | 200, 233 | 263 | 1, 1 | 0.0 | SHUT (speed out of range) |

## Why the side view is kinder (my reading, not a test)

Halos that pass side by side press on each other in a layer between them. From above one looks along that layer, so its mass piles up near the gas. From the side one looks through its face, so it is spread thin. For R 0.35 the map then holds 0.8 to 1.0 in the middle, 1.7 at the main galaxy and 1.0 at the small one. For R 0.5 and mu 5 the halos overlap more: one lump sits in the middle (1.6 to 2.4) and the small galaxy has no lens peak on its side.

## Checks

- A head-on pass of bodies reads the same from the side and from above (1.5 and 1.5).
- Bodies that pass at 300 kpc read WINDOW from the side in three tries (0.3 to 1.2).
- The plain clock of 0.35 Mpc from above comes near CXC2's least misfit (65 against 72).
- Momentum of one half is kept to 1.4 per cent or better. The residue of the hold equation is at most 2.5 per cent (mu 10) and 2.2 or less elsewhere; the page allows 2. The plain clock has none by construction.

## What is weak

- Only the offset of 300 kpc was looked at from the side. Head on, both views are the same, and there every clock that I ran is SHUT (least misfit in the range 217, at mu 8). R 0.35 head on was not run by me.
- The mass part of the WINDOW readings in range is 5.7 to 11.6; its line is 11.8. For R 0.35 it reaches 9.3 to 10.6 at the higher speed. The peaks part is small there.
- Other tilts between side and above were not read. Alt was not made. No FRAGILE rows other than finer cells and twice the particles; the same maps smoothed by 0 and 100 kpc are in the table of words.
- For R 0.35 the map smoothed by 100 kpc reads WINDOW only at 2,746 (12.7). At 4,433 and 4,761, and in both runs with finer cells, it reads CANNOT TELL (19 to 26). By the page's own rule that makes this WINDOW FRAGILE too.
- Starts for the small halos are 3 to 4 times free fall.
- The extra finer runs at mu 8 and 10 and the run with twice the particles were chosen after the first side results.

CXC4 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
