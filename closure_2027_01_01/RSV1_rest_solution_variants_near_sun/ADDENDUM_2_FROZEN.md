# RSV1 addendum 2 (frozen, committed alone before its program is run): let the inner mass (bulge and bar) carry the rotation speed, so that the layers near the Sun can be light

2027-01-01. Written while addendum 1 was running, after about 20 of its 72 layouts were seen (declared): under the action
on record McMillan's own baryons give v_c(R0) = 215.7 / 220.9 km/s only (canonical / alt), below the 222 to 240 window;
every layout seen that reaches 222 has Phi400 of 420 or more, and the lightest seen (thick layers, s = 0.85, local surface
density 46) has 362.6 / 381.5 but v_c(R0) 206 / 212. Phi400 runs at about 1.5 times its Newtonian value in all of them.
So a layout that works needs the rotation speed at the Sun to come from mass well inside the Sun's circle, while the local
layers are as light and as thick as published ranges allow. Information only; adopts nothing; no gate word moves.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Cold dark energy, never a particle.

## The search (frozen)

Action as on record (AQUAL, mu = x/(1+x) - 0.003, ODF1's solver, f = 1, 4000 kpc). McMillan 2017's row with: bulge
density times b in {1.0, 1.5, 2.0} (McMillan's bulge is about 0.9e10 Msun; published stellar bulge-plus-bar masses run to
about 1.9 to 2.0e10, Portail et al. 2017, Bland-Hawthorn and Gerhard 2016, so b = 2 is at the top of the range); thin-disc
Rd1 in {2.15, 2.0}; thick-disc Rd2 = 2.0; each disc's mass held then times s in {0.85, 1.0, 1.15}; the page's B2 layers
(0.35, 1.08, HI 0.15, H2 0.08); gas surface densities unchanged. 3 x 2 x 3 = 18 layouts per footing.

Same outputs, lines and words as addendum 1: **WORKING LAYOUT FOUND** (Phi400 <= 313.8, v_c(R0) in 222 to 240 km/s,
baryon surface density within 1.1 kpc in 40.3 to 53.9 Msun/pc^2), **ONLY W-B** (the same with 335.3), **NONE INSIDE THE
RANGES** otherwise, with the best case and its distance. v_c at 5, 12, 16 kpc printed against Eilers et al. 2019 (about
226, 221, 212 km/s): a layout that keeps R0 but falls more than 10 km/s below Eilers at 12 or 16 kpc is named
"KEEPS R0 ONLY" beside its word.

## Known answers and sabotage

- K-B1: at b = 1, (2.5, 3.02), McMillan's layers, s = 1 the harness gives Phi400 460.0 / 482.9 within 0.2 %.
- K-B2: the bulge mass integrated numerically at b = 2 is twice McMillan's within 1e-3.
- S-B1: b not applied must make K-B2 fail.

Program `rsv1_addendum2.py`, outputs `rsv1_addendum2.out`, `rsv1_addendum2.json`.
