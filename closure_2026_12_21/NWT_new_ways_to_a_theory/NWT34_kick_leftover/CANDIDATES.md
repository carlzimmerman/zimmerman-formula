# NWT34 CANDIDATES: every choice, written before any script or number of this lane

Committed alone. Information only: adopts nothing, moves no gate word. a0 does not enter, so nothing here depends on a footing.

## 0. Record check (done before this file)

- CK2: no term of the adopted action gives a kick; the kick is a postulate. CK4: forest, growth, early galaxies; its lensing row has no power.
- L388: 3 boxes, 100 Mpc/h, 0.39 Mpc/h cells, cold part Newtonian, kicked at rate 10 H where 1.5 Om(a) delta > 5 on the mesh. It is not a kick at a halo edge: the trigger fires near turnaround. Retention is within 1 Mpc/h (comoving) of the no-kick peaks; masses in Msun/h.
- CFG118 has an exact shell-crossing code (no kicks, static baryons, self-similar start). Read, not reused: too slow for a grid of about a thousand runs.
- **Seen by accident:** the L388 and L366 files this lane was told to read print a cluster retention range (0.286 to 0.768) that an older reading asked for; the session's memory index also has one line on how much more than their stars lenses need. Neither is used in any choice below. No file on the forbidden list was opened.

## 1. The shell code

- Physical coordinates, Om 0.315, OL 0.685, h 0.674, Ob h^2 0.02237, sigma8 0.811, n_s 0.965 (Eisenstein-Hu no-wiggle power for sigma(M)). No radiation.
- Shells carry the cold part only. Acceleration: -G [M_cold(<r) + M_b(<r,t)] r/(r^2+eps^2)^(3/2) + OL H0^2 r + j^2/r^3; eps = 0.002 R200 today.
- M_cold(<r) from a fine logarithmic grid rebuilt every global step, extrapolated to second order in time; each shell sub-steps by its own orbital time. Shells cross freely.
- **Start:** z 60, exact growing mode. Each enclosed mass M has linear overdensity d0(M) (scaled to today). Inside M0: collapse redshift from the Correa et al. (2015) mean accretion history, M(z) = M0 (1+z)^alpha exp(beta z), alpha and beta from sigma(M); d0 = 1.686 D(0)/D(z_c). Outside M0: mean of a random walk held below the barrier, d0 = 1.686 - sqrt(mu^2 + (8/pi) s (1 - s/S0)), s = S0 - S(M), mu = 1.686 s/S0.
- **Edge:** the sphere holds 30 M0; a reflecting comoving wall (peculiar speed reversed) stands for the neighbours. The path of a bit that hits the wall is continued freely for the thrown-out profile.
- Shell masses are graded: fine at the centre, coarse outside.
- **Angular momentum:** at its turnaround time each shell gets a random tangential speed, two Gaussian components of size kap sqrt(G M / r_ta), kap = k0 (M/M0)^p. k0 and p are chosen, for each M0, only by the no-kick lump's distance from the NFW profile. Kicked runs are not looked at while choosing.
- **Baryons:** ratio Ob/Oc of the no-kick cold mass outside R200(t). Inside R200(t): a galaxy of mass f_g M200(t) (Hernquist, scale 0.01 R200(t)), the rest gas with density (1 + (x/0.1)^2)^(-1.2), x = r/R200(t), so that the total at R200 is the cosmic share. f_g: 0.001, 0.005, 0.03, 0.03, 0.012, 0.007 and 0.005 at 1e10, 1e11, 1e12, 3e12, 1e13, 1e14 and 1e15 Msun, straight lines in log. The same baryons with and without a kick. For the NFW check baryons follow the cold part.
- M0 grid: 1e10, 3e10, 1e11, 3e11, 1e12, 3e12, 1e13, 3e13, 1e14, 3e14, 1e15, 2e15 Msun (M200 critical). z 1 and 2 are the same lumps earlier, indexed by their mass then.
- Kept share: cold mass inside a radius with a kick over that without, radii taken from the no-kick lump, averaged over the last 5 per cent of the time and over at least 2 seeds. Same start and same tangential speeds with and without a kick.
- Thrown-out part: bits inside R200 without a kick and outside with it.

## 2. The kicks

**Small lumps before the main one.** Each bit has a random walk in S = sigma^2(M) starting at its own shell. Its highest point below S(M_min) says when it first sat in a lump above M_min and how heavy that lump was (exact sampling: arcsine law for the place, Rayleigh for the height).
- K1: kicked at the earlier of (i) crossing R200(t) of the main lump, if that lump is above M_min; (ii) entry into a smaller lump m above M_min. If m exceeds half the main lump, (i) alone counts. A lump that never exceeds M_min kicks nothing.
- K2: every bit at z_k. K3: every bit at a random time, exp(-t/tau) from the Big Bang.
- In the main lump the kick is simply added to the bit's velocity in a random direction and the code does the rest.
- In a smaller lump the bit must first leave it:
  - at entry (K1): infall speed v200(m), escape speed sqrt(2) v200(m): v_out^2 = v_k^2 + 2 v_k v200 mu - v200^2, mu random in (-1, 1);
  - inside (K2, K3): own speed 1.05 v200, escape speed 2.6 v200, same rule; m drawn from the first crossing of the walk at that time.
  - If v_out^2 <= 0 the bit stays in the small lump and its path in the main one is unchanged. Otherwise v_out in a random direction.
- **Brackets for the small lumps:** H (hold nothing: v_out = v_k), S (CK4's rule: bits at rest, escape speed 2.69 v200), N (no kicks in small lumps, only at the main lump's edge; K1 only). Primary is E, the rule above.
- Grid: v_k 200, 300, 400, 500, 550, 600, 700, 800, 1000 km/s; M_min 1e10, 1e11, 1e12; z_k 0.3, 0.5, 1, 1.5, 2, 3; tau 3, 5, 10, 15, 20, 30, 50 Gyr.

## 3. Checks before any prediction

- C1 a single shell collapses at its set time (1 per cent). C2 a Plummer sphere in balance stays put (3 per cent) and keeps its energy. C3 energy of a no-kick run with baryons following the cold part, counting what the tangential speeds add (1 per cent of the total binding energy). C4 twice the shells, half the step, finer grid: kept share moves by less than 0.03.
- C5 no kick: M200 within 20 per cent of M0, cumulative mass within 20 per cent of NFW (Dutton and Maccio 2014 concentration) at 10 (where above 0.02 R200), 30, 100, 300 kpc inside R200 and at R2500, R500, R200; z 0 graded, z 1 and 2 printed.
- C6 L388, a mode with nothing fitted: trigger when the linear overdensity reaches the value of a spherical lump of overdensity 5/(1.5 Om(a)); smallest mass that can fire it = that density in a sphere of 0.5 Mpc/h comoving (two cloud-in-cell windows of 0.39 Mpc/h); delay rate 10 H; force softening 0.35 Mpc/h comoving, also in the small lumps; no galaxy, baryons follow the no-kick cold part; retention inside 1 Mpc/h at the median M(<1 Mpc/h) of each of L388's bins. All 16 values within 0.10.
  At most two repairs, each physical, each named in DEPARTURES.md, and each tried repair counted. If 16 of 16 is not reached the word is NOT RELIABLE and the grid is not run.

## 4. Cosmology lines

- CK4's solver and gates executed as they stand on CK4's own background: forest ratio at z 2, 3, 4 at least 0.90; GF; GEB (if more than 0.001 has escaped by z 7.05, sigma is recomputed with the suppressed power). Lensing with the corrected kernel is quoted only.
- Only the source of escaped bits changes. K1: CK4's production, with the escaping share and speed from rule E; brackets A (CK4's harsh) and B (CK4's 2.69). K2, K3: all matter converts at z_k (spread over 0.02 in ln a) or at rate exp(-t/tau)/tau; the part in lumps (Sheth-Tormen, CK4) may be held by the inside rule.
- A kick survives if forest, GF and GEB pass on rule E. Survival on the brackets is printed next to it.
- Printed: sigma8 ratio, power ratio at k 0.1, 1, 5 h/Mpc today (linear).

## 5. Word and MUTATE

SURVIVING KICKS if at least one grid point survives on rule E and section 3 holds; NO KICK SURVIVES COSMOLOGY; NOT RELIABLE. MUTATE: v_k read as v_k/3 must move the kept shares and the surviving region; exit 1.
