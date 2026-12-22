# HSX3 RESULT: NO HEALTHY CANDIDATE (four NO-GO, one NOT EVALUABLE)

Route C asks whether the cold dark energy can be a field of its own for SHO25's model A, with its own kinetic structure. The
field would have to keep model A healthy and still not let the law count the pull twice. No candidate tried here does both.
- C-a (the |A| key), C-a2 and C-b are closed by new computations.
- C-c is closed by the record.
- C-b2 (a density band) is not decided. It fails SPARC whenever its soft phase clumps like dust; the case that stays open
  rests on premises this lane could not compute.
- The control S1 (plain dust) reproduces the double count on all three rows.

Information only. Adopts nothing. No gate word moves. kappa = 1/2, 5.41 and L* are FITTED. The two footings are never pooled.
Numbers are given as canonical / alt.

## Words

| candidate | word | class | deciding numbers (canonical / alt) |
|---|---|---|---|
| C-a: stiffness rises with the clock's \|A\| (quartic onset) | **NO-GO** | health and forest together force cold field into galaxies | Every potential minimum has A = 0, so the stiffness there is the web's. R13 caps the web's stiffness at s_f = 2.77e33 SI. H1 at cluster and galaxy centres caps how fast 1/s may fall with \|A\|^2, so s(A) <= 3.4e33 / 3.8e33 up to A = a0. The least cold field this allows in SPARC: G10a rms **0.340 / 0.361** (line 0.0660). All 4 variants fail. |
| C-a2: the same key with quadratic onset | **NO-GO** | FRW ghost (FMC5's R line) | On FRW at recombination, the key subtracts at least 4.7e13 from the clock's alpha. The law's alpha is at most 2. |
| C-b: stiffness rises monotonically with the field's own density | **NO-GO** | epoch map: a density key cannot tell a galaxy today from the web at z ~ 12 | SPARC tolerates a uniform cold density of at most 665 / 506 rho_crit. The web had that density at z = 12.6 / 11.4. To empty three quarters of SPARC, c_s >= 40 / 42 km/s is needed there. Cold amplitude at 10/Mpc, z = 5.4, as a fraction of dust's: **-0.031 / -0.036** (line >= 0.95). |
| C-b2: stiff only in a density band (a wall) | **NOT EVALUABLE** | hysteresis: halos that collapsed before the web crossed the band keep soft cold field | Best SPARC rms over the wall densities, with the soft phase's smallest halo at 1e-6 Msun: 0.086 / 0.098. At 1 Msun: 0.076 / 0.085. Both fail. At 1e6 Msun: 0.061 / 0.066, which passes canonical and sits on the line for alt. Not computed: the band's own transfer, G11a, G13a and G14, survival of the kept clumps, and the smallest soft halo. |
| C-c: form C's keep-out coupling, as on record | **NO-GO** | record | FMC5 hysteresis: a keep-out potential that rises in place exerts no force, so every galaxy ends in the cold phase. The \|A\| step is FMC2 / FMC5's R line. New Lean lemma `no_force_constant_potential`, with its contrast `pressure_pushes`. |
| S1: dust (control) | reproduced | double count | G10a 0.1051 / 0.1199. G11a 1831.8 / 2514.5. G13a Z -19.90 (h0672), equal to DCS1. |

## C-a's argument in plain words

1. The cold field's pressure is P = mu^2 / (2 s). Its density is n = mu / s. If the stiffness s rises with |A|, the field
   takes alpha away from the clock: dalpha_T = -8 pi G n^2 s' = 8 pi G mu^2 d(1/s)/dw, with w = |A|^2 (sympy, section 1).
2. H1 (no ghost) needs alpha_law - |dalpha| > 0 at every point of every equilibrium. So 1/s may fall with w no faster than
   alpha_T / (8 pi G mu^2). Inside deep wells mu is large, so 1/s barely falls (Psi is 1e-38 at 0.3 a0, against
   1/s_f = 3.6e-34).
3. At A = 0, which holds at every system centre and on the web under premise (b), R13 gives 1/s(0) >= 1/s_f.
4. So the field stays soft up to A ~ a0. The least cold density the field can hold in a galaxy is then mu (1/s_f - Psi).
   Lean `ca_no_go` proves this step by the mean value theorem.
5. That least cold field, put through the SPARC grader, fails G10a.

Lower bound on the SPARC rms, by variant (H1 is checked on baryon-only law fields, which is generous):

| variant | canonical | alt |
|---|---|---|
| field ends at r_ta (primary) | 0.3403 | 0.3609 |
| field ends at r_ta, cold mass capped at 5.41 M_b | 0.1471 | 0.1620 |
| field ends at 0.5 r_ta | 0.2913 | 0.3121 |
| field ends at 0.25 r_ta | 0.2440 | 0.2612 |

**C-a statics (information only, no key and no health).** A constant stiffness inside r_ta has no static cluster
equilibrium up to v_s = 4000 km/s: the cold mass runs away. At 5657 km/s, G13a gives Z +3.08 / +2.67 canonical (fail) and
+1.82 / +1.46 alt (pass, FITTED). SPARC gives 0.0541 / 0.0537, and G11a gives 118.7 / 91.1 against the line 73.68 (fail).
The bare law gives G11a 127.0 / 95.1. A stiffness that high on the web would break R13 (13 km/s) many times over.

## Which rows depend on which premise

- **(b), the stabiliser premise** (the clock is geodesic on the web, A = 0 there): C-a's bound uses s(0) at the web.
  Under premise (a) the web's A is 0.215 / 0.194 a0 at z = 2. Psi is still below 1e-37 there, so the same bound holds;
  C-a's word does not depend on the premise. G14 for a cold field that is dust on the web is the FMC2 picture and holds
  only under (b).
- **(a), SHO30's constant lambda in its window**: G14 fails as SHO30 found (4.4 to 6.5 times at z = 2), whatever the
  cold candidate does. A cold field could take the law off the web only with a web sound speed of 2557 / 2811 km/s,
  against R13's 13 km/s.
- **No premise needed**: C-a2's ghost (FRW), C-b's transfer, the S1 control, and C-c's hysteresis lemma.

## Not computed

- C-b2's own linear transfer through the band, and its G11a, G13a and G14 rows.
- The keyed C-a on G13a with self-consistent statics. The first runs diverged at the soft centres (DEPARTURES D2). The
  decisive C-a test is the H1 + R13 bound instead.
- H2 / H3 and moving bodies for the clock (HSX2's lane).
- Massive field quanta: none were tried, so there is nothing for Carl's ruling.

## Checks

- `hsx3.py`: 0 FAIL. `MUTATE=1` drops R13, so the web's stiffness is free. C-a's word then changes to NOT DECIDED BY
  THIS BOUND, 8 checks fail, exit 1.
- Lean `HSX3.lean`: 13 theorems, standard axioms only, exit 0.
- `HSX3_MUTATE.lean`: 13 altered statements, 13 errors, exit 1.
- G13a harness: the S1 and bare-law profiles equal DCS1's (DL0 +4.759).
- G11a harness: K0 equals 199.1118 / 195.8267 to 1e-9, and S1 equals DCS1's.

Files: CANDIDATES.md (committed alone, f6d56f53b7), hsx3.py / hsx3.out / hsx3.json, hsx3_MUTATE.out / json, hsx3_g13a.py /
out / json, hsx3_g11a.py / out / json, HSX3.lean, HSX3_MUTATE.lean, compile.txt, compile_MUTATE.txt, DEPARTURES.md,
cache_g13a/ (the 23 MB PROF cache is not committed; rerun hsx3_g13a.py to rebuild it).
