PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA18 build notes (script and stage 1)

Script: `pa18.py`. Commands, from this folder, one process, one thread:

    OMP_NUM_THREADS=1 nice python3 -I -B pa18.py ../.. stage1 --mutate   # -> pa18_stage1_MUTATE.out; last line Controls: NOT READY (K2 must fail)
    OMP_NUM_THREADS=1 nice python3 -I -B pa18.py ../.. stage1            # -> pa18_stage1.out / .json; last line Controls: READY
    OMP_NUM_THREADS=1 nice python3 -I -B pa18.py ../.. stage2            # NOT RUN by the build session; refuses unless pa18_stage1.json is READY and not a MUTATE run

Stage 1 takes about 30 s. kappa = 1/2 and 5.41 FITTED. Adopts nothing.

## How PA5 and EIM1 are imported (read-only)

- `pa5.py` and `pa5_abund.py`: by `importlib` under other module names. Both keep their main blocks under
  `if __name__ == "__main__"`, so importing them runs only definitions. `pa5.py` itself imports `pa2_lib.py`, which
  imports QX28 the same way, with `sys.argv` patched. `sys.argv` is patched here too.
- `eim1.py` has no main guard: at module level it grades and writes `eim1.json` / `eim1.out` and calls `sys.exit`.
  It is not imported. Its source text up to its first print line (`P(f"EIM1 {...`) is executed into a namespace, with
  `sys.argv` patched so that `MUT` is False. That part holds QX18's definitions (EIM1 also executes them from source),
  the inputs CSV, `Fh`, `alpha_profile`, `Mstar_factory` and the gas factories. Nothing after the cut runs.
- Every run takes a snapshot (mtime and size) of every file under the PA5, PA3, EIM1, QX28, QX18, QX5, QX12 iter 3,
  QX10 iter 2 and QX8 folders. It takes another at the end and prints the changed files. Both runs printed "none".
  `-B` and `sys.dont_write_bytecode` keep `__pycache__` from being written.

## The substitution

PA5's `hot_hosts(f)` is called unchanged. For rows G and C, each elliptical host's `Mb` array (the points at 2, 4 and
8 R_e) is replaced by EIM1's `Mstar_factory(g, "G")` or `Mstar_factory(g, "C")` evaluated at the same radii. The
galaxy `g` is EIM1's (QX18's) entry with the same name. Stars only; EIM1's gas rows are not used. The shell capacity
`C1` and sigma depend only on r and M_obs, so they are unchanged. Row K keeps PA5's own `Mbar`. Checked: the 7 names
are the same and in the same order in both lanes, R_e is identical, and EIM1's mode "K" equals PA5's `Mbar` to
2.2e-16. The three galaxies with no measured value keep alpha = 1 inside EIM1's factory (EIM1's departure 1).

## Controls (CRITERIA.md section 4)

- **K1:** row K goes through this lane's own W1 code (`galaxy_side`, `w1_row`, PA5's word rule copied verbatim; the
  rule is nested in PA5's main block and cannot be imported). Checks:
  - all four P4 combinations: m_low, m_high, gap and the three hot lows equal pa5.json to 1e-12 relative, and the words
    are identical;
  - each formatted P4 line and the held-out line appears verbatim in `pa5.out`;
  - SPARC U and D m_high and dSph m_high equal pa5.json;
  - m_abund equals pa5_abund.json (11.2501 eV, printed 11.250).

  Canonical: PULL APART gap 1.2, [m_low 10.5, X 4.52, EL 10.5, GR 3.59; m_high 8.79]. Alt: gap 1.11, [9.49, 4.4,
  9.49, 3.32; 8.56]. Held-out NOT EVALUABLE on both. PASS on both footings.
- **K2:** with capacity zero (m = 0, so C = C1 m^4 = 0 and M_f = 0 at every point, which is asserted), PA5's
  `hot_gates(...)["G3_D"]` uses reading (i), the primary reading, so d = log10(M_obs / M_base). The targets are parsed
  from the printed files:
  - EIM1's rows "G" and "C" (stars only, no gas) in `eim1.out`;
  - PA5's G3 value at m = 0.3 eV in `pa5.out` (reading (i) block). That is the only printed no-fermion value; at 0.3 eV
    the capacity is negligible.

  | footing | row | value | target | difference | result |
  |---|---|---|---|---|---|
  | canonical | K | +0.2099 | +0.210 | 0.0001 | PASS |
  | canonical | G | +0.0836 | +0.0836 | 0.0000 | PASS |
  | canonical | C | +0.1422 | +0.1422 | 0.0000 | PASS |
  | alt | K | +0.1887 | +0.189 | 0.0003 | PASS |
  | alt | G | +0.0649 | +0.0650 | 0.0001 | PASS |
  | alt | C | +0.1224 | +0.1224 | 0.0000 | PASS |

  Row K against EIM1's own row K: 0.00004 / 0.00007, for information. The two definitions of the offset agree
  structurally:
  - same Humphrey+2006 table;
  - same NFW + Hernquist M_obs and Hernquist stars with a = R_e / 1.8153;
  - same radii (2, 4, 8 R_e);
  - same law (glaw = gN/2 + sqrt(gN^2/4 + a0 gN), i.e. nu = 1/2 + sqrt(1/4 + 1/y));
  - an equal-weight mean of 21 points, which is the same as the mean of the seven per-galaxy means.

  Only the constants differ (PA5 uses GK and kpc units, QX18 uses G, Msun and kpc in SI with slightly different
  values), and that is the source of the 1e-4 differences. No tuning was done.
- **K3:** PA5's own main blocks (`pa5.py` and `pa5_abund.py`) run in memory, with the source cut just before their
  `json.dump` / file-write lines. They run through this lane's import of `pa2_lib` and QX28. Every check in the
  `checks` dicts is True and equals the committed pa5.json / pa5_abund.json:
  - pa5.py: C1, T0, KA2, MT2, KA1, MT1, KA3, MT3, C2 per footing;
  - pa5_abund.py: C3, T3, the identity checks and the identity twin.

  For information, the in-memory output of both scripts is byte-identical to the committed `pa5.out` and
  `pa5_abund.out`. PASS.
- **MUTATE:** rows G and C are given EIM1's mode-"K" (Kroupa) masses but still labelled G and C. K2 then reads
  +0.2099 / +0.1887 against +0.0836 / +0.1422 (canonical) and +0.0650 / +0.1224 (alt), so it FAILS. The twin BITES and
  the last line is `Controls: NOT READY`. K1 and K3 pass in the MUTATE run, as they should.

## Departures, readings and things to know (named plainly)

1. **K2's row-K target** is PA5's printed G3 at m = 0.3 eV (`+0.210` / `+0.189`, 3 decimals). PA5 prints no value at
   m = 0. This lane computes m = 0 exactly. The difference is below printing precision.
2. **K1 "same grid values"** is read as: identical numbers on PA5's graded grid (91 masses, 3 to 30 eV) for all four
   P4 combinations and the held-out halves. The ext grid is not recomputed (PA5's words use the graded grid only).
3. **K3 "C1 to C3 and its twins"** is read as every check PA5 recorded (pa5.json `checks` plus pa5_abund.json
   `checks`), which includes C1, C2 and C3 and all twins, plus KA1 to KA3 and the identity checks.
4. **W2 (stage-2 code):** R is taken at each X-COP cluster's outermost point in PA5's P2 best profile, reading (i)
   (the primary reading), from a copy of PA5's `host_d` loop that returns M_f. On every call it is asserted to
   reproduce `host_d`'s d to 1e-12. S = 5.41 m / m_abund(xi) with PA5's `m_abund(omega=0.1196, g=2, xi)`.
5. **W3 (stage-2 code):**
   - The abundance word applies pa5_abund's rule at the window's edges for xi = 1 and xi_N.
   - Radiation: Delta N_eff = (g/2) xi^4. The comparison with 0.3 carries a 1e-12 relative tolerance, because
     (0.3^(1/4))^4 rounds to 0.30000000000000004.
   - "Cold enough early" is PA5's P6 computation (thermal sigma at xi, PA2's lamJ and line). "The fermion is less than
     the whole cold amount" is read as S(m, xi) < 5.41, i.e. m < m_abund(xi). That cell then reads NOT EVALUABLE
     (mixed early universe), with PA5's number printed beside it as information.
   - A consequence of the literal rule, stated before stage 2: a candidate needs "cold enough early PASSES". Below
     m_abund(xi) the cell is NOT EVALUABLE, and above it PA5's P6 numbers fail by factors of tens. So the candidate line
     can only be reached if the window extends above m_abund(xi) and P6 passes there. This follows from the criteria;
     it was not tuned.
6. **W4 (stage-2 code):**
   - (a) is W3's radiation word at that xi.
   - (b) is PA5's dSph row at that m (median shift <= 0.05).
   - (c) is a stated reason.
   - (d) is NOT EVALUABLE. Printed beside it, as information and not used: Planck 2018's LCDM-processed
     sum m_nu < 0.12 eV (95 %), i.e. omega_hot < about 0.0013. The value is quoted from memory (no network was used),
     and the coordinating session should verify the citation before RESULT.md.
7. **Stage 2 also reports** reading (ii) and profile D (as PA5 did) and every row's held-out word. The word is the
   primary (reading i, profile U).
8. **Stage-2 code testing:** the stage-2 code paths were exercised once, on row K only, from a scratch harness outside
   the repository. The harness set the row list to ("K",), sent outputs to scratch, and forced row K's primary word to
   a window [X-COP edge, SPARC edge] so that the W2 to W4 branches would run. No row G or C number with a fermion was
   computed, printed or seen. `pa18.py stage2` was not run, and no `pa18_stage2.*` exists in this folder. Row-K test
   numbers, for information:
   - X-COP R at the outermost point has median 3.63 / 3.38 (range 3.39 to 5.68 / 3.13 to 5.51). R is the same at both
     edges because the ceiling does not bind at the outer points there.
   - S at m_high, xi = 1 is 4.23 / 4.12.

## Surprises in PA5's and EIM1's code

- `eim1.py` runs its whole lane, writes its outputs and exits at module level, so it cannot be imported. Hence the
  source cut.
- PA5's P4 word rule and its held-out `half_window` are nested inside its main block, so they cannot be imported. They
  are copied verbatim (`pa5_word`, `w1_row`).
- PA5's printed no-fermion elliptical mean comes from its 0.3 eV row, not from a separate no-fermion computation.
- `pa5_abund.out` prints the abundance mass as 11.250 eV; the brief's "11.25" agrees.
