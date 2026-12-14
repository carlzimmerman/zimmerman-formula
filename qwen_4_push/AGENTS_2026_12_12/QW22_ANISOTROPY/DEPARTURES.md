# QW22_ANISOTROPY — DEPARTURES

- **D1 measurement.** QW21's set-up (`qw21.py` at 02911971b1, up to `rows = []`) is executed read-only. The
  window loop is re-implemented in `qw22.py` line for line from QW21, so that each group's surviving
  tracers are kept. The per-half bias mocks use the generator seeded 22.
- **D2 the frozen word is NO-DATA; a diagnostic was added after (PRINTED, NOT GRADED).**
  - Only 1,643 groups have N_ap >= 10, against the frozen floor of 2,000. Both footings therefore read
    NO-DATA, and both K2 twins stop at the same floor ("K2a FAIL", "K2b FAIL" in their files mean
    NO-DATA, not lost power).
  - `qw22_diag.py` runs the unchanged measurement and fit with the floor lowered to 1,000, for the real
    residuals and both twins, and prints the result. It changes no word.
  - The floor was not lowered in the graded file. Re-registering the floor is Carl's call.
- **D3 footings.** The footings differ by a constant in the residual. Both are computed, and the
  diagnostic prints canonical.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
