"""SNS1 library: the supply of calm charge from what stellar winds threw out, X = 5.41 (1 + thrown out / (stars + gas)). No free number (FROZEN_CRITERIA.md).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D24 = os.path.dirname(HERE); REPO = os.path.dirname(D24); STORE = os.path.join(REPO, "_external_data", "sns1"); G_ = 4.30091e-6; A0_ = dict(canonical=2888.307771, alt=3490.54384); FT = ("canonical", "alt")
ALIVE, LOST = .6, .65                                   # share of formed stars still there; share of what is thrown out that stays out (Muratov et al. 2015: 60 to 70 per cent)
def thrown(ms, mg, law, ft):
    """ordinary matter thrown out for good over all the stars ever formed, Msun; ms = stars there now, mg = 1.33 HI"""
    law, _, f = law.partition(":"); f = float(f) if f else LOST
    if law == "turned": ms = mg; law = "muratov"        # sabotage: in step with the gas
    if law == "muratov": return f * 3.6 / .65 / ALIVE * ms * (ms / 1e10) ** -.35        # eta = 3.6 (m / 1e10)^-0.35, added up from 0 to ms
    if law == "pandya": return f * 10 ** 4.3 / .55 / ALIVE * ms ** .55                    # eta = 10^4.3 m^-0.45
    if law == "energy": E = 1e49 / 1.98841e33 / 1e10; return f * 2 * .3 * E / (9 * np.sqrt(G_ * (ms + mg) * A0_[ft])) * 2 / ALIVE * ms      # eta = 2 e E / (3 V)^2, V^2 going as root m
    raise ValueError(law)
def X(ms, mg, law, ft): return 5.41 * (1 + thrown(ms, mg, law, ft) / (ms + mg))
ROWS = [("main", "muratov", {}), ("nothing falls back", "muratov:1.0", {}), ("half of the main", "muratov:0.325", {}), ("Pandya 2021 loading", "pandya", {}), ("energy only", "energy", {}), ("growth 0.5", "muratov", dict(am=.5)), ("growth 1", "muratov", dict(am=1.)), ("runs of 1e10 alone", "muratov", dict(mm=(1e10,))), ("runs of 1e11 alone", "muratov", dict(mm=(1e11,))), ("sabotage, by gas", "turned", {}), ("with late growth 0.47", "muratov", dict(lam=.47)), ("check, eta 2", 2., {})]
END = "SNS1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
