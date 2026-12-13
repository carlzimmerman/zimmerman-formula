"""TWIN T3 (must FAIL on content): claims the frozen C6 residual is temporally converged,
i.e. the 3-snapshot adaptive-dt estimate at N_lambda=240 agrees with the 9-snapshot
fixed-dt estimate to within 5%. The window holds only a few adaptive steps, so it does not."""
import math
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402
import qw5_cont_core as qc  # noqa: E402

DT8 = np.array([1.0 / 280.0, -4.0 / 105.0, 1.0 / 5.0, -4.0 / 5.0, 0.0,
                4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0])
bench = qc.load_benchmark()
R0 = bench["canonical"]["x_ta"]
eta = bench["canonical"]["eta"]
tau_c = math.sqrt(R0 ** 3 / 101.0)
tau0 = 0.30 * tau_c
delta = 0.02 * tau_c


def bulk_grid(snaps):
    spans = [(float(s[0].min()), float(s[0].max())) for s in snaps]
    lo = max(s[0] for s in spans)
    hi = min(s[1] for s in spans)
    m = 0.02 * (hi - lo)
    return qc.fc.geo_grid(lo + m, hi - m, 600)


eng = qc.fc.Engine(lam_max=100.0, R0_x=R0, family="E1", eta0=eta, footing="canonical",
                   n_lambda=240, n_x=481, wall_cap=300.0)
keys = [tau0 - delta, tau0, tau0 + delta]
snaps = {}
si = 0
while eng.stop is None and eng.tau < tau0 + delta:
    eng.step_once()
    while si < len(keys) and eng.tau >= keys[si]:
        snaps[keys[si]] = (eng.X.copy(), eng.V.copy(), float(eng.tau))
        si += 1
k = sorted(snaps)
grid = bulk_grid([snaps[i] for i in k])
qa, va = qc.reconstruct_spline(eng.lam, snaps[k[0]][0], snaps[k[0]][1], grid)
qb, vb = qc.reconstruct_spline(eng.lam, snaps[k[1]][0], snaps[k[1]][1], grid)
qcv, vcv = qc.reconstruct_spline(eng.lam, snaps[k[2]][0], snaps[k[2]][1], grid)
r_frozen, _, _ = qc.continuity_residual(qa, va, qb, vb, qcv, vcv, grid, k[2] - k[0])

eng2 = qc.fc.Engine(lam_max=100.0, R0_x=R0, family="E1", eta0=eta, footing="canonical",
                    n_lambda=240, n_x=481, wall_cap=300.0)
dtf = tau_c / 2000.0
k9 = [tau0 + j * 0.25 * delta for j in range(-4, 5)]
sn9 = {}
si = 0
while eng2.stop is None and eng2.tau < tau0 + delta:
    eng2.dt = dtf
    eng2.step_once()
    while si < len(k9) and eng2.tau >= k9[si]:
        sn9[k9[si]] = (eng2.X.copy(), eng2.V.copy(), float(eng2.tau))
        si += 1
kk = sorted(sn9)
qs = [qc.reconstruct_spline(eng2.lam, sn9[i][0], sn9[i][1], grid)[0] for i in kk]
vs = [qc.reconstruct_spline(eng2.lam, sn9[i][0], sn9[i][1], grid)[1] for i in kk]
dtu = float(np.mean(np.diff([sn9[i][2] for i in kk])))
Qt = np.zeros_like(qs[4])
for c, q in zip(DT8, qs):
    if c != 0.0:
        Qt = Qt + c * q / dtu
VQx = vs[4] * np.gradient(qs[4], grid)
rf = Qt + VQx
r_fixed = float(np.max(np.abs(rf))) / max(1.0, float(np.max(np.abs(VQx))))
rel = abs(r_frozen - r_fixed) / max(r_frozen, 1e-300)
print(f"frozen 3-snapshot bulk residual={r_frozen:.4e}; 9-snapshot fixed-dt={r_fixed:.4e}; "
      f"relative difference={rel:.3f}")
assert rel <= 0.05, (f"TWIN T3 CLAIM FALSE: the frozen C6 residual is NOT temporally converged "
                     f"(frozen {r_frozen:.3e} vs fixed-dt {r_fixed:.3e}, rel diff {rel:.1%})")
print("TWIN T3 unexpectedly PASSED")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
