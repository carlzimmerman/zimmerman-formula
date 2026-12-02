"""Check the local scalar kinetic eigenvalue with TK1 polarization restored."""
import hashlib
import json
import math
from pathlib import Path
import sys

import sympy as sp


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
TRACK = ROOT / "closure_2026_11_10/TK1_expansion_keyed_dust/tk1_a3.json"
KR = ROOT / "closure_2026_11_08/KR1_running_k_mass/kr1.json"


def algebra():
    # The rescaled proper-frame action is 2K times the kinetic quadratic form.
    z, alpha, shift, h, u, v, x, wave = sp.symbols("z alpha B H U V X k")
    comoving = z - h * alpha
    trace = 3 * comoving + shift
    form = (-3 * comoving**2 - 2 * comoving * shift + u * trace**2
            - 2 * v * alpha * trace + (x + wave**2) * alpha**2)
    solution = sp.solve(sp.diff(form, shift), shift)[0]
    block = sp.hessian(form.subs(shift, solution), (z, alpha)) / 2
    a = 3 - 1 / u
    b = -3 * h - (v - h) / u
    c = x + wave**2 + 3 * h**2 - (v - h)**2 / u
    assert (block - sp.Matrix([[a, b], [b, c]])).applyfunc(sp.simplify) == sp.zeros(2)
    assert sp.simplify(sp.limit(a - b**2 / c, wave, sp.oo) - a) == 0

    # Reproduce the previously varied, P-frozen ADM kinetic Hessian at k=0,
    # after setting local proper time N0=1/Q, with a/N0 mode normalization removed.
    old = (3 * u * x - 3 * v**2 - x) / (u * x - v**2 + 2 * v * h + (3 * u-1) * h**2)
    assert sp.simplify((a - b**2 / c).subs(wave, 0) - old) == 0
    scale = sp.symbols("s", positive=True)
    blend = scale**4 / (1 + scale**2)**2
    assert sp.simplify(sp.diff(blend, scale, 2)
                       - 12 * scale**2 * (1-scale**2) / (1+scale**2)**4) == 0


def comparison(event):
    h0 = 67.4 / 299792.458
    theta0 = .1 * h0
    h = event["H"] * h0
    q = event["Qm1"]
    s = 3 * h / theta0
    m2 = 1e-6 + 3e4**2 * s**4 / (1 + s**2)**2
    dm2 = 3e4**2 * 4 * s**3 / (theta0 * (1 + s**2)**3)
    ddm2 = 3e4**2 * 12 * s**2 * (1-s**2) / (theta0**2 * (1+s**2)**4)
    u = q**2 * ddm2 / 2
    v = (1 + q) * q * dm2
    x = (1 + q)**2 * m2
    assert math.isclose(-2*u, event["lam"], rel_tol=1e-12)
    assert 0 < u < 1/3
    threshold = (v-h)**2 / u - x - 3*h**2
    assert threshold > 0
    wave = 2 * math.pi * 1e6  # one parsec in Mpc^-1
    a = 3 - 1/u
    b = -3*h - (v-h)/u
    c = wave**2 - threshold
    assert c > 0 and a - b**2/c < 0
    return dict(theta_over_theta0=s, Qminus1=q, K_Fthetatheta=u,
                time_relative_GR_turnaround_Myr=event["minus_t_ta_GR_Myr"],
                UV_dimensionless_kinetic=a, kinetic_at_1pc=a-b**2/c,
                all_shorter_negative_wavelength_pc=2*math.pi*1e6/math.sqrt(threshold))


def run(path):
    algebra()
    tr, kr = (json.loads(p.read_text()) for p in (TRACK, KR))
    maxmass = 2 * math.pi / .234
    minratio = 630.957 / maxmass
    result = dict(turnaround_mass_ceiling_per_Mpc=maxmass, minimum_mass_ratio=minratio,
                  minimum_squared_response_ratio=minratio**2, checks={})
    for f in ("canonical", "alt"):
        event = tr[f]["A3"]["primary_zta2"]["events"]["lam_zero"]
        result["checks"][f] = comparison(event)
        result["checks"][f]["D0_M_at_target_density"] = kr["footings"][f]["D0"]["GC"]["M_ta"]
        result["checks"][f]["D0_minimum_switch_ratio"] = (
            result["checks"][f]["D0_M_at_target_density"] / maxmass)
    result["input_sha256"] = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                              for p in (TRACK, KR, Path(__file__).resolve())}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result["checks"], indent=2))


if __name__ == "__main__":
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "environment_run/results.json")
