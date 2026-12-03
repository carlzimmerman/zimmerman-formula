"""Flat exterior drift and minimum interface acceleration for a stationary clock."""
from hashlib import sha256
import json
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
FIT = ROOT / "closure_2026_11_07/F1A_primary_cmb_audit/f1a.json"
KR1 = ROOT / "closure_2026_11_08/KR1_running_k_mass/kr1.json"
PHASE = HERE.parent / "family_clock/phase_run/results.json"
mp.mp.dps = 60
C = mp.mpf("299792.458")
MPC_KM = mp.mpf("3.0856775814913673e19")
GYR_S = mp.mpf("31557600e9")


def test(foot, baseline):
    fit = json.loads(FIT.read_text(), parse_float=mp.mpf)[foot]["best_B2"]
    kr = json.loads(KR1.read_text(), parse_float=mp.mpf)["footings"][foot]["D0"]
    mu, lam = kr["mu"], kr["lam"]
    i0 = 3*(100/C)**2*fit["oc"]
    ib = 3*(100/C)**2*fit["ob"]
    ir = 3*(100/C)**2*mp.mpf("2.47e-5")*(1+mp.mpf(".2271")*mp.mpf("3.046"))
    h0 = 100*fit["h"]/C

    def energy(i):
        x = i/(2*mu**2)
        return i+i*x/(1+mp.sqrt(1+lam*x**2))

    def chem(i):
        x = i/(2*mu**2)
        return 1+x/mp.sqrt(1+lam*x**2)

    cosmo_constant = 3*h0**2-ib-ir-energy(i0)
    cap = 1+1/mp.sqrt(lam)
    assert mp.almosteq(chem(i0), mp.diff(energy, i0))
    cap_work = C**2*mp.log(cap/chem(i0))
    assert abs(cap_work-baseline["work_cap"]) < mp.mpf("1e-8")
    rows = []
    for z in [0, 1, 2, 3]:
        a = mp.mpf(1)/(1+z)
        i = i0/a**3
        h = mp.sqrt((cosmo_constant+ib/a**3+ir/a**4+energy(i))/3)
        x = i/(2*mu**2)
        sound_sq = i/(2*mu**2*chem(i)*(1+lam*x**2)**mp.mpf("1.5"))
        drift = -3*h*sound_sq
        numerical = h*a*mp.diff(lambda v: mp.log(chem(i0/v**3)), a)
        assert abs(numerical/drift-1) < mp.mpf("1e-40")
        # The lhs V_rel dot A is bounded by the Euclidean product in the clock frame.
        # H in km/s/kpc, speed and sound speed in km/s.
        hkpc = C*h/1000
        floor = 3*hkpc*(C**2*sound_sq)/100
        rows.append({"z":z, "H_km_s_Mpc":float(C*h), "cs_km_s":float(C*mp.sqrt(sound_sq)),
                     "d_log_Q_per_Gyr":float(drift*C*GYR_S/MPC_KM),
                     "a_min_at_relative_100_kms_kms2_per_kpc":float(floor)})
    return {"flat_mean_to_cap_work_kms2":float(cap_work),"drift":rows}


if __name__ == "__main__":
    phase = json.loads(PHASE.read_text())
    result = {f:test(f, phase["clocks"][f]) for f in ("canonical", "alt")}
    result["sha256"] = {str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest()
                        for p in (FIT, KR1, PHASE, Path(__file__).resolve())}
    out = json.dumps(result, indent=2, allow_nan=False) + "\n"
    (HERE / "matching.json").write_text(out)
    print(out)
