"""Static force, quadrupole and wide-binary forward check for a signed Yukawa spectrum."""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import eval_legendre

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "prep_2026/gaia_dr4_prep"))
sys.path.insert(0, str(ROOT / "real_research/cross_thread_review_2026_09_26"))
import wide_binary_pipeline as pipeline
import XR22_common as xr

ALPHA = 0.5
P = 4
GM = 1.32712440018e20
AU = 1.495978707e11
PC = 3.085677581491367e16
A0 = (9.3603e-11, 1.1312e-10)
LIMIT = 5.2e-27
PLANETS = {"Mars": (1.5237, 1.4e-15), "Jupiter": (5.2044, 5.6e-13), "Saturn": (9.5826, 7.0e-15)}
I = sum(1 / j for j in range(1, P + 2)) / (P + 1)
J = np.arange(1, P + 2)
A = np.array([(-1)**(int(j)-1) * math.comb(P, int(j)-1) / (j*j*I) for j in J])


def shell(t):
    return t * math.exp(-t) * (-math.expm1(-t))**P / I


def enclosed(x):
    return quad(shell, 0, x, epsabs=1e-40, epsrel=2e-13)[0]


def green(x):
    return 1 - sum(a * (1+j*x)*np.exp(-j*x) for j, a in zip(J, A))


def solar(L):
    length = L * AU
    planets = {}
    for name, (r, bound) in PLANETS.items():
        x = r/L
        acceleration = ALPHA * GM/(r*AU)**2 * enclosed(x)
        # A1 -> A1 + eps, A2 -> A2 - eps preserves the short-distance G.
        derivative = ALPHA * GM/(r*AU)**2 * abs((1+2*x)*math.exp(-2*x) - (1+x)*math.exp(-x))
        planets[name] = {"anomaly_m_s2": acceleration, "fraction_of_bound": acceleration/bound,
                         "residue_error_for_one_bound": bound/derivative}
    mu, w = np.polynomial.legendre.leggauss(32)
    p2 = eval_legendre(2, mu)
    # Numerically project a spherical shell or a unit fractional P2 modulation.
    coefficients = [2.5 * np.dot(w, p2 * pattern) for pattern in (np.ones_like(mu), 1+p2)]
    quadrupole = []
    for a0 in A0:
        rm = math.sqrt(GM/a0)
        x1, x2 = 0.3*rm/length, 3*rm/length
        integral = quad(lambda x: shell(x)/x**3, x1, x2, epsabs=1e-28)[0]
        qscale = 3/5 * ALPHA*GM/length**3 * integral
        quadrupole.append({"rM_AU": rm/AU, "fraction_of_extra_mass_in_transition": enclosed(x2)-enclosed(x1),
                           "Q2_spherical_quadrature_s-2": float(qscale*coefficients[0]),
                           "Q2_unit_P2_control_s-2": float(qscale*coefficients[1])})
    return {"L_AU": L, "planet": planets, "transition": quadrupole,
            "speed_ratios": [math.sqrt(1+ALPHA*enclosed(r/L)) for r in (3000,5000,10000,20000,30000)]}


def population_check(rows):
    # This pre-existing chunked 3M-pair forward-model grid is distinct from O9's own seed stream.
    gridfile = ROOT / "campaign_fresh_gravity/CFG943_dr4_readiness/cfg943_model_medians.npz"
    model = np.load(gridfile)
    np.testing.assert_array_equal(model["grid"], pipeline.GRID)
    for seed in (90713, 90714):
        p = xr.make_population_full(vars(pipeline), 200000, np.random.default_rng(seed))
        assert np.allclose(p["g_true"], pipeline.G*pipeline.MSUN*p["Mt"]/p["r3d"]**2)
        velocities = lambda b: np.hypot(p["pmx"]*b+p["npmx"], p["pmy"]*b+p["npmy"]) * 4740*(p["d_obs"]/1000)/p["vc_obs"]
        np.testing.assert_allclose(velocities(1.), pipeline.vtilde_of(p,1.,pipeline.A0_CAN), rtol=3e-15)
        for row in rows:
            factor = np.sqrt(1+ALPHA*green(p["r3d"]/(row["L_AU"]*AU))) if row["L_AU"] else 1.
            vt = velocities(factor)
            result = {}
            for tag,a0 in (("can",pipeline.A0_CAN),("alt",pipeline.A0_ALT)):
                med, err, _ = pipeline.bin_medians(np.log10(p["g_proj"]/a0), vt, boot=200, rng=np.random.default_rng(2602))
                fit = pipeline.fit_gamma(med,err,(model[tag+"_med"],model[tag+"_sig"]),pipeline.GRID)
                result[tag] = dict(zip(("gamma","sigma_fit","chi2","bins","kappa"),fit))
            row.setdefault("forward",[]).append({"seed":seed,"pairs":len(vt),**result})
    return gridfile


def main():
    assert abs(sum(A)-1)<1e-14
    assert abs(quad(shell,0,np.inf)[0]-1)<1e-12
    spot=np.geomspace(0.08,90,81)
    diff=max(abs(enclosed(x)-green(x)) for x in spot)
    assert diff<1e-12
    small=1.e-5
    assert abs(enclosed(small)/(small**6/(6*I))-1)<4e-5
    rows=[solar(float(L)) for L in np.geomspace(500,5000,21)]
    control={"L_AU":0,"description":"Newton only, zero new force"}
    gridfile=population_check([control]+rows)
    for row in rows:
        for q in row["transition"]:
            assert abs(q["Q2_spherical_quadrature_s-2"]/q["Q2_unit_P2_control_s-2"])<1e-12
    result={"alpha":ALPHA,"weights":A.tolist(),"length_unit":"AU",
            "speed_separations_AU":[3000,5000,10000,20000,30000],"max_green_integral_disagreement":diff,
            "extra_direct_galactic_Q2_point_proxy_s-2":3*ALPHA*1.778e-10/(8.2e3*PC),
            "newton_control":control,"results":rows}
    sources=[HERE/"CONTRACT.md",HERE/"check.py",Path(xr.__file__),Path(pipeline.__file__),gridfile]
    result["sha256"]={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}
    (HERE/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False,default=lambda v:v.item())+"\n")
    for row in rows[::5]:
        print(row["L_AU"],row["speed_ratios"],row["planet"]["Saturn"],row["forward"][0]["can"],row["forward"][0]["alt"],flush=True)


if __name__=="__main__":
    main()
