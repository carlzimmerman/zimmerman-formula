"""Local principal symbols and the response to an ordinary-matter density seed."""
import hashlib
import json
import math
from pathlib import Path
import sys

import sympy as sp
from scipy.optimize import brentq


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
F1A = ROOT / "closure_2026_11_07/F1A_primary_cmb_audit/f1a.json"
KR1 = ROOT / "closure_2026_11_08/KR1_running_k_mass/kr1.json"
SPEED = 299792.458
XBAR = 5.41


def symbolic():
    i, r, l, d, q, cap = sp.symbols("I R L d Q C", positive=True)
    denom = l + d*i
    u = r / denom
    f = sp.Function("f")
    e = sp.Function("e")(i) + cap * denom * f(u)
    a, b, c = sp.diff(e, i, 2), sp.diff(e, i, r), sp.diff(e, r, 2)
    assert sp.simplify(b / c + d*u) == 0
    assert sp.simplify((a*c-b**2) - sp.diff(e-cap*denom*f(u), i, 2)*c) == 0
    h, k, curv, t = sp.symbols("H k kap t", positive=True)
    w, v, alpha = sp.symbols("B zdot alpha")
    z = v - h*alpha
    weight = 2*curv*t/k**2 + 2*(1-t)/3
    kinetic = -6*z**2 - 4*z*w - weight*w**2 + 2*k**2*alpha**2
    reverse = sp.solve(sp.diff(kinetic, w), w)[0]
    p = sp.expand(kinetic.subs(w, reverse))
    reduced = sp.factor(p.subs(alpha, sp.solve(sp.diff(p, alpha), alpha)[0]) / v**2)
    assert sp.simplify(sp.limit(reduced.subs(t, 1) / k**2, k, sp.oo)
                       - 2 / (curv+h**2)) == 0
    assert sp.simplify(sp.limit(reduced, k, sp.oo) - 6*t/(1-t)) == 0

    # At k=0 check the Ricci-focusing numerator using the homogeneous Friedmann
    # acceleration and the response of the Hamiltonian constraint, independently.
    er, bi, ci, source, kg = sp.symbols("eR eIR eRR matter K")
    tensor = 1-2*er
    dr = 4*kg*source/tensor
    dtheta = (tensor/2-r*ci-3*i*bi/2)*dr-3*kg*source
    expected = 1+2*(3*i*bi+2*r*ci)/tensor
    assert sp.simplify(-dtheta/(kg*source)-expected) == 0


def derivatives(i, r, cosm, kind):
    l, mu, lam = cosm["Lambda"], cosm["mu"], cosm["lambda_D"]
    slope = 2*(1+1/XBAR)
    den, d, dd = 2*l+slope*i, slope, 0.
    if kind == "concave":
        knee = 20**2/lam
        den = 2*l+slope*knee*i/(knee+i)
        d = slope*(knee/(knee+i))**2
        dd = -2*d/(knee+i)
    u = r/den
    z = i/(2*mu**2)
    db = math.hypot(1, z*math.sqrt(lam))
    e0 = i + i*z/(1+db)
    q0 = 1+z/db
    a0 = 1/(2*mu**2*db**3)
    if kind in ("perspective", "concave"):
        c0 = 1/lam
        f = math.expm1(math.log1p(u**4)/4)
        f1 = u**3/(1+u**4)**.75
        f2 = 3*u**2/(1+u**4)**1.75
        c = c0*f2/den
        longitudinal = a0+c0*dd*(f-u*f1)
        a = longitudinal + (d*u)**2*c
        return (e0+c0*den*f, q0+c0*d*(f-u*f1), c0*f1, a,
                -d*u*c, c, c*longitudinal/a)
    m = 20.
    s = u**4 / (1+u**4)
    s1 = 4*u**3/(1+u**4)**2
    s2 = 4*u**2*(3-5*u**4)/(1+u**4)**3
    x = d*i/den
    pref = 1/(4*m**2)
    a = a0+pref*(2*s-4*x*u*s1+x**2*(2*u*s1+u**2*s2))
    b = pref*i/den*((2-x)*s1-x*u*s2)
    c = pref*(i/den)**2*s2
    return (e0+pref*i**2*s, q0+pref*i*(2*s-x*u*s1),
            pref*i**2*s1/den, a, b, c, c-b**2/a)


def test(cosm, kind):
    i = 149.85*cosm["I0"]  # specified rest-charge comparison, not an energy inversion
    l = cosm["Lambda"]
    den = 2*l + 2*(1+1/XBAR)*i

    def constraint(u):
        return u*den - 2*l - 2*derivatives(i, u*den, cosm, kind)[0] - 2*i/XBAR

    u = brentq(constraint, .96, 1.04, xtol=1e-15)
    r = u*den
    _, q, er, a, b, c, schur = derivatives(i, r, cosm, kind)
    tensor = 1-2*er
    curv = r/6
    actual_u = u if kind != "concave" else r/(2*l+2*(1+1/XBAR)*(20**2/cosm["lambda_D"])*i/
                                                ((20**2/cosm["lambda_D"])+i))
    result = dict(I=i, R3=r, u=actual_u, Q=q, E_R=er, E_II=a, E_IR=b, E_RR=c,
                  curvature_schur=schur, tensor_speed_squared=tensor)
    if kind == "original":
        def aa(s):
            return derivatives(i, s*den, cosm, kind)[3]
        grid = [j/4000 for j in range(4801)]
        result["fixed_charge_scan_EII_zeros_in_u"] = [
            brentq(aa, v, w) for v,w in zip(grid,grid[1:]) if aa(v)*aa(w)<0]
        return result
    k_nom = 2*math.pi/.234
    ell = round(math.sqrt(1+k_nom**2/curv)-1)
    k = math.sqrt(curv*ell*(ell+2))
    d = tensor-4*k**2*b/q
    focus = 1+2*(3*i*b+2*(r-2*k**2)*c+2*k**2*(1+2*er)*b/q)/d
    quartic = math.sqrt(16*schur/(6*tensor/(1-tensor)))
    result.update(fixed_R_M_per_Mpc=q/math.sqrt(2*a), lapse_curvature_mixing=tensor+2*q*b/a,
                  uncompensated_scalar_UV_km_s=SPEED*math.sqrt(8*curv*schur),
                  uncompensated_tensor_offset=-2*er/(1+math.sqrt(tensor)),
                  compensated_UV_omega_over_k2_Mpc=quartic,
                  asymptotic_phase_c_wavelength_pc=2*math.pi*quartic*1e6,
                  eigenmode_ell=ell, physical_wavelength_kpc=2*math.pi/k*1e3,
                  curvature_transfer_relative_GR=1/d,
                  ordinary_Ricci_focusing_relative_GR=focus)
    assert 0 < schur < c and 0 < tensor < 1 and 0 < 8*curv*schur < 1
    assert focus < 0 and ell > 1000
    return result


def concave_speed_witness(cosm):
    knee = 20**2/cosm["lambda_D"]
    def speed2(i):
        r = 2*cosm["Lambda"]+2*(1+1/XBAR)*knee*i/(knee+i)  # u=1
        e, _, _, _, _, _, schur = derivatives(i,r,cosm,"concave")
        h2 = (2*cosm["Lambda"]+2*e+2*i/XBAR-r)/6
        assert h2 > 0
        return 8*(h2+r/6)*schur
    i = brentq(lambda value:speed2(value)-1,10,1e5)
    return dict(I_at_c_s_equals_c=i, equivalent_rest_density_redshift=(i/cosm["I0"])**(1/3)-1,
                speed_squared_at_double_I=speed2(2*i))


def main(path):
    symbolic()
    f1a, kr1 = (json.loads(p.read_text()) for p in (F1A, KR1))
    output = {}
    for name in ("canonical", "alt"):
        fit, db = f1a[name]["best_B2"], kr1["footings"][name]["D0"]
        unit = 3*(100/SPEED)**2
        cosm = dict(I0=unit*fit["oc"], mu=db["mu"], lambda_D=db["lam"],
                    Lambda=unit*(fit["h"]**2-fit["oc"]-fit["ob"]-4.15e-5))
        output[name] = dict(inputs=cosm, original=test(cosm,"original"),
                            perspective=test(cosm,"perspective"),concave=test(cosm,"concave"),
                            concave_u1_speed_witness=concave_speed_witness(cosm))
    output["input_sha256"] = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                              for p in (F1A, KR1, Path(__file__).resolve())}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")
    for foot in ("canonical", "alt"):
        p = output[foot]["perspective"]
        print(foot, "fixed-R mass", p["fixed_R_M_per_Mpc"], "focus", p["ordinary_Ricci_focusing_relative_GR"])


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv)>1 else HERE / "run/results.json")
