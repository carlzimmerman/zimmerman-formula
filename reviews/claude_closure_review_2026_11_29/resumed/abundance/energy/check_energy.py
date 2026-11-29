"""Certify native blend inequality and replay the archived physical-scale QX17C galaxy."""
import ast
import hashlib
import math
import subprocess
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import quad
import sympy as sp


ROOT = Path(__file__).resolve().parents[5]
BLEND = ROOT/"action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json"
SOLVER = ROOT/"closure_2026_11_06/QX17C_fd_spherical_solver/qx17c.py"
ARCHIVED = SOLVER.with_suffix(".json")
PAPER = ROOT/"qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex"


BASE = "23230fe0724110e03893f007bb31858f611c1d9c"


@lru_cache(maxsize=None)
def baseline_bytes(path):
    git_path = path.relative_to(ROOT).as_posix()
    return subprocess.check_output(["git","show",f"{BASE}:{git_path}"],cwd=ROOT)


def certify_blend():
    q = sp.Symbol("q")
    f0 = fp0 = 0
    rows = []
    for lo_s, hi_s, raw in json.loads(baseline_bytes(BLEND))["pieces"]:
        lo, hi = map(sp.Rational, (lo_s,hi_s))
        dd = sp.Poly(raw,q).as_expr()
        fp = sp.integrate(dd,(q,lo,q))+fp0
        f = sp.integrate(fp,(q,lo,q))+f0
        gap = sp.Poly(q*fp-2*f,q)
        # Test original signs; factor endpoints before counting open-interval roots.
        assert gap.eval(lo)>=0 and gap.eval(hi)>=0 and gap.eval((lo+hi)/2)>0
        rem = gap
        multiplicities = []
        for endpoint in (lo,hi):
            times = 0
            while rem.eval(endpoint)==0:
                rem = rem.exquo(sp.Poly(q-endpoint,q))
                times += 1
            multiplicities.append(times)
        roots = rem.count_roots(lo,hi)
        assert roots == 0
        rows.append(dict(interval=[str(lo),str(hi)], interior_roots=int(roots),
                         zero_multiplicities_at_endpoints=multiplicities))
        f0, fp0 = f.subs(q,hi), fp.subs(q,hi)
    assert f0==sp.Rational(1,2) and fp0==1
    return rows



def check_surface_term(slope):
    # Manufactured smooth radial solution of E2 on a flat ball, K=1, P_r=slope*r.
    # Positive Pi exceeds b and uses F=Pi²/2; the negative case uses F=0.
    radius, a0, gamma, mu2, b = 1.5, .02, .7, 16., .0004
    divergence = 3*slope
    assert divergence<0 or divergence>b
    F = max(0.,divergence)**2/2
    blend = 1+gamma*max(0.,divergence)
    def fields(r):
        x = abs(slope)*r/a0
        w = a0**2*(-x-math.log1p(-x))
        # Integral of signed P/(B*(1-|P|/a0)).
        N = .995*math.exp(w/(blend*slope))
        d = mu2*(1/N-1)
        pressure = d*(1/N-1)/2
        T = N*blend
        # Q^{-1} div_4(B P) from the spherical volume element N r².
        logarithmic_lapse_gradient = slope*r/(blend*(1-x))
        rho_charge = d+T*(divergence+slope*r*logarithmic_lapse_gradient)
        energy = d+pressure+w+divergence+gamma*F
        return T, energy-rho_charge, pressure+w+gamma*F
    integrate = lambda idx: 4*math.pi*quad(lambda r:r**2*fields(r)[idx],0,radius,epsabs=1e-14)[0]
    direct = integrate(1)
    bulk = integrate(2)
    boundary = 4*math.pi*radius**3*slope*(1-fields(radius)[0])
    assert abs(direct-bulk-boundary)<1e-14 and abs(boundary)>1e-6
    return {"slope":slope,"direct_energy_minus_charge":direct,"bulk":bulk,
            "boundary":boundary,"residual":direct-bulk-boundary}


def solver_api():
    # QX17C executes a whole campaign and writes into its own folder on import.
    # Load only its original definitions and constants, ending before run_set.
    tree = ast.parse(baseline_bytes(SOLVER))
    prefix = []
    for node in tree.body:
        if isinstance(node,ast.FunctionDef) and node.name=="run_set":
            break
        prefix.append(node)
    assert isinstance(prefix[-1],ast.FunctionDef) and prefix[-1].name=="lawS_dev"
    ns = {"__file__":str(SOLVER)}
    exec(compile(ast.Module(body=prefix,type_ignores=[]),str(SOLVER),"exec"),ns)
    return ns


def score_galaxy(api, footing, density):
    a0_si, L_pc = api["FOOT"][footing]
    common = (api["M_gal"],api["R_gal"],a0_si,L_pc,3.e6,density)
    weak = api["Problem"](*common,False)
    full = api["Problem"](*common,True)
    full.solve(weak.solve())
    assert full.err<=1.e-10
    metric, grad_phi, z, _, _ = full.fields(full.Y)
    x = full.Y/metric
    xmid = (x[1:]+x[:-1])/2
    bmid = (metric[1:]+metric[:-1])/2
    volume = full.h*full.sm2*bmid
    primitive = lambda data: np.r_[0.,np.cumsum(data)]
    pot = full.eps*primitive(volume*api["wW"](xmid))
    stiff = full.eps*primitive(volume*z**2/4)
    div = primitive(volume*z)
    boundary = full.s**2*x
    lapse_contrast = full.eps*primitive(full.h*(grad_phi[1:]+grad_phi[:-1])/2)
    radii = full.s*L_pc/1000
    archived_range = np.geomspace(1e3,3e4,60)*api["pc"]
    g4 = max(api["lawS_dev"](full,archived_range))
    row = json.loads(baseline_bytes(ARCHIVED))[footing]
    saved = row["grid_x2" if density==1000 else "base"]["G4_gal_lawS_maxdev"]
    assert abs(g4-saved)<1.e-12
    scores = []
    for radius in (1.,10.,30.):
        i = np.searchsorted(radii,radius)
        shell_fraction=(radius-radii[i-1])/(radii[i]-radii[i-1])
        def interp(v):
            return float(v[i-1]+shell_fraction*(v[i]-v[i-1]))
        surf = interp(boundary)
        assert abs(interp(div)/surf-1)<1.e-10
        ratio_b = 0.5**2*z[:i]/(4*np.pi*full.eps)
        assert np.min(ratio_b)>1
        scores.append(dict(radius_kpc=radius,W_over_polarization_surface_mass=interp(pot)/surf,
                           stiffness_over_polarization_surface_mass=interp(stiff)/surf,
                           min_cell_Pi_over_vacuum_density=float(np.min(ratio_b)),
                           center_to_radius_log_lapse=interp(lapse_contrast),
                           divergence_surface_relative_error=abs(interp(div)/surf-1)))
    return {"G4_verified":float(g4),"scores":scores}


if __name__=="__main__":
    api = solver_api()
    records = {f:{str(d):score_galaxy(api,f,d) for d in (500,1000)} for f in ("canonical","alt")}
    keys=["W_over_polarization_surface_mass","stiffness_over_polarization_surface_mass"]
    changes=[]
    for profiles in records.values():
        for coarse,fine in zip(profiles["500"]["scores"],profiles["1000"]["scores"]):
            changes.extend(abs(coarse[k]/fine[k]-1) for k in keys)
    assert max(changes)<.001
    files = (PAPER,BLEND,SOLVER,ARCHIVED)
    hashes = {str(p.relative_to(ROOT)):hashlib.sha256(baseline_bytes(p)).hexdigest() for p in files}
    own_script = Path(__file__).resolve()
    hashes[str(own_script.relative_to(ROOT))] = hashlib.sha256(own_script.read_bytes()).hexdigest()
    print(json.dumps({"blend":certify_blend(),"surface_checks":[check_surface_term(t) for t in (.0003,-.0003)],
          "physical_galaxy_replay":records,
          "max_fractional_change_between_meshes":max(changes),
          "versions":{"numpy":np.__version__,"scipy":scipy.__version__,"sympy":sp.__version__},
          "scientific_inputs_commit":BASE,"sha256":hashes},
          indent=2,sort_keys=True,allow_nan=False))
