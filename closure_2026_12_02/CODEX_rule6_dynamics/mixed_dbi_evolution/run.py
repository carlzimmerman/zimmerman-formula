"""Regenerate the D0 checks, two-fluid trajectories, and convergence diagnostics."""
from hashlib import sha256
import json
from pathlib import Path
import platform

import mpmath as mp
import numpy as np
import scipy
from scipy.special import spherical_jn
from scipy.optimize import brentq

from evolution import C, DbiClock, FIT, HERE, KR1, ROOT, evolve


def numerical_checks(footing):
    """Independently differentiate the original action and probe the discrete field."""
    mp.mp.dps = 85
    model = KR1["footings"][footing]["D0"]
    mu, lam = (mp.mpf(str(model[key])) for key in ("mu","lam"))
    c = mp.mpf(str(C))
    fit = FIT[footing]["best_B2"]
    i0 = 3*(100/c)**2*mp.mpf(str(fit["oc"]))
    kpc = mp.mpf(1000)
    field = DbiClock(footing,200.,192)
    def action(q):
        return 2*mu**2/lam*(1-mp.sqrt(1-lam*q**2))
    def inverse(n):
        z = n/(2*mu**2)
        return z/mp.sqrt(1+lam*z**2)
    checks = []
    k = brentq(lambda x:spherical_jn(1,x),4.,5.)/200.
    for a in (1/11,1/3,1.):
        n = i0/mp.mpf(str(a))**3
        q = inverse(n)
        # Derivatives of the original action taken by 85-digit mpmath.
        first = mp.diff(action,q,1)
        second = mp.diff(action,q,2)
        mass_squared = (1+q)**2*second/2
        muw2 = float(mass_squared/((1+q)*kpc)**2)
        assert abs(first/n-1) < mp.mpf("1e-65")
        z = field.cos.nbar0/(a**3*field.dstar)
        rel = muw2/(field.mu**2*np.hypot(1,z)**3)-1
        assert abs(rel)<5e-14
        mode = (k/a)**2/(muw2+(k/a)**2)
        rows=[]
        for nc in (96,192,384):
            f = DbiClock(footing,200.,nc)
            xc = f.X-1.e-6*spherical_jn(1,k*f.X)/k
            xc[-1] = f.X[-1]
            f.field(a,xc)
            j = nc//2
            excess = f.mass[j]*(1-(xc[j]/f.X[j])**3)
            ratio = f.flux[j]/excess
            rows.append({"cells":nc, "finite_volume_fraction":ratio,
                         "relative_error":ratio/mode-1})
        assert max(abs(x["relative_error"]) for x in rows)<3e-4
        assert abs(rows[-1]["relative_error"]) < 2e-5
        checks.append({"a":a, "effective_mass_relativistic_Mpc":float(mp.sqrt(mass_squared)),
                       "weak_mass_Mpc":np.sqrt(muw2)*1000, "weak_mass_squared_relative_error":rel,
                       "analytic_flux_fraction":mode,"discrete":rows})
    difference_tests=[]
    # The reference uses the actual floating density inputs as exact MP numbers.
    # Alternating signs, negative pole and positive pole test separate branches.
    for x0,x1 in ((1.e5,1.e5+1.e-6),(-1.e5,-1.e5-1.e-6),(-.1,.3),(0.,.5)):
        left, right = x0*field.dstar, x1*field.dstar
        dd = right-left
        def h(d):
            t=mp.mpf(float(d))/mp.mpf(float(field.dstar))
            return mp.mpf(float(field.hsat))*t/mp.sqrt(1+t*t)
        ref = h(right)-h(left)
        stable = float(field.dh(np.array([left]),np.array([right]),np.array([dd]))[0])
        h0 = lambda t:field.hsat*(t/field.dstar)/np.hypot(1,t/field.dstar)
        naive = h0(right)-h0(left)
        err=float(stable/ref-1)
        assert abs(err)<1e-14
        difference_tests.append(dict(z_left=x0,z_right=x1,reference=mp.nstr(ref,38),
                                     stable=stable,naive_subtraction=naive,relative_error=err))
    return dict(precision_digits=mp.mp.dps,continuum_and_discrete=checks,
                pole_and_signed_differences=difference_tests)


def main():
    rows=[]
    for footing in ("canonical","alt"):
        for amplitude, size, grids, buffers in (
                (0.,200.,[(48,128)],[1]),
                (1e-5,200.,[(96,384),(192,768)],[1]),
                (.2,200.,[(96,384),(192,768)],[1]),
                (.2,2000.,[(96,384),(192,768)],[1]),
                (4.,200.,[(96,384),(192,768),(192,1536),(384,1536)],[1]),
                (4.,2000.,[(96,384),(192,768),(192,1536),(384,1536)],[1]),
                (4.,200.,[(96,384),(192,768)],[2,4]),
                (4.,2000.,[(96,384),(192,768)],[2,4])):
            for nc, nt in grids:
                for buf in buffers:
                    result = evolve(footing,size,amplitude,nc,nt,buf)
                    assert result["maximum_mass_relative_error"] < 2e-13
                    assert result["net_flux"]==0.
                    if amplitude==0.:
                        assert result["history"][-1]["cold_mode"]==0.
                        assert result["peak_flux_over_a0"]==0.
                    if amplitude==4.:
                        last=result["history"][-1]
                        assert last["event"]=="J=0.0001" and last["nonlinear_edge"]
                        assert abs(last["baryon_min_volume_ratio"]-1.e-4)<1e-11
                    else:
                        assert result["status"]=="today"
                    rows.append(result)
    files=[HERE/"run.py", HERE/"evolution.py", HERE.parent/"mixed_evolution/evolve.py",
           ROOT/"fable52_push/COL1_clock_collapse/col1_lib.py",
           ROOT/"closure_2026_11_07/F1A_primary_cmb_audit/f1a.json",
           ROOT/"closure_2026_11_08/KR1_running_k_mass/kr1.json",
           ROOT/"closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json",
           ROOT/"action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json"]
    payload=dict(software=dict(python=platform.python_version(), numpy=np.__version__,
                               scipy=scipy.__version__,mpmath=mp.__version__),
                 sha256={str(f.relative_to(ROOT)):sha256(f.read_bytes()).hexdigest() for f in files},
                 checks={key:numerical_checks(key) for key in ("canonical","alt")}, runs=rows)
    (HERE/"result.json").write_text(json.dumps(payload,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
