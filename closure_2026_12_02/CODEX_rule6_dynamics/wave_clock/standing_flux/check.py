"""Local aligned-to-tilted interface test at the native XJ1 radii (c=1)."""
import json
import math
from pathlib import Path
import statistics
import sys
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
NATIVE = ROOT / "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface"
sys.path.insert(0, str(NATIVE))
import xj1_lib2 as xj

TFD = ROOT / "closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/run/values.json"
C = 299792.458
BMAX = 1.01


def geom_term(r, B, A, a0):
    x = A / a0
    return A*A*(2/(a0*B*r) - 1) + 2*a0*a0*(x - math.log1p(x))


def analytic_checks():
    # Use a lapse with freely varying slope and a varying radial metric.
    # Reconstruct the matter trace from the lapse equation and compare
    # both routes to the interface identity. Check a sign mutation too.
    r, B, A, a0, QI, K, pd, lam = 7., 1.12, .13, .29, .022, .8, .031, .041
    x = A/a0
    Ar = -B*(QI/2)*(1+x)**2 - 2*A*(1+x)/r
    div = (Ar + 2*A*(1+x)/r)/(K*B*(1+x)**2)
    d = a0*a0*x*x/(K*(1+x))
    W = a0*a0*(math.log1p(x)-x/(1+x))/K
    e = W-pd
    pt = d-e
    Sb = (Ar/B+2*A/(B*r)+A*A+lam)/K-2*pt
    rhs = K*Sb+2*K*pd+QI*(1+x)**2/2+geom_term(r,B,A,a0)
    assert math.isclose(-2*K*div,QI,abs_tol=1e-15)
    assert math.isclose(rhs,lam,abs_tol=1e-15)
    assert abs(rhs-2*QI*(1+x)**2/2-lam)>.01

    # Schwarzschild-de Sitter has a real sign change as its static radius
    # is approached. Here the metric alone is tested, without sourcing it
    # again with a polarized clock.
    m, lam, a0 = .1, 3e-7, .003
    rs = (3*m/lam)**(1/3)
    signs = []
    for r in (.15*rs, .99*rs):
        f = 1-2*m/r-lam*r*r/3
        U = m/r**2-lam*r/3
        A = U/math.sqrt(f)
        Ar = (-2*m/r**3-lam/3)/math.sqrt(f)-U*U/f**1.5
        signs.append(r*Ar/A+2*(1+A/a0))
    assert signs[0]>0 and signs[1]<0
    return dict(lapse_identity_abs_error=abs(rhs-.041),sdS_slope_residuals=signs)


def standing_core_control():
    # Dimensionless equation check in the positive quadratic stiffness range.
    # K=a0=gamma=mu_K=1, and the mass variable is G times physical mass.
    pi0, q, lam = .3, 1.1, .01
    def matter(P,Pi,N):
        Q = q/N
        pd = (Q-1)**2/2
        W = -P-math.log1p(-P)
        d = P*P/(1-P)
        e = Q*(Q-1)-pd+W+Pi+Pi*Pi/2
        pr = pd-W+Pi*Pi/2
        rho = (Q-1)+((1+Pi)*Pi+d)/Q
        return e,pr,d,rho
    e0,pr0,_,rho0 = matter(0,pi0,1.)
    a1 = e0/3+pr0-lam/3
    b2 = e0/3+lam/6
    pi2 = (pi0/3-(1+pi0)*a1)/2
    p3 = (pi2+b2*pi0)/5
    def deriv(r,state):
        mass,P,Pi,N = state
        e,pr,_,_ = matter(P,Pi,N)
        B = 1/math.sqrt(1-2*mass/r-lam*r*r/3)
        A = B*(mass/(r*r)+r*pr-lam*r/3)
        return [r*r*e,B*Pi-2*P/r,B*(P/(1-P)-(1+Pi)*A),N*B*A]
    def integrate(r0):
        start = [e0*r0**3/3,pi0*r0/3+p3*r0**3,pi0+pi2*r0**2,1+a1*r0**2/2]
        sol = solve_ivp(deriv,(r0,.25),start,method="DOP853",dense_output=True,
                        max_step=.005,atol=2e-15,rtol=3e-12)
        assert sol.success
        return sol
    sol = integrate(1e-4)
    ref = integrate(1e-5)
    err = max(abs(sol.sol(.25)-ref.sol(.25)))
    assert err<2e-12 and rho0>0
    residuals = []
    for r in (.04,.08,.16,.24):
        _,P,Pi,N = sol.sol(r)
        e,pr,d,rho = matter(P,Pi,N)
        assert P>0 and Pi>0 and q/N>1 and e>0 and rho>0
        h = 1e-5
        def pressure(rr):
            return matter(*sol.sol(rr)[1:])[1]
        slope = (pressure(r+h)-pressure(r-h))/(2*h)
        Np = deriv(r,sol.sol(r))[3]
        residuals.append(abs(slope+(e+pr)*Np/N-2*d/r))
    assert max(residuals)<2e-10
    return dict(center_charge=rho0,center_energy=e0,center_pressure=pr0,
                proper_acceleration_over_r_at_center=a1,
                two_start_max_error_at_quarter=err,conservation_abs_max=max(residuals))


def row_summary(rows):
    ans = {}
    for key in ("metric_over_lambda","with_diffuse_over_lambda","diffuse_over_lambda",
                "necessary_B_floor_from_speed"):
        vals = [r[key] for r in rows]
        ans[key] = dict(count_above_one=sum(1 for v in vals if v>1),minimum=min(vals),
                        median=statistics.median(vals),maximum=max(vals))
    return ans


def run():
    data = json.loads(TFD.read_text())["static"]
    xj.install()
    Z = xj.X.rec()
    F = Z["F"]
    h = F["h"]
    lam = 3*(.1*h/C)**2*(1-F["Om"])
    G = 1000*F["G"]  # kpc (km/s)^2 / Msun
    groups, all_rows = {}, []
    for z in (0,2.2,3,4.4):
        Z["set_z"](z)
        for foot in xj.FOOTS:
            key = f"{foot}_z{z:g}"
            expected = {round(r["logMb"],9):r for r in data[key]["uncapped_cells"]}
            a0 = F["A0MPC"][foot]/(1000*C*C)  # inverse kpc
            unit = 1000/((1+z)*h)
            cut = xj.X.vstar(foot,z)
            layout = xj.exact_fn(foot,z,cut,xj.COL_K[3])
            rows = []
            for halo in Z["L"]["HB"]:
                if F["v_vir"](halo)>cut or Z["regime"](halo,foot)!="galaxy":
                    continue
                mb = Z["Mb_fold"](halo,foot)/h
                ref = expected.get(round(math.log10(mb),9))
                if ref is None:
                    continue
                radii,masses,info = layout(halo)
                idx = info["i_set"]
                r = radii[idx]*unit
                assert math.isclose(r,ref["R3_kpc"],rel_tol=5e-13)
                mb_native = Z["Bar"](halo,foot,radii[idx])
                cold = F["phantom"](mb*h,radii[idx],F["a0c"](foot))
                assert math.isclose(mb_native+cold,masses[idx],rel_tol=4e-12)
                w = G*masses[idx]/(h*r*C**2)
                A = w/(BMAX*r)
                assert A>0 and a0*BMAX*r<2
                metric = geom_term(r,BMAX,A,a0)
                # Numeric derivative of the archive's baryonic cumulative
                # (kernels are smooth here). Cross-check the analytic NFW value.
                def bar(R):
                    return Z["Bar"](halo,foot,R/unit)/h
                dr = r*1e-4
                derivative_fd = (bar(r+dr)-bar(r-dr))/(2*dr)
                rs = halo["rs"]*unit
                xt = halo["rta"]/halo["rs"]
                mnorm = (F["FB"]*halo["Mta"]/h-mb)/(math.log1p(xt)-xt/(1+xt))
                derivative = mnorm*r/(r+rs)**2
                assert math.isclose(derivative,derivative_fd,rel_tol=2e-8)
                assert derivative>=0
                rho_term = G*derivative/(C**2*r*r)
                assert 0<w<1
                cubic = 2*w*w*(1-w/3)/(a0*r**3)
                assert 0 < cubic/(BMAX**3) <= metric*(1+1e-12)
                rows.append(dict(logMb=math.log10(mb),R3_kpc=r,
                                 vc_km_s=C*math.sqrt(w),metric_over_lambda=metric/lam,
                                 diffuse_over_lambda=rho_term/lam,
                                 necessary_B_floor_from_speed=(cubic/lam)**(1/3),
                                 with_diffuse_over_lambda=(rho_term+metric)/lam))
            assert len(rows)==len(expected) and rows
            all_rows.extend(rows)
            groups[key] = dict(count=len(rows),**row_summary(rows))
    assert len(all_rows)==1173
    return dict(controls=analytic_checks(),standing_core_control=standing_core_control(),
                B_upper=BMAX,h=h,Omega_m=F["Om"],
                lambda_kpc_minus2=lam,groups=groups,all=row_summary(all_rows))


if __name__=="__main__":
    print(json.dumps(run(),indent=2,allow_nan=False))
