"""Propagate the stationary radial metric constraint with a native circular-speed target."""
import json
import math
import sys
from pathlib import Path

from scipy.integrate import quad, solve_ivp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface"))
import xj1_lib2 as xj

C = 299792.458
TFD = ROOT / "closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/run/values.json"


def nfw(x):
    return math.log1p(x) - x/(1+x)


def endpoints(w0, dw0, b0, w1, L0, L1):
    # Return f-1, retaining sign for potentials far smaller than unity.
    a = (1+2*w0)*(1+w0)+dw0
    assert a > 0
    min_inner = ((1+2*w0)*b0/2-2*L0-3*w0-2*w0**2-dw0)/a
    max_outer = -(2*w1+L1)/(1+2*w1)
    return min_inner, max_outer


def tilted_control():
    # Time-independent QX17 mu_K=0 vacuum annulus in geometric units G=c=1.
    # x=K|P|/a0=(rstar/r)^2. The integration constant includes compact mass.
    L, U, a0, rstar, mass0 = 1., 0.9/0.35, 0.1, 0.77, 0.06
    def stress(r):
        x = (rstar/r)**2
        return (a0*a0*(-x-math.log1p(-x))/(4*math.pi),
                a0*a0*x*x/(1-x)/(4*math.pi))
    def mprime(r):
        return 4*math.pi*r*r*stress(r)[0]
    def state(r):
        e, d = stress(r)
        mass = mass0+quad(mprime,L,r,epsabs=1e-17)[0]
        mp = mprime(r)
        mpp = 8*math.pi*r*(e-d)
        f = 1-2*mass/r
        w = (mass/r-mp)/f
        dw = (mp-mass/r-r*mpp)/f-2*w*w
        assert w > 0 and f > 0 and e > 0
        assert math.isclose(1-(1+2*w)*f,8*math.pi*r*r*e,rel_tol=8e-12)
        return f,w,dw
    f0,w0,dw0 = state(L)
    f1,w1,_ = state(U)
    lo,hi = endpoints(w0,dw0,0,w1,0,0)
    T = 2*quad(lambda r: state(r)[1]/r,L,U,epsabs=1e-15)[0]
    predict = lo*math.exp(T)+math.expm1(T)
    assert math.isclose(f0*math.exp(T),f1,rel_tol=4e-15)
    assert lo < f0-1 and f1-1 < hi and predict < hi
    # The same inequality permits short exactly flat intervals and rejects
    # long ones, changing sign at (1+w)^(1/(2w)).
    w = 0.001
    critical = math.exp(math.log1p(w)/(2*w))
    lo_flat,hi_flat = endpoints(w,0,0,w,0,0)
    for h,sign in ((0.95,-1),(1.05,1)):
        t = 2*w*math.log(h*critical)
        gap = lo_flat*math.exp(t)+math.expm1(t)-hi_flat
        assert gap*sign > 0
    return dict(exact_solution_gap=predict-hi,f0=f0,f1=f1,flat_critical=critical)


def native(halo, foot, z, Z, R, row, verify_ode):
    F = Z["F"]
    h = F["h"]
    units = 1000/((1+z)*h)
    mb = Z["Mb_fold"](halo, foot)/h
    a0 = F["A0MPC"][foot]/1000
    G = F["G"]*1000
    rm = math.sqrt(G*mb/a0)
    rs, rt = halo["rs"]*units, halo["rta"]*units
    A = (F["FB"]*halo["Mta"]/h-mb)/nfw(rt/rs)
    assert A >= 0
    l,u = .35*R,.90*R

    def fields(r):
        x = r/rm
        y = math.hypot(.5,x)
        baryon = mb+A*nfw(r/rs)
        dark_target = mb*(y-.5)
        bg = 2*(G/C**2)*A*r/(r+rs)**2
        w = (G/C**2)*(baryon+dark_target)/r
        dw = bg/2 + (G/C**2)*(mb/rm)*x/y-w
        return w,dw,bg

    # Check the model inputs independently against native cumulative
    # implementations at both endpoints and the differential slope by reading
    # the native total acceleration at a symmetric pair of nearby points.
    def native_w(r):
        rc = r/units
        Mb_h = mb*h
        return G/(r*C**2*h)*(Z["Bar"](halo,foot,rc)+F["phantom"](Mb_h,rc,F["a0c"](foot)))
    w0,dw0,b0 = fields(l)
    w1,_,_ = fields(u)
    assert math.isclose(w0,native_w(l),rel_tol=6e-14)
    assert math.isclose(w1,native_w(u),rel_tol=6e-14)
    eps = 1e-5
    dw_fd = (native_w(l*math.exp(eps))-native_w(l*math.exp(-eps)))/(2*eps)
    assert abs(dw_fd-dw0) < 1e-9*w0
    assert math.isclose(float(row["R3_kpc"]),R,rel_tol=5e-13)

    def primitive(x):
        return math.asinh(2*x)-(.5+math.hypot(.5,x))/x
    def twowork(r):
        compact = a0*rm*(primitive(u/rm)-primitive(r/rm))
        diffuse = G*A*(math.log1p(r/rs)/r-math.log1p(u/rs)/u)
        return 2*(compact+diffuse)/C**2
    T = twowork(l)
    forcing = quad(lambda r: math.exp(twowork(r))*2*(G/C**2)*A/(r+rs)**2,l,u,
                   epsrel=5e-14,epsabs=1e-24)[0]
    lam_native = 3*(.1*h/C)**2*(1-F["Om"])
    out = {}
    for name,lam in (("zero",0.),("native",lam_native)):
        lower,upper = endpoints(w0,dw0,b0,w1,lam*l*l,lam*u*u)
        final = lower*math.exp(T)+math.expm1(T)-forcing
        err = None
        if verify_ode:
            # Different propagation: no integrating factor or work primitive.
            def rhs(t,y):
                w,_,bg = fields(l*math.exp(t))
                return [2*w*(1+y[0])-bg]
            sol = solve_ivp(rhs,(0,math.log(u/l)),[lower],method="DOP853",
                            atol=2e-19,rtol=2e-12,max_step=.12)
            assert sol.success
            err = abs(final-sol.y[0,-1])*C**2
            assert err < 3e-6
        gap = (final-upper)*C**2
        out[name] = dict(metric_gap=gap/C**2,gap_km2_s2=gap,
                         gap_over_vc_l_squared=gap/(w0*C**2),ode_error_km2_s2=err)
    return dict(logMb=row["logMb"],R3_kpc=R,**out)


def main():
    data = json.loads(TFD.read_text())["static"]
    xj.install()
    Z = xj.X.rec()
    groups = {}
    for z in (0,2.2,3,4.4):
        Z["set_z"](z)
        for foot in xj.FOOTS:
            key = f"{foot}_z{z:g}"
            lookup = {round(r["logMb"],9):r for r in data[key]["uncapped_cells"]}
            cut = xj.X.vstar(foot,z)
            layout = xj.exact_fn(foot,z,cut,xj.COL_K[3])
            rows = []
            for halo in Z["L"]["HB"]:
                if Z["F"]["v_vir"](halo)>cut or Z["regime"](halo,foot)!="galaxy":
                    continue
                mass = math.log10(Z["Mb_fold"](halo,foot)/Z["F"]["h"])
                row = lookup.get(round(mass,9))
                if row is None:
                    continue
                rr,mm,info = layout(halo)
                R = info["R_set"]*1000/((1+z)*Z["F"]["h"])
                idx = info["i_set"]
                native_edge_mass = (Z["Bar"](halo,foot,rr[idx])+
                                    Z["F"]["phantom"](Z["Mb_fold"](halo,foot),rr[idx],Z["F"]["a0c"](foot)))
                assert math.isclose(native_edge_mass,mm[idx],rel_tol=4e-12)
                rows.append(native(halo,foot,z,Z,R,row,True))
            assert len(rows) == len(lookup)
            groups[key] = rows
    assert sum(map(len,groups.values()))==1173
    h, Om = Z["F"]["h"],Z["F"]["Om"]
    result = dict(control=tilted_control(),h=h,Om=Om,lambda_kpc_minus2=3*(.1*h/C)**2*(1-Om),
                  lower_R3=.35,upper_R3=.90,groups=groups)
    Path(sys.argv[1]).write_text(json.dumps(result,indent=1,allow_nan=False)+"\n")
    for key,rows in groups.items():
        for run in ("zero","native"):
            numbers = [r[run]["gap_km2_s2"] for r in rows]
            ratios = [r[run]["gap_over_vc_l_squared"] for r in rows]
            err = max(r[run]["ode_error_km2_s2"] for r in rows)
            eg = min(rows,key=lambda r: abs(r["logMb"]-10))
            print(key,run,"N",len(rows),"excluded",sum(n>0 for n in numbers),
                  "min",min(numbers),"max",max(numbers),"min/v_l²",min(ratios),
                  "max/v_l²",max(ratios),"near10",eg[run]["gap_km2_s2"],"ODE max error",err)
    print("controls",result["control"],"lambda per kpc²",result["lambda_kpc_minus2"])


if __name__=="__main__":
    main()
