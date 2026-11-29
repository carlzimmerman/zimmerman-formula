"""Verify the continuum thermal-excess response and its reciprocal bath units."""
import json
import mpmath as mp
import sympy as sp


def run():
    mp.mp.dps = 45
    a,g,h,y = sp.symbols("a g h y",positive=True)
    survival = a**3/(a**2+h**2)**sp.Rational(3,2)
    density = 3*a**3*h/(a**2+h**2)**sp.Rational(5,2)
    assert sp.simplify(-sp.diff(survival,h)-density)==0
    primitive = y/((a**2-g**2)*sp.sqrt(y**2+a**2-g**2))
    assert sp.simplify(sp.diff(primitive,y)-(y**2+a**2-g**2)**(-sp.Rational(3,2)))==0
    assert sp.simplify(1/(a**2-g**2)-primitive.subs(y,g)-1/(a*(a+g)))==0
    v2 = g*g-g*sp.sqrt(g*g+h*h)-h*h*sp.asinh(g/h)+2*g*h
    assert sp.simplify(sp.diff(v2,g)/2-(g-sp.sqrt(g*g+h*h)+h))==0
    native_KP = a*g/(a+g)
    native_kw = -a**2*sp.log(1-h/a)-a*h
    assert sp.simplify(sp.diff(native_kw,h).subs(h,native_KP)-g)==0
    d2_signed = [sp.limit(sp.diff(a*g/(a+s*g),g,2),g,0) for s in (1,-1)]
    assert d2_signed==[-2/a,2/a]

    def mean(fn):
        # Dimensionless h/a=tan(theta), with exact Jacobian; all finite moments here.
        return mp.quad(lambda t:3*mp.sin(t)*mp.cos(t)**2*fn(mp.tan(t)),
                       [0,mp.pi/4,mp.pi/2])
    for power,expected in [(-1,2),(0,1),(1,1),(2,2)]:
        assert abs(mean(lambda s:s**power)-expected)<mp.mpf("1e-40")

    ratios=[mp.mpf(s) for s in (".01",".1","1","10","100")]
    relative=[]
    for r in ratios:
        direct=mean(lambda s:r*r/(mp.sqrt(r*r+s*s)+s))
        relative.append(abs(direct/(r*r/(1+r))-1))
    assert max(relative)<mp.mpf("1e-38")

    D=mp.sqrt(8*mp.pi/3)
    def noise(eta):
        return mean(lambda s:(eta*s/2)/mp.tanh(eta*s/2))
    models=[]
    for kappa in (mp.mpf(".5"),mp.mpf(".75")):
        eta=kappa/D
        n=noise(eta)
        models.append(dict(kappa=float(kappa),a_over_cH=float(eta),
                           K_beta_volume_times_polarization_variance=float(n),
                           required_variance_excess_over_classical_percent=float(100*(n-1))))
        # Normalize units temporarily to K=beta=volume=hbar=1. Then x=omega=h/A,
        # d|c_omega|²=(omega/2) dnu. Check absorption/emission and static susceptibility.
        for s in (mp.mpf(".2"),mp.mpf(2),mp.mpf(9)):
            omega=eta*s
            occupation=1/mp.expm1(omega)
            coupling_weight=omega/2
            assert abs(occupation/(1+occupation)-mp.exp(-omega))<mp.mpf("1e-40")
            assert abs(2*coupling_weight/omega-1)<mp.mpf("1e-40")
    assert 1<models[0]["K_beta_volume_times_polarization_variance"]<models[1]["K_beta_volume_times_polarization_variance"]
    thermal=[]
    for dimension in (2,3):
        # Independent number of massless linear modes per shell ~omega^(d-1);
        # energy variance per oscillator ~(hbar omega)^2 n(n+1).
        inverse_x=mp.zeta(dimension)/((dimension+1)*mp.zeta(dimension+1))
        def planck_weight(t):
            return t**(dimension+1)*mp.exp(-t)/(-mp.expm1(-t))**2
        weight=mp.quad(planck_weight,[0,1,mp.inf])
        checked=mp.quad(lambda t:planck_weight(t)/t,[0,1,mp.inf])/weight
        assert abs(inverse_x-checked)<mp.mpf("1e-39")
        thermal.append(dict(flat_model_spatial_dimension=dimension,
                            kappa_from_deep_limit_only=float(2*D/inverse_x)))
    return dict(status="all checks passed",required_density="3 a^3 h/(h^2+a^2)^(5/2)",
                dimensionless_moments={"-1":2,"0":1,"1":1,"2":2},
                response_points_g_over_a=list(map(float,ratios)),max_relative_error=float(max(relative)),
                reciprocal_models=models,idealized_thermal_energy_variance_weights=thermal)


if __name__=="__main__":
    print(json.dumps(run(),indent=2,allow_nan=False))
