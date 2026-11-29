"""Verify the two-horizon radial solvability test with SymPy and mpmath."""
import json
import mpmath as mp
import sympy as s


def run():
    x, a, p, K, V, G, q = s.symbols("x a p K V G q", positive=True)
    D = x**2 / (1-x) + 2*x + 2*s.log(1-x)
    W = (-a*p-a*a*s.log(1-p/a))/K
    assert s.simplify(s.diff(W,a).subs(p,a*x) + a*D/K) == 0
    assert s.simplify(s.diff(D,x)-x**2/(1-x)**2) == 0
    assert s.series(D,x,0,6).removeO() == x**3/3 + x**4/2 + 3*x**5/5
    assert s.simplify((s.diff(W,a)*a/(2*V)).subs(p,a*x).subs(a**2,q**2*G*V).subs(K,4*s.pi*G)
                      +q**2*D/(8*s.pi)) == 0
    r=s.symbols("r", positive=True)
    rb,rc=map(s.Integer,(1,3))
    L2=rb**2+rb*rc+rc**2
    m=rb*rc*(rb+rc)/(2*L2)
    f=1-2*m/r-r*r/L2
    assert f.subs(r,rb)==f.subs(r,rc)==0
    gb=48*m**2/r**6+24/L2**2
    assert s.simplify(gb-4*s.diff((f-1)*s.diff(f,r),r)/r**2)==0
    volume=(rc**3-rb**3)/3
    gb_integral=s.integrate(r*r*gb,(r,rb,rc))
    slope=s.factor(gb_integral/volume)  # fixture alpha=1
    assert slope==s.Rational(88,169)
    C=-slope*rb**3/3-4*s.diff(f,r).subs(r,rb)
    flux=C+slope*r**3/3-4*(f-1)*s.diff(f,r)
    derivative=s.cancel(flux/(r**2*f))
    assert all(s.limit(derivative,r,h).is_finite for h in (rb,rc))
    assert s.simplify(s.diff(flux,r)-r*r*(slope-gb))==0
    bump=(r-1)**2*(3-r)**2
    moment=s.integrate(r*r*bump**3,(r,rb,rc))
    mp.mp.dps=65
    def Dnum(t): return t*t/(1-t)+2*t+2*mp.log1p(-t)
    def avg(q_,eps):
        return q_**2/(8*mp.pi)*mp.quad(lambda t:t*t*Dnum(eps*(t-1)**2*(3-t)**2/q_),[1,2,3])/mp.mpf(26)*3
    leading=mp.mpf(int(moment.p))/int(moment.q)/(24*mp.pi)/(mp.mpf(26)/3)
    ratios=[]
    for q_ in [mp.mpf(1)/3,mp.mpf(1)/2,mp.mpf(1)]:
        eps=mp.mpf('1e-6')
        ratio=avg(q_,eps)/(leading*eps**3/q_)
        assert abs(ratio-1)<mp.mpf('0.000005')
        ratios.append(float(ratio))
    def inverse(eps,target):
        lo=mp.mpf(eps)*(1+mp.mpf('0.00001')); hi=mp.mpf(4)
        assert avg(lo,eps)>target>avg(hi,eps)
        for _ in range(120):
            mid=(lo+hi)/2
            if avg(mid,eps)>target: lo=mid
            else: hi=mid
        return float((lo+hi)/2)
    eps1,eps2=mp.mpf('0.08'),mp.mpf('0.12')
    target=mp.mpf('0.0001')
    roots=[inverse(e,target) for e in [eps1,eps2]]
    assert roots[0] < roots[1] and all(abs(avg(mp.mpf(root),e)-target)<mp.mpf('1e-18')
                                       for root,e in zip(roots,(eps1,eps2)))
    # With b fixed, solve its constitutive equation rather than prescribing P.
    def slaved_mean(q_,amplitude):
        def integrand(t):
            b=amplitude*(t-1)**2*(3-t)**2
            if b == 0:
                return mp.mpf(0)
            x=2/(1+mp.sqrt(1+4*q_/b))
            return t*t*Dnum(x)
        return q_**2/(8*mp.pi)*mp.quad(integrand,[1,2,3])/(mp.mpf(26)/3)
    def slaved_root(amplitude):
        lo,hi=mp.mpf(".001"),mp.mpf(8)
        assert slaved_mean(lo,amplitude)<target<slaved_mean(hi,amplitude)
        for _ in range(82):
            mid=(lo+hi)/2
            if slaved_mean(mid,amplitude)<target: lo=mid
            else: hi=mid
        return float((lo+hi)/2)
    roots_b=[slaved_root(e) for e in (eps1,eps2)]
    assert roots_b[0]>roots_b[1]
    assert all(abs(slaved_mean(mp.mpf(root),e)-target)<mp.mpf("1e-18")
               for root,e in zip(roots_b,(eps1,eps2)))
    return dict(fixed_baryon_reduced_inversion=dict(b_over_sqrt_GU_amplitudes=[float(eps1),float(eps2)],
                target_mean_eta=float(target),inferred_kappa=roots_b),
                test_geometry="rb=1, rc=3, L^2=13, GM=6/13, alpha=1, all in fixture units",
                stationary_unloaded_potential_slope=str(slope),
                unloaded_scalar_radial_derivative=str(derivative),
                endpoint_derivatives=[str(s.limit(derivative,r,h)) for h in (rb,rc)],
                cubic_radial_integral=str(moment),normalized_cubic_coefficient=str(s.factor(moment/(24*s.pi*volume))),
                ratio_to_leading_at_epsilon_1e_minus_6=ratios,
                diagnostic_inversion=dict(p_over_sqrt_GU_amplitudes=[float(eps1),float(eps2)],
                                          target_mean_eta=float(target),inferred_kappa=roots),
                status="all tests passed")


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
