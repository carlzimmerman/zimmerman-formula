"""Curvature shape derivatives and stationary clock tests; no radius profile is fitted."""
import hashlib
import json
import math
from pathlib import Path
import mpmath as mp
import sympy as sp

HERE = Path(__file__).resolve().parent
DYNAMICS = HERE.parents[1]
ROOT = DYNAMICS.parents[1]
KR = ROOT/'closure_2026_11_08/KR1_running_k_mass/kr1.json'
F1 = ROOT/'closure_2026_11_07/F1A_primary_cmb_audit/f1a.json'
PHASE = DYNAMICS/'family_clock/phase_run/results.json'
FAMILY = DYNAMICS/'family_clock/family_run/rows.json'
M = mp.mpf
mp.mp.dps = 50
C = M('299792.458')
b = 2*(1+1/M('5.41'))


def symbolics():
    I,R,L,s,ep=sp.symbols('I R L b e',positive=True)
    u=sp.symbols('u',real=True)
    B=L+s*I
    phi=(1+u**4)**sp.Rational(1,4)-1
    iphi=sp.diff(phi,u)
    p=ep*B*phi.subs(u,R/B)
    h=ep*sp.diff(iphi,u).subs(u,R/B)/B
    v=sp.Matrix([-s*R/B,1])
    assert all(sp.simplify(k)==0 for k in sp.hessian(p,(I,R))-h*v*v.T)
    assert sp.simplify(phi-u*iphi-((1+u**4)**-sp.Rational(3,4)-1))==0
    S=u**4/(1+u**4)
    orig=I**2*S.subs(u,R/B)
    for a,expr in [('II',sp.diff(orig,I,2)),('IR',sp.diff(orig,I,R)),('RR',sp.diff(orig,R,2))]:
        p1,p2=sp.diff(S,u),sp.diff(S,u,2)
        be=s*I/B
        pred={'II': 2*S+(2*be**2-4*be)*u*p1+be**2*u**2*p2,
              'IR': I/B*((2-be)*p1-be*u*p2),'RR': (I/B)**2*p2}
        assert sp.factor(expr-pred[a].subs(u,R/B))==0


def values():
    kr=json.loads(KR.read_text())['footings']
    fit=json.loads(F1.read_text())
    curves=json.loads(PHASE.read_text())['curves']
    family=json.loads(FAMILY.read_text())['groups']
    out={}
    for ft in ('canonical','alt'):
        cfg=kr[ft]['D0']
        mu=M(str(cfg['mu']))
        lam=M(str(cfg['lam']))
        eps=1/lam
        pole=1/mp.sqrt(lam)
        omega=M(str(fit[ft]['best_B2']['oc']))
        h0=M(str(fit[ft]['best_B2']['H0'])) if 'H0' in fit[ft]['best_B2'] else 100*M(str(fit[ft]['best_B2']['h']))
        I0=3*(100/C)**2*omega
        zeta=I0/(2*mu**2)
        qcap=1+pole
        def q(j):
            return 1+(j*zeta)/mp.sqrt(1+lam*(j*zeta)**2)
        shift=eps*b
        cap=C**2*mp.log(qcap/(q(1)-shift))
        means={}
        for name in ('Eilers','Ou','DR4'):
            w=M(str(curves[name]['work']))
            loggamma=(w-cap)/C**2
            speed=C*mp.sqrt(-mp.expm1(-2*loggamma))
            qo=qcap*mp.exp(-w/C**2)+shift
            y=qo-1
            deplete=y/(mp.sqrt(1-lam*y*y)*zeta)
            assert mp.almosteq(C**2*mp.log(qcap/(q(deplete)-shift)),w,rel_eps=M('1e-38'))
            means[name]=dict(work=float(w),min_stationary_speed_kms=float(speed),
                             max_aligned_outer_fraction=float(deplete))
        groups={}
        for key,rows in family.items():
            f,z=key.split('_z')
            if f!=ft: continue
            j=(1+M(z))**3
            extra=C**2*mp.log(q(j)/(q(j)-shift))
            weakcap=C**2*mp.log(qcap/(q(j)-shift))
            fail=sum(r['work']>float(M(str(r['D0']))+extra) for r in rows)
            capfail=sum(r['work']>float(weakcap) for r in rows)
            old=sum(r['work']>r['D0'] for r in rows)
            groups[z]=dict(n=len(rows),old_D0_fail=old,corrected_fail=fail,
                           absolute_pole_fail=capfail,work_cap_pole=float(weakcap))
        alg=cfg['GC']
        # KR1's exact energy-matched turnaround charge at zero amendment.
        zr=M(str(alg['z_where_background_equals_rho_ta']))
        Ita=I0*(1+zr)**3
        Om=(omega+M(str(fit[ft]['best_B2']['ob'])))/(h0/100)**2
        Lambda=3*(h0/C)**2*(1-Om) # flat matter+Λ reference, radiation omitted
        B=2*Lambda+b*Ita
        beta=b*Ita/B
        Z=Ita/(2*mu**2)
        root=mp.sqrt(1+lam*Z**2)
        EII_base=1/(2*mu**2*root**3)
        origII=EII_base+(1-4*beta+beta**2)/(4*20**2)
        k=eps*3/(2**(M(7)/4)*B)
        pII=EII_base+k*b*b
        pQ=q(Ita/I0)-eps*b*(1-2**(-M(3)/4))
        mloc=pQ/mp.sqrt(2*pII)
        def adiabatic(j,concave=False):
            # Exact homogeneous, zero-expansion Hamiltonian constraint with e_b=I/X.
            i=I0*j
            z=i/(2*mu**2)
            d=mp.sqrt(1+lam*z*z)
            V=i*z/(1+d)
            qp=1+z/d
            pressure=2*mu**2*z*z/(d*(d+1))
            base_ii=1/(2*mu**2*d**3)
            T=eps*20**2
            scale=2*Lambda+b*T*i/(T+i) if concave else 2*Lambda+b*i
            dscale=b*(T/(T+i))**2 if concave else b
            d2scale=-2*dscale/(T+i) if concave else 0
            phi=lambda u:(1+u**4)**M('.25')-1
            dp=lambda u:u**3/(1+u**4)**M('.75')
            dd=lambda u:3*u*u/(1+u**4)**M('1.75')
            rhs=(2*Lambda+b*i+2*V)/scale
            u=mp.findroot(lambda v:v-2*eps*phi(v)-rhs,rhs)
            chi=u*dp(u)-phi(u)
            cq=qp-eps*dscale*chi
            grad=1-2*eps*dp(u)
            du=(b+2*(qp-1)-rhs*dscale)/(scale*grad)
            if not concave:
                assert mp.almosteq(du,2*(2*Lambda*(qp-1)+b*pressure)/(scale**2*grad),rel_eps=M('1e-35'))
            slope=base_ii-eps*(d2scale*chi+dscale*u*dd(u)*du)
            kk=eps*dd(u)/scale
            hessian=base_ii+kk*(dscale*u)**2-eps*d2scale*chi
            mixed=-kk*dscale*u
            ad=hessian+mixed*(2*cq+2/M('5.41'))/grad
            iso=hessian+mixed*2*cq/grad
            assert mp.almosteq(slope,ad,rel_eps=M('1e-35')) and du>0
            assert concave or ad<=base_ii
            return dict(u=u,Q=cq,slope=ad,base=base_ii,fixed=hessian,
                        fixed_baryon=iso,shifted_energy=i+V+eps*scale*phi(u),du=du)
        # Enforce the original GC total clock energy at turnaround, retaining flat today's E0.
        today=I0*(1+zeta/(1+mp.sqrt(1+lam*zeta*zeta)))
        jmatch=mp.findroot(lambda j:adiabatic(j)['shifted_energy']-M('149.85')*today,150)
        tangent=adiabatic(jmatch)
        cross=mp.findroot(lambda j:adiabatic(j)['slope']/adiabatic(j)['base'],(500,1200))
        assert cross>jmatch and adiabatic(2*cross)['slope']<0
        tangent_data={k:float(v) for k,v in tangent.items()}
        tangent_data.update(jmatch=float(jmatch),slope_zero_at=float(cross),
                            tangent_proxy_mass=float(tangent['Q']/mp.sqrt(2*tangent['slope'])))
        j_alt=mp.findroot(lambda j:adiabatic(j,True)['shifted_energy']-M('149.85')*today,150)
        alt=adiabatic(j_alt,True)
        adaptive={k:float(v) for k,v in alt.items()}
        adaptive.update(jmatch=float(j_alt),T_over_I0=float(eps*20**2/I0),
                        tangent_proxy_mass=float(alt['Q']/mp.sqrt(2*alt['slope'])),
                        fixed_proxy_mass=float(alt['Q']/mp.sqrt(2*alt['fixed'])))
        tdelta=1-mp.sqrt(1-2*eps/2**(M(3)/4)) # u=+1
        sec_kpc=M('3.0856775814913673e16')/C
        dt=12*sec_kpc*(1/(1-tdelta)-1)
        out[ft]=dict(eps=float(eps),chemical_shift=float(shift),uncapped_work=float(cap),
                     curves=means,native=groups,reference_Lambda=float(Lambda),u1=dict(
                        beta=float(beta),bare_EII=float(EII_base),original_EII=float(origII),
                        perspective_EII=float(pII),partial_response_mass=float(mloc),
                        absolute_cT_shift=float(tdelta),tensor_lag_12kpc_s=float(dt)),
                     adiabatic_turnaround=tangent_data,concave_scale_turnaround=adaptive,
                     unit_phi_prime_effective_length_10s_pc=float(10/(sec_kpc/1000*eps)))
    return out


if __name__=='__main__':
    symbolics()
    out=values()
    print(json.dumps(dict(inputs={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (KR,F1,PHASE,FAMILY)},values=out),indent=2))
