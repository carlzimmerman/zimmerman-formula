"""Frozen principal modes, physical twist tail, and native compact-law cell diagnostics."""
import hashlib
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p/'closure_2026_11_29').is_dir())
CELLS = ROOT/'closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/run/values.json'
FORM = ROOT/'action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json'
H = 1e-8
BGR = 1-H/2
C2 = H/(1-2*H)
A = 6+4/C2
LIGHT = 299792.458
LENGTH = {'canonical':.0217, 'alt':.0229}  # kpc
AU_PER_KPC = 206264806.24709636


def grid_checks():
    worst = 0.
    for x in (.01, .1, 1., 10.):
        dt, dp = 2*BGR/(1+x), 2*BGR/(1+x)**2
        d = np.diag([dt,dt,dp]); factor=1.000000003
        for angle in np.linspace(0,np.pi/2,21):
            n = np.array([np.sin(angle),0,np.cos(angle)])
            basis = np.array([[np.cos(angle),0,-np.sin(angle)],[0.,1.,0.]])
            matrix = d - np.outer(d@n,d@n)/(n@d@n)
            direct = basis @ matrix @ basis.T
            prediction = np.diag([dt*dp/(n@d@n),dt])
            worst = max(worst, np.max(abs(direct-prediction)),np.linalg.norm(matrix@n))
            # The primal auxiliary P is restricted by n.P=0 at strict principal order.
            primal = np.linalg.inv(basis @ np.linalg.inv(d) @ basis.T)
            worst=max(worst,np.max(abs(primal-prediction)))
            for k in (.01,1.,100.):
                original=np.linalg.inv(np.linalg.inv(d)+k*k*np.outer(n,n))
                dual=d-np.outer(d@n,d@n)/(1/k**2+n@d@n)
                worst=max(worst,np.max(abs(original-dual)))
            assert np.max(H/(H+factor**2*np.diag(direct)))<=1.
    assert worst < 2e-11 and abs((4/H-2)/A-1)<3e-16
    return dict(samples=84,max_abs_matrix_difference=worst)


def twist_tail():
    mp.mp.dps=85
    h=mp.mpf('1e-8'); b=1-h/2; x=mp.mpf('.1'); B=mp.mpf('1.000000000001')
    dt,dp=2*b/(1+x),2*b/(1+x)**2
    L=B**2*dt*dp; ax,az=h*dt+L,h*dp+L
    # On the complex zero of Q(k) with kx=1 and kz=i sqrt(ax/az).
    R=1-ax/az; D=dt-dp*ax/az
    symbol_numerator=h*R**2*D
    assert abs(R-h*(dp-dt)/az)<mp.mpf('1e-80')
    assert abs(D-L*(dt-dp)/az)<mp.mpf('1e-80')
    norm=2*mp.pi*mp.sqrt(ax*az)
    def green(x,z):
        return -mp.log(mp.sqrt(x*x/ax+z*z/az))/norm
    # Apply (-Delta)^2 (-dt d_x^2-dp d_z^2) to the elliptic kernel away from its support.
    deriv=lambda i,j: mp.diff(green,(mp.mpf(1),mp.mpf(0)),(i,j))
    realspace=h*(dt*deriv(6,0)+(2*dt+dp)*deriv(4,2)+(dt+2*dp)*deriv(2,4)+dp*deriv(0,6))
    exact=120*symbol_numerator/norm
    rel=abs(realspace/exact-1)
    assert 0<abs(exact)<1 and rel<mp.mpf('1e-55')
    return dict(test_constitutive_x=float(x),working_decimal_digits=mp.mp.dps,
                complex_pole_numerator=float(symbol_numerator),abs_realspace_curl_kernel_x1=float(abs(exact)),
                relative_error_independent_sixth_derivative=float(rel))


def blend_checks():
    form=json.loads(FORM.read_text()); q=sp.symbols('q'); total=0; rows={}; previous=None
    for a,b,expr in form['pieces']:
        left,right=sp.Rational(a),sp.Rational(b); f=sp.sympify(expr)
        if previous is not None:
            assert previous.subs(q,left)==f.subs(q,left)
        first=total+sp.integrate(f,(q,left,q)); total=first.subs(q,right)
        for v in ('1/100','1/10','1/2','5/8','3/4','9/10','1'):
            value=sp.Rational(v)
            if left<value<=right: rows[v]=float(f.subs(q,value))
        previous=f
    assert total==1 and previous.subs(q,1)==1
    assert math.isclose(rows['1/100']/rows['1/10'],1e-4,rel_tol=1e-14)
    return rows


def cell(row, foot):
    r,rm,mb,a=[row[k] for k in ('R3_kpc','rM_kpc','M_solar','a0_km2_s2_kpc')]
    G=a*rm**2/mb; u=r/rm; x=.5/u**2+math.hypot(.5/u**2,1/u)
    cold=mb*(math.hypot(.5,u)-.5); y=G*cold/(r*r*a)
    pi=mb/(4*math.pi*r*rm**2*math.hypot(.5,u)); rho_de=4*a*a/(G*LIGHT**2)
    assert math.isclose(y,x/(1+x),rel_tol=3e-13) and math.isclose(cold/mb,row['edge_cold_Mb'],rel_tol=3e-13)
    gamma=2*math.pi*G*LENGTH[foot]**2; chi=gamma*pi/LIGHT**2
    assert pi>rho_de and x>.001
    dp=2*BGR/(1+x)**2; dt=2*BGR/(1+x); B=1+chi
    ell=LENGTH[foot]/(math.sqrt(2)*(1+x)) # radial susceptibility length
    restoring=ell*math.sqrt(H/(B**2*dp-H))
    def radial_speed(lam_au):
        kl=ell*AU_PER_KPC/lam_au
        ceff=H+B**2*dp/(1+kl**2)
        return math.sqrt((4/ceff-2)/A)
    return {'R3_kpc':r,'x_p':x,'Pi_over_rhoDE':pi/rho_de,'chi':chi,'radial_ell_pc':1000*ell,
            'bare_equal_length_AU':restoring*AU_PER_KPC,'axis_scalar_speed_1AU':radial_speed(1.),
            'axis_scalar_speed_10AU':radial_speed(10.),'uv_min_vector_speed':math.sqrt(H/(H+B**2*dt)),
            'uv_max_vector_speed':math.sqrt(H/(H+B**2*dp))}


def cells():
    data=json.loads(CELLS.read_text())['static']; out={}
    for key,group in data.items():
        rows=[cell(row,key.split('_')[0]) for row in group['uncapped_cells']]
        out[key]=dict(count=len(rows),ranges={k:[min(r[k] for r in rows),max(r[k] for r in rows)] for k in rows[0]})
    assert sum(g['count'] for g in out.values())==1173
    return out


if __name__=='__main__':
    print(json.dumps(dict(inputs={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (CELLS,FORM)},
                          matrix=grid_checks(),twist=twist_tail(),regularizer_Fpp=blend_checks(),cells=cells()),indent=2))
