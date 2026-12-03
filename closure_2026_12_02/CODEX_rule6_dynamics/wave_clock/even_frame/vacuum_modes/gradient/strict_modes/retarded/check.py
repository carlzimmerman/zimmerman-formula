"""Exact identities for the unprojected gauge symbol and a sourced compression."""
import json
import importlib.util
import math
from pathlib import Path
import numpy as np
import sympy as s

R = s.Rational
SPATIAL = [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]


def coordinates():
    symbols=s.symbols('n nx ny nz hxx hyy hzz hxy hxz hyz vx vy vz qx qy qz')
    n=symbols[0]
    shift=s.Matrix(symbols[1:4])
    h=s.zeros(3)
    for (i,j),z in zip(SPATIAL,symbols[4:10]):
        h[i,j]=h[j,i]=z
    return symbols,n,shift,h,s.Matrix(symbols[10:13]),s.Matrix(symbols[13:16])


def action(t,k,u,H,c,g,j):
    fields,n,shift,h,v,q=coordinates()
    norm=lambda a:a.dot(a)
    K=(t*h-k*shift.T-shift*k.T)/2
    trh=s.trace(h)
    lag=s.trace(K*K)-s.trace(K)**2
    lag+=norm(k)*(trh**2-s.trace(h*h))/4+norm(h*k)/2-(k.dot(h*k))*trh/2
    lag+=n*(norm(k)*trh-k.dot(h*k))
    lag+=H*norm(t*v+k*n)-c*(k.dot(v-shift)+t*trh/2)**2-H*norm(k.cross(v))
    cov=q+h*u/2
    div=k.dot(q)-k.dot(h*u)/2+k.dot(u)*trh/2
    lag+=norm(t*q+(k.dot(u)*shift-k*u.dot(shift))/2)-g*div**2
    lag+=j*(norm(t*cov+k*u.dot(v-shift))-norm(k.cross(cov)))
    return s.hessian(lag,fields)/2


def coordinate_gauge(t,k,u):
    cols=[]
    for mu in range(4):
        b=s.eye(4)[:,mu]
        b0=b[0]; spatial=b[1:4,:]
        shift=t*spatial+k*b0
        h=k*spatial.T+spatial*k.T
        q=(k*u.dot(spatial)-u.dot(k)*spatial)/2
        cols.append(s.Matrix([-t*b0,*shift,*[h[i,j] for i,j in SPATIAL],*(k*b0),*q]))
    return s.Matrix.hstack(*cols)


def spatial_slice(k):
    """k in the x-z plane, unit normalized; vector tilt has no longitudinal part."""
    tr=s.Matrix([k[2],0,-k[0]])
    y=s.Matrix([0,1,0])
    e=s.eye(16)
    cols=[e[:,i] for i in range(4)]
    for h in (2*s.eye(3),tr*tr.T-y*y.T,tr*y.T+y*tr.T):
        cols.append(s.Matrix([0]*4+[h[i,j] for i,j in SPATIAL]+[0]*6))
    for v in (tr,y):
        cols.append(s.Matrix([0]*10+list(v)+[0]*3))
    return s.Matrix.hstack(*cols,*[e[:,i] for i in range(13,16)])


def source(t,k):
    ti=k*k.T+(t*t-k.dot(k))*s.eye(3)
    return s.Matrix([-k.dot(k),*(-t*k),
                     *[ti[i,j]/(2 if i==j else 1) for i,j in SPATIAL],*[0]*6])


def checks():
    rays=[s.Matrix([0,0,1]),s.Matrix([R(3,5),0,R(4,5)]),s.Matrix([1,0,0])]
    H=R(1,10**8); g=R(1,20); j=R(1,10)
    u=s.Matrix([0,0,R(1,10**9)])
    time=s.eye(16)[:,4:]
    count=0; constants=[]
    for k in rays:
        space=spatial_slice(k)
        ratios=[]
        for t in (-2,R(-1,2),R(1,3),s.I,2):
            p=action(t,k,u,H,H,g,j)
            gauge=coordinate_gauge(t,k,u)
            assert p*gauge==s.zeros(16,4)
            J=source(t,k)
            assert gauge.T*J==s.zeros(4,1)
            temporal=time.T*p*time
            spatial=space.T*p*space
            ratio=s.factor(temporal.det(method='domain-ge')/spatial.det(method='domain-ge'))
            change=s.Matrix.hstack(time,gauge).det()/s.Matrix.hstack(space,gauge).det()
            assert ratio==change**2
            ratios.append(s.factor(ratio/t**8))
            # Solving the 12 temporal equations enforces all four dropped constraints.
            x=time*temporal.inv(method='DM')*time.T*J
            assert p*x==J
            count+=1
        assert len(set(ratios))==1
        constants.append(str(ratios[0]))
    return dict(rational_or_complex_covectors=count,det_ratio_over_tau8=constants)


def independent_schur():
    path=Path(__file__).resolve().parents[1]/'check.py'
    spec=importlib.util.spec_from_file_location('strict_symbol',path)
    strict=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(strict)
    H=R(1,10**8);k=s.Matrix([0,0,1]);mag=R(1,10**9)
    basis=spatial_slice(k)
    scale=np.zeros((8,8))
    for i,weight in enumerate((1/math.sqrt(strict.A),math.sqrt(2),math.sqrt(2),
                               1/math.sqrt(strict.H),1/math.sqrt(strict.H),1,1,1)):
        scale[i,[0,3,4,1,2,5,6,7][i]]=weight
    err=0.
    for sine,cosine in ((0,1),(R(3,5),R(4,5)),(1,0)):
        u=mag*s.Matrix([sine,0,cosine])
        for tau in (R(-1,2),R(41,100),R(2)):
            full=basis.T*action(tau,k,u,H,H,R(1,20),R(1,10))*basis
            schur=full[4:,4:]-full[4:,:4]*full[:4,:4].inv()*full[:4,4:]
            a=scale.T@np.array(schur,float)@scale
            ref=strict.matrix(float(tau),float(mag),math.acos(float(cosine)),.05)
            err=max(err,np.max(abs(a-ref)))
    assert err<3e-14
    return dict(cases=9,max_abs_error=err)


def axis_transfer():
    t,k=s.symbols('t k');e=s.eye(4)
    h,zz,v,q=[e[:,i] for i in range(4)]
    H=R(1,10**8);j=R(1,10);g=R(1,20);u=R(1,10**9)
    sq=lambda a:a*a.T
    p=(k*k-t*t)*sq(h)/2-t*t*(h*zz.T+zz*h.T)/2
    p+=H*t*t*sq(v)-H*sq(k*v+t*(h+zz/2))+t*t*sq(q)-g*k*k*sq(q+u*h)
    p+=j*sq(t*(q+u*zz/2)+k*u*v)
    J=(t*t-k*k)*h+t*t*zz/2
    det=s.factor(p.det(method='domain-ge'))
    cofactor=s.factor((q+u*h).dot(p.adjugate(method='domain-ge')*J))
    num,den=s.fraction(s.cancel(cofactor/det))
    norm=s.expand(den).coeff(t,4)
    num=s.expand(num/norm);den=s.expand(den/norm)
    assert s.Poly(den,t,k).total_degree()==4 and den.coeff(t,4)==1
    assert s.rem(det,t**4,t)==0
    assert s.gcd(num,den)==1 and num!=0
    x=s.symbols('x')
    poles=s.nroots(den.subs(k,1).subs(t**2,x),n=45)
    residues=[s.N(num.subs(k,1).subs(t**2,z)/
              s.diff(den.subs(k,1).subs(t**2,x),x).subs(x,z),15) for z in poles]
    assert all(0<z<1 for z in poles)
    assert all(z!=0 for z in residues)
    return dict(U=float(u),H=float(H),j=float(j),g=float(g),
                numerator_exact=str(num),denominator_monic_exact=str(den),
                speeds=[float(s.sqrt(z)) for z in poles],
                dimensionless_residues_in_tau_squared=[float(z) for z in residues])


if __name__=='__main__':
    print(json.dumps(dict(gauge=checks(),independent_spatial_schur=independent_schur(),
                          even_compression=axis_transfer()),indent=2))
