"""Direction-dependent lapse/shift reduction for dynamical polarization, checked at two tunings."""
import json
import math
from pathlib import Path
import mpmath as mp
import numpy as np
from scipy.linalg import eigvalsh

HERE=Path(__file__).resolve().parent
H=1e-8
B=1-H/2


def independent_oblique():
    # Choose dimensionless test units with observable metric-polarization coupling.
    # Native physical couplings are much smaller; check their margins separately.
    D=5.; A=7.; G=.4; M=.9; p=np.array([.4,-.15,.25]); I=np.eye(3)
    worst=0.
    for a in np.linspace(0,np.pi,19):
        for b in np.linspace(.13,1.7,11):
            n=np.array([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)])
            t=np.array([-np.sin(b),np.cos(b),0.]); T=np.column_stack([t,np.cross(n,t)])
            L=((p@n)*T-n[:,None]*(p@T))/2
            Kq=M*I-M**2*L@np.linalg.solve(.5*np.eye(2)+M*L.T@L,L.T)
            local=(1/M+p@p/2)*I-np.outer(p,p)/2
            worst=max(worst,np.linalg.norm(np.linalg.solve(Kq,n)-local@n))
            kinetic=np.zeros((4,4)); kinetic[0,0]=A; kinetic[1:,1:]=Kq
            grad=np.diag([D,0.,0.,0.])+G*np.outer(np.r_[2*p@n,n],np.r_[2*p@n,n])
            roots=eigvalsh(grad,kinetic); u=D/A; s=G*n@local@n; e=4*G*(p@n)**2/A
            reduced=np.sort(np.r_[0.,0.,np.roots([1.,-(u+s+e),u*s])]); worst=max(worst,np.max(abs(reduced-roots)))
            criterion=G*(4*(p@n)**2/(A-D)+1/M+(p@p-(p@n)**2)/2)
            assert (criterion<1)==(roots[-1]<1)
    assert worst<1e-13
    return dict(directions=19*11,max_error=worst)


def physical():
    mp.mp.dps=65; h=mp.mpf('1e-8'); origA=4/h-2; A=4/h+6; D=4/h-2; u=D/A
    inputs=json.loads((HERE/'results.json').read_text())['cells']; out={}
    for key,g in inputs.items():
        maxGp2=mp.mpf(str(g['e'][1]))*origA/4; minGp2=mp.mpf(str(g['e'][0]))*origA/4
        # The two angular extrema follow from the linear-in-cos^2 coefficient criterion;
        # explicitly check 39 axis-to-equator points at both amplitude endpoints.
        maxima=[]; minima=[]
        for gp in (minGp2,maxGp2):
            for j in range(39):
                ct2=mp.mpf(j)/38; s=mp.mpf('.05')+gp*(1-ct2)/2; e=4*gp*ct2/A
                tr=u+s+e; hi=(tr+mp.sqrt(tr*tr-4*u*s))/2; lo=u*s/hi
                maxima.append(hi);minima.append(lo)
                assert 0<lo<=hi<1
        out[key]=dict(count=g['count'],maximum_rank_term=float(mp.mpf('.05')+maxGp2/2),
                      maximum_rank_term_minus_point05=float(maxGp2/2),sampled_fastest_speed=float(mp.sqrt(max(maxima))),
                      sampled_slowest_positive_speed=float(mp.sqrt(min(minima))))
    bound=734183424/8922115*(5/8)**4+3165142806/44610575/1024+1
    assert bound<14
    return dict(beta_over_Gamma=20,detuned_c2=h.__str__(),Fpp_upper_bound=bound,footings=out)


if __name__=='__main__':
    print(json.dumps(dict(reduction=independent_oblique(),physical=physical()),indent=2))
