"""Principal pencil of a dynamical polarization with a covariant Maxwell term."""
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.linalg import eigvals

HERE=Path(__file__).resolve().parent
ROOT=next(p for p in HERE.parents if (p/'closure_2026_11_29').is_dir())
FAMILY=ROOT/'closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/run/values.json'
FORM=ROOT/'action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json'
H=1.e-8
C2=H
A=6+4/C2
D=4/H-2
J=.1
THETA=1.e-4
LENGTH={'canonical':.0217,'alt':.0229}
LIGHT=299792.458


def matrix(lam,u,angle,g):
    """8 normalized physical coordinates and 3 normalized auxiliary shifts."""
    uk=u*math.cos(angle)
    ut=u*math.sin(angle)
    z,vx,vy,hp,hx,qx,qy,qz,tx,ty,w=np.eye(11)
    a=np.diag([lam*lam-D/A,lam*lam-1,lam*lam-1,lam*lam-1,lam*lam-1,
               0.,0.,0.,.5,.5,-1.])
    def add(coef,vec):
        a[:]+=coef*np.outer(vec,vec)
    for vec in (lam*qx+uk*tx/2,lam*qy+uk*ty/2,lam*qz-ut*tx/2):
        add(1.,vec)
    add(-g,qz+2*uk*z/math.sqrt(A))
    add(J*(lam*lam-1),qx+ut*z/math.sqrt(A)+ut*hp/math.sqrt(2))
    add(J*(lam*lam-1),qy+ut*hx/math.sqrt(2))
    # w=sqrt(c2)*(div N_L-(3+2/c2) dot zeta).
    add(J,lam*(qz-uk*(2+2/C2)*z/math.sqrt(A))-ut*(tx-vx/math.sqrt(H))-uk*w/math.sqrt(C2))
    aux=a[8:,8:]
    assert np.linalg.eigvalsh(aux)[0]<0<np.linalg.eigvalsh(aux)[1]
    return a[:8,:8]-a[:8,8:]@np.linalg.solve(aux,a[8:,:8])


def check_pencil(u,angle,g):
    minus,zero,plus=[matrix(t,u,angle,g) for t in (-1.,0.,1.)]
    kin=(plus+minus)/2-zero
    grad=-zero
    mix=(plus-minus)/2
    roots=eigvals(np.block([[np.zeros((8,8)),np.eye(8)],[grad,-mix]]),
                  np.block([[np.eye(8),np.zeros((8,8))],[np.zeros((8,8)),kin]]))
    speed=np.sort(roots.real[roots.real>0])
    assert len(speed)==8 and max(abs(roots.imag))<1e-12
    assert min(speed)>0 and max(speed)<1+2e-12
    assert max(np.linalg.norm(plus[:,j]) for j in (3,4))<1e-15
    assert np.max(abs(matrix(.41,u,angle,g)-(.41**2*kin+.41*mix-grad)))<2e-15
    return (speed,np.linalg.eigvalsh(kin)[0],np.linalg.eigvalsh(grad)[0])


def moments():
    sym=sp.symbols('q')
    pieces=json.loads(FORM.read_text())['pieces']
    mass=0; first=0
    for lo,hi,poly in pieces:
        a,b=sp.Rational(lo),sp.Rational(hi)
        f=sp.sympify(poly)
        mass+=sp.integrate(f,(sym,a,b))
        first+=sp.integrate(sym*f,(sym,a,b))
    assert mass==1 and first==sp.Rational(1,2)
    return [str(mass),str(first)]


def main():
    vals={}
    for key,group in json.loads(FAMILY.read_text())['static'].items():
        foot=key.split('_')[0]
        il=[]
        for row in group['uncapped_cells']:
            xR=row['R3_kpc']/row['rM_kpc']
            x=.5/xR**2+math.hypot(.5/xR**2,1/xR)
            flux=x/(1+x)
            a=row['a0_km2_s2_kpc']
            u2=20*(1-H/2)*(a*LENGTH[foot]/LIGHT**2)**2*flux**2
            il.append(u2)
        vals[key]=dict(count=len(il),Mp2=[min(il),max(il)])
    n=sum(v['count'] for v in vals.values())
    assert n==1173
    u2min=min(v['Mp2'][0] for v in vals.values())
    u2max=max(v['Mp2'][1] for v in vals.values())
    def source(u2):
        z=J/(J+1/(1+u2/2))
        return math.sqrt(z*u2)/(1+u2/2)
    # Check real cells' full invariant p2 range at 17 intermediate
    # magnitudes and 19 directions, then vacuum and transition-curvature controls.
    kmin=2; gmin=2; speedmin=2; speedmax=0; total=0; axis_error=0; odd_error=0
    for u2 in np.geomspace(u2min,u2max,17):
        for angle in np.linspace(0,np.pi/2,19):
            speed,c,d=check_pencil(math.sqrt(u2),angle,.05)
            kmin=min(kmin,c);gmin=min(gmin,d)
            speedmin=min(speedmin,speed[0]);speedmax=max(speedmax,speed[-1]);total+=1
            uk=math.sqrt(u2)*math.cos(angle)
            ut=math.sqrt(u2)*math.sin(angle)
            odd=math.sqrt(J*(1+uk**2/2)/(1+J+J*u2/2))
            odd_eigen=np.zeros(8)
            odd_eigen[6]=1.
            odd_eigen[4]=-J*ut/math.sqrt(2)/(1+J*ut**2/2)
            odd_error=max(odd_error,np.linalg.norm(matrix(odd,math.sqrt(u2),angle,.05)@odd_eigen))
            if angle==0:
                exact=math.sqrt(J/(J+1/(1+u2/2)))
                axis_error=max(axis_error,abs(speed[1]-exact),abs(speed[2]-exact))
    for g in (THETA/20,.05,.6813):
        for u2 in (0,u2max):
            for ang in (0,.2,.7,np.pi/2):
                check_pencil(math.sqrt(u2),ang,g)
    assert axis_error<8e-14
    assert odd_error<2e-15
    return dict(cell_groups=vals,cells=n,Mp2_range=[u2min,u2max],
                shifts_squared_in_scalar_shift_bound=J*u2max/C2,
                relative_loss_of_vector_gradient=J*u2max/(1-J*u2max/C2)/H,
                aligned_normalized_shift_source=[source(u2min),source(u2max)],
                rational_archive_moments=moments(),
                active_cell_angle_magnitude_grid=total,
                active_speeds=[speedmin,speedmax],active_min_normalized_kinetic_eigenvalue=kmin,
                active_min_normalized_gradient_eigenvalue=gmin,axis_transverse_speed_error=axis_error,
                oblique_odd_analytic_eigenvector_error=odd_error,
                vacuum_new_speeds=[math.sqrt(THETA/(20*(1+J))),math.sqrt(J/(1+J))])


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
