"""Beat average on the actual even-action Cartesian jets of two carriers."""
import json
import math
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
C = 299792.458
EPS = 1e-4
RATIOS = [.1, .5, .9, .99, .997, .999, .9997, .9999, 1.]
SPEEDS = [30., 144., 500.]
DENSITIES = [1e3, 1e5]


def grid(n):
    lo = np.r_[0., np.geomspace(1e-9, math.pi, 43)]
    gl, weight = leggauss(n)
    widths = np.diff(lo)[:, None]
    theta = lo[:-1, None]+(gl+1)*widths/2
    return np.sin(theta.ravel()/2)**2, (weight*widths/(2*math.pi)).ravel()


def parameters(foot):
    kr = json.loads((ROOT/'closure_2026_11_08/KR1_running_k_mass/kr1.json').read_text())
    f1 = json.loads((ROOT/'closure_2026_11_07/F1A_primary_cmb_audit/f1a.json').read_text())
    k = kr['footings'][foot]['D0']
    delta = 1/math.sqrt(k['lam'])
    ys = 2*k['mu']**2*delta
    i0 = 3*(100/C)**2*f1[foot]['best_B2']['oc']
    q0 = 1+delta*(i0/ys)/math.hypot(1,i0/ys)
    return delta, ys/(i0/q0)


def periodic(param, n, den, speed):
    """True equal-beam standing train from the autonomous radial first integral."""
    delta, ys_y0 = param
    ys = ys_y0/den
    qs = 1+delta
    beta = speed/C
    k = qs*beta/math.sqrt(1-beta*beta)
    omega = math.hypot(qs,k)
    def coeff(y):
        q=qs*np.ones_like(y)
        for _ in range(4):
            x=y*q/ys
            h=np.hypot(1,x)
            dq=-delta/(h*(h+x))
            q=qs+dq
        zm=(k*k-dq*(q+qs))/q**2
        alpha=.05*np.exp(-ys/y)
        hx=np.hypot(1,zm)
        extra=.5*dq**2*y+delta*ys*(1-1/(h+x))+.5*y*q*q*alpha*zm**2/(1+hx)
        return extra,alpha*zm/hx
    # y=2 sin^2(phi) removes the amplitude turning-point singularity.
    s2,weights=grid(n)
    y=2*s2
    extra,rz=coeff(y)
    emax,_=coeff(np.array(2.))
    slope2=k*k*(2-y)+2*(emax-extra)
    rate=np.sqrt((2-y)/slope2)
    dwell=weights*rate
    dwell/=sum(dwell)
    kappa=1/np.dot(weights,rate)
    yavg=np.dot(dwell,y)
    xx=np.dot(dwell,slope2)
    excess_j=np.dot(dwell,y*rz)/yavg
    excess_p=(k*k+emax-xx)/xx
    side_bound=(xx/(kappa**2*yavg)-1)/8
    assert side_bound>-2e-13
    return dict(density=den,speed=speed,kappa_over_k_minus_one=kappa/k-1,
                mean_intensity=yavg,charge_excess_over_canonical=excess_j,
                longitudinal_stress_excess_over_canonical_kinetic=excess_p,
                harmonic_intensity_upper=max(0.,side_bound))


def rows(param, n, den, speed, ratio, step=4e-6):
    sine, weights = grid(n)
    delta, ys_y0 = param
    ys = ys_y0/den  # all intensities are in units of the unperturbed mean
    qs = 1+delta
    beta = speed/C
    k = qs*beta/math.sqrt(1-beta*beta)
    omega = math.hypot(qs,k)
    y1 = 1/(1+ratio*ratio)
    y2 = 1-y1
    def average(u, v, omega2_offset=0., kfactor=1.):
        a,b = math.sqrt(u),math.sqrt(v)
        # theta=0 is the destructive fringe; no near-node cancellation.
        y = (a-b)**2+4*a*b*sine
        p = kfactor*k*(a-b)*(a+b)/y
        q = qs*np.ones_like(y)
        for _ in range(4):
            x = y*q/ys
            h = np.hypot(1,x)
            dq = -delta/(h*(h+x))
            q = qs+dq
        alpha = .05*np.exp(-ys/y)
        s = (p/q)**2
        # omega^2-q^2 = k^2-(q-qs)(q+qs).
        zm = (k*k+omega2_offset-dq*(q+qs))/q**2-s
        hz = np.hypot(1,zm)
        f = zm**2/(1+hz)
        g0 = np.maximum(0,1-4*zm**2)
        g = g0**4
        gp = -32*zm*g0**3
        ls = s/(1+s)
        rr = f-EPS*g*ls
        rz = zm/hz-EPS*gp*ls
        rs = -EPS*g/(1+s)**2
        # V - qs^2 y/2 from the Legendre energy, stable in the saturated core.
        minus_dv = .5*dq**2*y+delta*ys*(1-1/(h+x))
        la = minus_dv + .5*y*q*q*alpha*rr
        phase = y*alpha*rz
        spatial = y*alpha*(rz-rs)
        vals = [la, omega*phase, spatial*p, omega**2*phase-la,
                spatial*p**2+la, la, omega*phase*p, -omega*y*alpha*rs*p,
                y*p**2, minus_dv, .5*y*q*q*alpha*f, -.5*y*q*q*alpha*EPS*g*ls]
        return np.array([np.dot(z,weights) for z in vals])
    both = average(y1,y2)
    one = average(y1,0)+average(0,y2)
    connected = both-one
    # Logarithmic-envelope derivatives with intensities treated independently.
    def slopes(idx):
        u,v = (y1,y2)
        out=[]
        for sign in (1.,-1.):
            if idx==0:
                args=(u*math.exp(sign*step),v)
            else:
                args=(u,v*math.exp(sign*step))
            out.append(average(*args))
        return (out[0]-out[1])/(2*step)
    da, db = slopes(0), slopes(1)
    if ratio==.9997 and speed==144.:
        dt=1e-8
        dtime=(average(y1,y2,omega2_offset=dt)[0]-average(y1,y2,omega2_offset=-dt)[0])/(2*dt)
        assert abs(2*omega*dtime-both[1])<5e-15
        dk=1e-5
        dspace=(average(y1,y2,kfactor=1+dk)[0]-average(y1,y2,kfactor=1-dk)[0])/(2*dk)
        assert abs(both[0]-dspace-both[4])<2e-10*k*k
    # Equivalent continuity and momentum quantities normalized to a nonzero
    # unsigned counterstream scale when net current vanishes.
    assert abs(both[8]-k*k*abs(y1-y2))<3e-14*k*k
    return dict(density=den, speed=speed, amplitude_ratio=ratio,
                action_over_kinetic=both[0]/k**2,
                connected_action_over_kinetic=connected[0]/k**2,
                charge_over_dust=both[1]/omega,
                flux_over_unsigned_dust=both[2]/k,
                energy_over_dust=both[3]/omega**2,
                stress_over_dust=both[4]/k**2,
                transverse_stress_over_dust=both[5]/k**2,
                momentum_over_unsigned=both[6]/(omega*k),
                frame_tilt_source_over_momentum=both[7]/(omega*k),
                connected_stress_over_dust=connected[4]/k**2,
                stress_gradient_unit_bounds=(abs(da[4])+abs(db[4]))/k**2,
                projected_frequency_shift_over_beta2=[-da[0]/(y1*omega*beta**2),
                                                    -db[0]/(y2*omega*beta**2)],
                d0_action_over_kinetic=both[9]/k**2,
                invariant_action_over_kinetic=both[10]/k**2,
                tilt_action_over_kinetic=both[11]/k**2)


if __name__=='__main__':
    data={}
    for foot in ('canonical','alt'):
        p=parameters(foot)
        records=[rows(p,40,d,v,r) for d in DENSITIES for v in SPEEDS for r in RATIOS]
        check=rows(p,60,1e5,500.,.999)
        ref=next(z for z in records if (z['density'],z['speed'],z['amplitude_ratio'])==(1e5,500.,.999))
        err=max(float(np.max(abs(np.array(check[k])-np.array(ref[k])))) for k in ref)
        assert err<5e-10
        fine=rows(p,60,1e5,500.,.999,step=1e-6)
        gradient_diff=abs(fine['stress_gradient_unit_bounds']-check['stress_gradient_unit_bounds'])
        assert gradient_diff<2e-6
        trains=[periodic(p,48,d,v) for d in DENSITIES for v in SPEEDS]
        train_fine=periodic(p,80,1e3,30.)
        train_err=max(abs(train_fine[k]-trains[0][k]) for k in train_fine)
        assert train_err<5e-9
        data[foot]=dict(ys_over_ycos=p[1],quadrature_max_check=err,
                        step_check=gradient_diff,rows=records,
                        periodic_train_grid_check=train_err,periodic_trains=trains)
    print(json.dumps(data,indent=2))
