"""Exact averaged inequalities, coupled spherical initial data and a dust control."""
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
BASE = HERE.parents[2]
TFD = ROOT/"closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/run/values.json"
FIT = ROOT/"closure_2026_11_07/F1A_primary_cmb_audit/f1a.json"
KR = ROOT/"closure_2026_11_08/KR1_running_k_mass/kr1.json"
CLOUD = BASE/"wave_clock/sphere/run/higher.json"
TARGET = BASE/"delivery/run/result.json"
C = 299792.458
G = 4.30091727003628e-6
M = 1e-20*3.085677581491367e19/1.973269804593025e-7  # kpc^-1
GYR_KMS_KPC = 365.25*86400*1e9/3.085677581491367e16
N0 = math.sqrt(1-(1000/C)**2)
ALPHA,EPS,EMAX = .05,1e-4,.00018
A = ALPHA*(1+2*EMAX)
H = 6*A
E = 2*ALPHA*EMAX*(1+16*EPS)
J = 1+16*EPS


def closure(I,mu,lam):
    X = I/(2*mu*mu)
    h = np.hypot(1.,np.sqrt(lam)*X)
    q = 1+X/h
    Y = I/q
    e = X/(h**3+lam*X**3)
    return q,Y,e,1+X/(h+1)


def metric_gap(q0,qs,threshold=2.):
    # N in [N0,1], q in [1,qs]; both contain 1.
    detune = max(qs-1,1/N0-1)
    mean_q2 = 1+(q0*q0-1)*(1-1/threshold)
    d = mean_q2-(1+E)/N0**2-H*detune**2
    assert 0<d and H<1 and A+E+2*ALPHA*EMAX*EPS<1
    return d, d*N0*N0


def shell(row,oc,q0,gap):
    R,rm,mb,a0 = [row[k] for k in ("R3_kpc","rM_kpc","M_solar","a0_km2_s2_kpc")]
    rho0 = 3*.1**2*oc/(8*math.pi*(a0*rm*rm/mb))
    cold = lambda x: mb*(math.hypot(.5,x*R/rm)-.5)
    total=cold(1)
    assert math.isclose(total/mb,row["edge_cold_Mb"],rel_tol=3e-13)
    outer = total-cold(.95)
    Vi,Vo = [4*math.pi*R**3/3*k for k in (.85**3-.8**3,1-.95**3)]
    ypoint = outer/(1.01*Vo*rho0)*N0*q0/(1+ALPHA*J)
    factor = (.5-ALPHA*J)/(1+ALPHA*J)*N0*.99/1.01*Vi/Vo*outer/total
    arg = M*math.sqrt(2*gap)*.99*N0*(.8**2)*(.10*R)
    dex = (math.log(factor)+arg-math.log(2))/math.log(10)
    return ypoint,dex,1e-20*math.acosh(1/factor)/arg


def wave_jets(mu,lam,I0):
    # Test the time averages on two interfering local Fourier jets, including
    # true nodes by continuity. Trial jets are not asserted to solve the PDE.
    _,yc,_,_ = closure(I0,mu,lam)
    tests=[]
    angles = 2*np.pi*(np.arange(65536)+.5)/65536
    for ratio in (.02,.6,.99,1.):
        amp = math.sqrt(3*yc)
        a = np.full_like(angles,amp,dtype=complex)
        b = amp*ratio*np.exp(1j*angles)
        z = a+b
        y = abs(z)**2
        dt = -1j*(.998*a+.973*b)
        dr = 1j*(.05*a-.1*b)
        rate = -np.imag(np.conj(z)*dt)/y
        space = -np.imag(np.conj(z)*dr)/y
        I = y.copy()
        for _ in range(6):
            q,_,e,_=closure(I,mu,lam)
            I=y*q
        q,_,e,_=closure(I,mu,lam)
        eta=2*mu*mu/math.sqrt(lam)/y
        alpha=.05*np.exp(-eta)
        s=space**2/q**2
        zz=(rate**2-space**2)/q**2
        u=zz-1
        base=np.maximum(0.,1-4*u*u)
        g,gp=base**4,-32*u*base**3
        l=s/(1+s)
        F=u*u/(1+np.hypot(1,u))
        R=F-EPS*g*l
        Rz=u/np.hypot(1,u)-EPS*gp*l
        Rs=-EPS*g/(1+s)**2
        corr=y*q*q*alpha*((1+eta+2*e)*R-2*e*(zz*Rz+s*Rs))
        calc=float(np.mean(abs(dr)**2-abs(dt)**2+q*q*y-corr)/np.mean(y))
        low=metric_gap(float(closure(I0,mu,lam)[0]),1+1/math.sqrt(lam))[0]
        charge=np.mean(y*rate*(1+alpha*Rz))
        # Check Parseval and the averaged charge using interference, even at
        # near-cancellation. Relative signs of frequency and momentum differ.
        assert math.isclose(np.mean(abs(dt+1j*z)**2),
                            amp**2*((1-.998)**2+ratio**2*(1-.973)**2),rel_tol=4e-14)
        assert calc>low and charge>.44*np.mean(y)
        # SIMD alignment can move these finite-quadrature controls by a few
        # ulps. Store ten significant digits after the full-precision checks.
        tests.append(dict(relative_amplitude=ratio,dilation_source_over_Y=float(f"{calc:.10g}"),
                          physical_charge_over_Y=float(f"{charge/np.mean(y):.10g}"),
                          smallest_Y_over_mean=float(f"{min(y)/np.mean(y):.10g}")))
    return tests


def mode(mu,lam,I0):
    q,Y,e,_=closure(I0,mu,lam)
    a=.05*math.exp(-(2*mu**2/math.sqrt(lam))/Y)
    nu=2*q*math.sqrt((1-2*a*e)*(1+e)/(1+2*a))
    h=math.sqrt((1-2*a*e)/((1+2*a)*(1+e)))
    assert q-nu<0 and q+nu>1
    # Solve the actual nonlinear flat-space time-dependent homogeneous mode at
    # fixed Noether charge. The constraint on Q is inverted at each force call.
    def material(y):
        I=y*q
        for _ in range(5):
            qq,_,ee,_=closure(I,mu,lam)
            I=y*qq
        eta=2*mu**2/(math.sqrt(lam)*y)
        aa=.05*math.exp(-eta)
        charge=I0/y
        Q=charge
        for _ in range(5):
            s=(Q/qq-1)*(Q/qq+1)
            hh=math.hypot(1.,s)
            res=Q*(1+aa*s/hh)-charge
            Q-=res/(1+aa*(s/hh+2*(1+s)/hh**3))
        s=(Q/qq-1)*(Q/qq+1)
        hh=math.hypot(1.,s)
        fac=1+aa*((1+eta+2*ee)*s/(1+hh)-2*ee*(1+s)/hh)
        return Q,qq**2*s*fac,abs(Q*(1+aa*s/hh)-charge)/charge
    amplitude=1e-4
    def rhs(t,z):
        Q,D,_=material(Y*z[0]**2)
        return [z[1],z[0]*D,Q]
    def peak(t,z):
        return z[1]
    peak.direction=-1
    sol=solve_ivp(rhs,(0,4*math.pi/nu),[1+amplitude,0.,0.],method="DOP853",
                  events=peak,dense_output=True,rtol=2e-12,atol=2e-14,max_step=.07)
    assert sol.success
    period=sol.t_events[0][1]
    freq=2*math.pi/period
    avg=sol.sol(period)[2]/period
    ts=np.arange(2048)*period/2048
    radial,_,phase=sol.sol(ts)
    env=radial*np.exp(-1j*(phase-avg*ts))
    lower=abs(np.mean(env*np.exp(-1j*freq*ts)))/amplitude
    upper=abs(np.mean(env*np.exp(1j*freq*ts)))/amplitude
    err=max(material(Y*f*f)[2] for f in radial[::40])
    assert abs(freq/nu-1)<2e-6 and abs(lower-(1+h)/2)<.0002 and abs(upper-(1-h)/2)<.0002
    assert err<1e-14
    return dict(carrier=q,nu_over_m=nu,frequency_lower=q-nu,frequency_upper=q+nu,
                low_amplitude_over_radial=(1+h)/2,high_amplitude_over_radial=(1-h)/2,
                nonlinear_frequency=freq,nonlinear_carrier=avg,finite_amplitude=amplitude,
                nonlinear_sidebands_over_amplitude=[lower,upper],charge_rel_error=err)


def taper(x):
    if x<=0:
        return 1.,0.
    if x>=1:
        return 0.,0.
    return ((1-x)**5*(1+5*x+15*x*x+35*x**3+70*x**4),-630*x**4*(1-x)**4)


def infall(mu,lam,oc,I0):
    cloud=json.loads(CLOUD.read_text())
    target=next(r for r in json.loads(TARGET.read_text()) if r["footing"]=="canonical"
                and r["log10_Mb"]==10.45)
    Rstar,Cstar=target["z0_R3_kpc"],target["exact_target_Msun"]
    total,L=cloud["cold_mass_Msun"],cloud["R0_kpc"]
    def amp(x):
        cut,dc=taper(x-6)
        g=math.exp(-x*x/4)
        return g*cut,g*(dc-x*cut/2)
    norm=quad(lambda x:x*x*amp(x)[0]**2,0,7,points=[6],epsabs=2e-14)[0]
    rc=total/(4*math.pi*L**3*norm)
    rho0=3*.1**2*oc/(8*math.pi*G)
    def densities(r):
        a,da=amp(r/L)
        rho=rc*a*a
        I=I0*rho/rho0
        q,Y,e,energy_per_charge=closure(I,mu,lam)
        # f=sqrt(I/q), and dln f / dln I = 1/[2(1+e)].
        fr=math.sqrt(I0*rc/rho0/q)*da/(L*(1+e))
        grad=rho0/I0*fr*fr/(2*M*M)
        return rho,rho*(energy_per_charge+1/5.41)+grad,grad
    def mass(r,index):
        endpoint=min(r,7*L)
        return quad(lambda x:4*math.pi*x*x*densities(x)[index],0,endpoint,
                    points=[6*L] if endpoint>6*L else None,epsabs=2e-8,epsrel=3e-12)[0]
    def fields(r):
        mc,mg=mass(r,0),mass(r,1)
        rho,eg,_=densities(r)
        v=math.sqrt(2*G*mg/r)*taper(r/L-7)[0]
        rate=4*math.pi*r*r*rho*v*GYR_KMS_KPC
        frac_g=2*G*mg/(r*C*C)
        inv_b2=1+(v/C)**2-frac_g
        assert inv_b2>0
        a,da=amp(r/L)
        q,Y,e,_=closure(I0*rho/rho0,mu,lam)
        alpha=.05*math.exp(-2*mu**2/(math.sqrt(lam)*Y))
        qr=q*e/(1+e)*(2*da/(L*a))*math.sqrt(inv_b2)
        grav_geom=G*mg/(r*r*C*C)
        relacc=-(1+alpha*EPS)*qr/q
        # Y in Mpc^-2 in the cosmology archive, converted to kpc^-2.
        accP=-alpha*EPS*(Y/1e6)*q*qr
        return dict(radius_kpc=r,charge_Msun=mc,total_gravitating_Msun=mg,
                    inward_speed_kms=v,initial_inward_charge_Msun_per_Gyr=rate,
                    charge_over_target=mc/Cstar,flux_over_target_per_Gyr=rate/Cstar,
                    B=1/math.sqrt(inv_b2),outward_wave_acceleration_over_gravity=relacc/grav_geom,
                    initial_second_derivative_of_2KP_kpc_minus3=accP)
    # Parabolic pressureless separate comparator through first focusing only.
    rq=brentq(lambda r:mass(r,0)-Cstar,0,7*L)
    tf=lambda r:2*r/(3*fields(r)["inward_speed_kms"]*GYR_KMS_KPC)
    tc=2/(3*math.sqrt(8*math.pi*G*densities(0)[1]/3)*GYR_KMS_KPC)
    hit=tf(rq)*(1-(Rstar/rq)**1.5)
    # Test the two independent constraints in an areal spherical metric,
    # including the region in which the shift tapers away outside the cloud.
    ham,mom=[],[]
    def values(r):
        mm=mass(r,1)
        U=-math.sqrt(2*G*mm/(r*C*C))*taper(r/L-7)[0]
        f=1+U*U-2*G*mm/(r*C*C)
        return f,U
    for r in [Rstar,.8*L,3*L,6.2*L,7.25*L,7.5*L,8.5*L]:
        vals=[]
        for frac in (3e-5,1.5e-5):
            dr=r*frac
            _,U=values(r)
            _,um=values(r-dr); _,up=values(r+dr)
            # Differentiate f−1 analytically scaled to avoid subtracting two
            # nearly equal values roundoff from unit metric entries.
            def fminus(x):
                mm=mass(x,1)
                return 2*G*mm/(x*C*C)*(taper(x/L-7)[0]**2-1)
            f1=(fminus(r+dr)-fminus(r-dr))/(2*dr)
            kr=-(up-um)/(2*dr); kt=-U/r
            scalar3=-2*(fminus(r)/r**2+f1/r)
            left=scalar3+4*kr*kt+2*kt*kt
            right=16*math.pi*G*densities(r)[1]/C**2
            norm_eq=G*mass(r,1)/(r**3*C**2)
            vals.append(abs(left-right)/norm_eq)
            kt1=(-up/(r+dr)+um/(r-dr))/(2*dr)
            mom.append(abs(r*kt1-(kr-kt))/max(abs(kt),math.sqrt(norm_eq)))
        ham.append(vals[-1])
    assert max(ham)<1e-5 and max(mom)<1e-6,(ham,mom)
    assert math.isclose(mass(7*L,0),total,rel_tol=5e-13)
    # Exact finite-time comparison for the same one-wave action on a flat
    # contracting torus, initialized at this central proper density and stock.
    # Local isotropy keeps the independent frame and native polarization aligned.
    box=(total/rc)**(1/3)
    fraction=(4*math.pi/3*Rstar**3*rc)/Cstar
    a_target=fraction**(1/3)
    assert 0<a_target<1 and Rstar<box*a_target/2
    qcap=1+1/math.sqrt(lam)
    emin=math.sqrt((1-ALPHA*qcap*qcap)/(1+ALPHA))
    _,_,_,ec=closure(I0*rc/rho0,mu,lam)
    def hubble(mass_density):
        return math.sqrt(8*math.pi*G*mass_density/3)*GYR_KMS_KPC
    H0=hubble(rc*(ec+1/5.41))
    Hfloor=hubble(rc*(emin+1/5.41))
    time_bounds=[(1-fraction)/(3*H0),2*(1-math.sqrt(fraction))/(3*Hfloor)]
    assert 0<time_bounds[0]<time_bounds[1]
    return dict(cold_total_Msun=total,total_baryons_Msun=total/5.41,scale_kpc=L,
                central_charge_over_cos=rc/rho0,reference_target_Msun=Cstar,
                at_reference_radius=fields(Rstar),at_cloud_scale=fields(L),
                mass_at_infinity_Msun=mass(7*L,1),gradient_mass_Msun=mass(7*L,2),
                initial_radius_enclosing_target_kpc=rq,dust_central_focus_Gyr=tc,
                dust_shell_target_arrival_Gyr=hit,
                dust_arrival_after_central_focus=hit>tc,
                full_action_homogeneous_control=dict(initial_box_kpc=box,
                    initial_aperture_charge_fraction_of_target=fraction,
                    a_at_target=a_target,physical_half_box_at_target_kpc=a_target*box/2,
                    H_initial_inverse_Gyr=-H0,E_per_charge_lower_bound=emin,
                    exact_target_arrival_Gyr_bracket=time_bounds),
                constraint_residual_max=[max(ham),max(mom)])


def run():
    fit,kr,data=[json.loads(p.read_text()) for p in (FIT,KR,TFD)]
    result={}
    for ft in ("canonical","alt"):
        mu,lam=[kr["footings"][ft]["D0"][k] for k in ("mu","lam")]
        oc=fit[ft]["best_B2"]["oc"]; i0=3*(100/C)**2*oc
        qs=1+1/math.sqrt(lam); q0=closure(i0,mu,lam)[0]
        gap,leak=metric_gap(q0,qs)
        rows=[shell(row,oc,q0,gap) for row in data["static"][ft+"_z0"]["uncapped_cells"]]
        diluted_gap,_=metric_gap(q0,qs,1.25)
        diluted=[shell(row,oc,q0,diluted_gap) for row in data["static"][ft+"_z0"]["uncapped_cells"]]
        assert len(rows)==(191 if ft=="canonical" else 196)
        assert min(r[0] for r in rows)>1000 and min(r[1] for r in rows)>100
        assert min(r[0]*.001 for r in diluted)>1.25 and min(r[1]-3 for r in diluted)>0
        result[ft]=dict(count=len(rows),mean_intensity_gap=gap,spectral_excess_to_remove_gap=leak,
                        min_outer_Y_over_cos=min(r[0] for r in rows),
                        min_log10_inner_charge_over_full_budget=min(r[1] for r in rows),
                        per_mille_min_log10_inner_over_budget=min(r[1]-3 for r in diluted),
                        largest_necessary_mass_eV=max(r[2] for r in rows),two_mode_jets=wave_jets(mu,lam,i0),
                        actual_local_sidebands=mode(mu,lam,i0))
        if ft=="canonical":
            result["infall"]=infall(mu,lam,oc,i0)
    inputs=[TFD,FIT,KR,CLOUD,TARGET,HERE.parent/"RESULT.md",HERE.parent/"AUDIT.md",
            HERE.parent/"standing_wave/RESULT.md",Path(__file__)]
    result["input_sha256"]={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in inputs}
    return result


if __name__=="__main__":
    print(json.dumps(run(),indent=2,allow_nan=False))
