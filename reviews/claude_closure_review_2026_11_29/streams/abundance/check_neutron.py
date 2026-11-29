"""Evaluate free-neutron transfer thresholds; all energies in MeV, c=hbar=k_B=1."""
import hashlib
import json
import math
import platform
from pathlib import Path

import scipy
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from scipy.special import expit, zeta


ATOMIC_MASS = 931.49410372
NEUTRON = 939.56542194
BERYLLIUM = 9.012183065*ATOMIC_MASS
HELIUM = 4.00260325413*ATOMIC_MASS
HYDROGEN = 1.00782503223*ATOMIC_MASS
E_MIN = BERYLLIUM-2*HELIUM
ETA = 5.931e-10
ENTROPY_PER_PHOTON = (math.pi**4/(45*zeta(3)))*(43/11)
Y_BBN = ETA/ENTROPY_PER_PHOTON


def upper_available(T, factor):
    return factor*Y_BBN*(2*math.pi**2/45)*10.75*T**3


def lower_required(T):
    # Rigorous for free net neutron density, 0<T<=2 MeV; see report.
    return .499999*2*(NEUTRON*T/(2*math.pi))**1.5*math.exp(-(NEUTRON-E_MIN)/T)


def exact_required(T, upper_endpoint=16):
    # Integrate in y=p/sqrt(2mT), rationalizing (E_p-m)/T near p=0.
    def occupation(y):
        kinetic=2*y*y/(1+math.sqrt(1+2*T*y*y/NEUTRON))
        return y**2*(expit((E_MIN-NEUTRON)/T-kinetic)
                     - expit((-E_MIN-NEUTRON)/T-kinetic))
    return (2*NEUTRON*T)**1.5/math.pi**2*quad(occupation,0,upper_endpoint,
                                                  epsabs=1e-36,epsrel=5e-12)[0]


def thermal(factor):
    def ratio(T, density):
        return density(T)/upper_available(T,factor)
    conservative=brentq(lambda T:math.log(ratio(T,lower_required)),.02,.1,xtol=1.e-14)
    exact=brentq(lambda T:math.log(ratio(T,exact_required)),.02,.1,xtol=1.e-14)
    assert abs(exact_required(exact,20)/exact_required(exact)-1)<1e-11
    assert conservative>exact and ratio(2.,lower_required)>1
    return {"lower_bound_crossing_keV":1e3*conservative,"FD_crossing_keV":1e3*exact,
            "FD_min_required_over_available":{str(T):ratio(T,exact_required)
                                             for T in [.05,.06,.08,.1,.8,2.]}}


def hydrogen_countermodels():
    # Use independently defined subinterval midpoints. Same positive k, same total density.
    # In units of the first trial's x_sat, its energy lowering is minimized numerically.
    e_low=(E_MIN+HYDROGEN)/2
    e_high=(HYDROGEN+NEUTRON)/2
    b_scaled=2. #  k e_low² b_tot/(m_H-e_low)
    cases=[]
    for E in (e_low,e_high):
        # Compare E(x)-E(0) per b_tot; z=x/b_tot lies in [0,1].
        curvature=b_scaled*(HYDROGEN-e_low)*(E/e_low)**2
        gap=lambda z:(E-HYDROGEN)*z+curvature*z*z/2
        opt=minimize_scalar(gap,bounds=(0,1),method="bounded",options={"xatol":1.e-14})
        candidates=[0.,opt.x,1.]
        numeric=min(candidates,key=gap)
        analytic=min(1.,max(0.,(HYDROGEN-E)/curvature))
        assert abs(numeric-analytic)<2e-8
        cases.append({"E_MeV":E,"equilibrium_fraction_in_clock":analytic})
    return cases


def loading_and_helium():
    # Clock k and densities here use GeV units; the threshold ratio is dimensionless.
    planck=1.220890e19
    inverse_mpc=1.973269804e-16/3.0856775814913673e22
    E_GeV=E_MIN/1e3
    rows={}
    for mu in (198.25,2.512e4,8.89e6):
        k=4*math.pi/(planck*mu*inverse_mpc)**2
        number_cap=(NEUTRON/E_MIN-1)/(k*E_GeV)
        entropy_at_10keV=(2*math.pi**2/45)*2*(1.e-5)**3
        rows[str(mu)]={"k_GeV_minus4":k,"absolute_number_cap_GeV3":number_cap,
                       "max_preloading_over_BBN_at_10keV_photon_entropy_only":
                       number_cap/(Y_BBN*entropy_at_10keV)}
    # Conservatively allow an initial clock population in addition to visible BBN baryons.
    # Use maximum number at E_min and maximum late energy E=m_n independently.
    helium_fraction=.2469+.0016*(5.931-6)
    already=rows["8890000.0"]["max_preloading_over_BBN_at_10keV_photon_entropy_only"]
    density_ratio=(1-helium_fraction+already)*NEUTRON/(helium_fraction*HELIUM/4)
    return {"clock_scale_rows":rows,"standard_BBN_helium_fraction_example":helium_fraction,
            "max_late_R_including_preloaded_charge":density_ratio,
            "max_late_R_if_protected_fraction_is_only_0p20":
                (.80+already)*NEUTRON/(.20*HELIUM/4),
            "protected_fraction_to_preclude_5p41_including_max_preload":
                NEUTRON*(1+already)/(NEUTRON+5.41*HELIUM/4)}


if __name__=="__main__":
    assert E_MIN<HYDROGEN<NEUTRON and HELIUM/4<E_MIN
    out={"constants_sources":["https://pml.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii",
          "https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf",
          "https://arxiv.org/pdf/1710.11129#page=14","https://doi.org/10.1088/0004-637X/781/1/31",
          "https://doi.org/10.1103/PhysRevLett.120.191801"],
          "reference_BBN_yield":Y_BBN, "lower_energy_Be_MeV":E_MIN,
          "upper_energy_neutron_MeV":NEUTRON,"hydrogen_MeV":HYDROGEN,
          "helium_MeV_per_baryon":HELIUM/4,
          "minimum_clock_minus_helium_MeV_per_baryon":E_MIN-HELIUM/4,
          "window_fraction_of_neutron_mass":(NEUTRON-E_MIN)/NEUTRON,
          "pressure_cap_and_helium_budget": loading_and_helium(),
          "thermal_control_by_available_yield_factor":{str(f):thermal(f) for f in (1.,10.)},
          "hydrogen_countermodels_same_density_and_k":hydrogen_countermodels(),
          "required_fraction_if_R_5p41_m_b_equals_mH_for_comparison_only":
              [5.41*HYDROGEN/(E+5.41*HYDROGEN) for E in (NEUTRON,E_MIN)],
          "versions":{"python":platform.python_version(),"scipy":scipy.__version__},
          "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    print(json.dumps(out,indent=2,sort_keys=True))
