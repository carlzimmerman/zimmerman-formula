"""Stationary open-stream test in the TFD2 kinetic continuation. Run from any directory."""
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
import scipy
from scipy.optimize import minimize_scalar
from scipy.special import spence

ROOT = Path(__file__).resolve().parents[4]
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/"closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface"))
import xj1_lib2 as xj
from native_profile import Profile


KMS_TO_KPC_GYR = 1.0227121650537077
NODES, WEIGHTS = np.polynomial.legendre.leggauss(36)


def mean(func,a,b):
    return .5*np.dot(WEIGHTS,func((a+b)/2+(b-a)*NODES/2))


def case(p):
    R = p.R
    a = .25*R
    b0 = p.rm/2
    phi = p.phii
    scale = p.mb/p.rm
    h = lambda r: 1+(b0/r)**2             # (scale/C')²
    shell = lambda r: scale/np.sqrt(h(r))
    phia = phi(a)
    slope = (h(R)-h(a))/(-phia)            # Phi(R)=0
    line = lambda r: h(R)+slope*phi(r)
    ctrl = minimize_scalar(lambda r:-line(r)/h(r),bounds=(a,R),method="bounded",
                           options={"xatol":R*2.e-12})
    assert ctrl.success
    D = -ctrl.fun
    eps = (math.sqrt(D)-1)/(math.sqrt(D)+1)
    peak = ctrl.x
    vR = math.sqrt(-2*h(R)/slope)
    combined_rate = shell(R)*vR*KMS_TO_KPC_GYR
    spec_en = .5*vR*vR
    # phio(T) plus integral of g from T to infinity after freezing the cumulative profiles.
    baryons = p.mb+p.amp_b*(np.log1p(p.T/p.rs)-p.T/(p.T+p.rs))
    barrier_T = p.phio(p.T)
    barrier_inf = barrier_T + p.gn*((baryons+p.S)/p.T
                                       -p.CR/p.sat*np.arctanh(p.sat/p.T))
    v_infinity_squared = 2*(spec_en-barrier_inf)
    def outside_minimax(barrier):
        energy = max(spec_en,barrier)
        normalized = lambda r: np.sqrt(h(r)/(2*(energy-phi(r))))
        mid = minimize_scalar(normalized,bounds=(a,R),method="bounded",options={"xatol":R*2e-12})
        assert mid.success
        lo=min(normalized(a),normalized(R),mid.fun)
        hi=max(normalized(a),normalized(R))
        return (hi-lo)/(hi+lo)
    t_error = outside_minimax(barrier_T)
    infinity_error = outside_minimax(barrier_inf)
    assert eps-1.e-10<=t_error<=infinity_error+1.e-10
    for barrier in (barrier_T,barrier_inf):
        if barrier>=spec_en:
            radii = np.linspace(a,R,65)
            ratios = np.sqrt(h(radii)/(barrier-phi(radii)))
            assert max(ratios)<=ratios[0]*(1+1.e-12)
    radius = np.linspace(a,R,1201)
    single = (1+eps)*shell(R)*vR/np.sqrt(vR*vR-2*phi(radius))
    assert np.max(abs(single/shell(radius)-1))<=eps+1.e-10
    assert abs((1+eps)*shell(R)*vR/math.sqrt(vR*vR-2*phi(peak))/shell(peak)-1+eps)<1.e-10
    # Cumulative-only dual certificate, 4 exact apertures, no derivative data.
    A = np.array([.25,.5,.75,1.])*R
    C = p.compact(A)
    phi_means = np.array([mean(phi,x,y) for x,y in zip(A,A[1:])])
    # Independent bin means from the antiderivative of log(1+r/rs)/r: -Li_2(-r/rs).
    phi_exact=p.gn*p.amp_b*(math.log1p(R/p.rs)/R
              +np.diff(spence(1+A/p.rs))/np.diff(A))
    np.testing.assert_allclose(phi_means,phi_exact,rtol=3e-11,atol=1e-10)
    t = (phi_means[1]-phi_means[0])/(phi_means[2]-phi_means[0])
    weights = np.diff(np.r_[0., [1-t,-1.,t],0.])/(R/4)
    gap = np.dot(weights,C)
    avg=np.diff(C)/np.diff(A)
    alt_gap=avg[1]-(1-t)*avg[0]-t*avg[2]
    assert gap>0 and abs(alt_gap/gap-1)<1e-9
    epsilon_mass = gap/np.dot(abs(weights),C)
    f_nontransiting = 1-mean(lambda r:scale/np.sqrt(line(r)),a,R)/mean(shell,a,R)
    min_source_5pc = (.95*shell(a)*math.sqrt(-2*phia)
                      /math.sqrt(1-(.95*shell(a)/(1.05*shell(R)))**2)/2*KMS_TO_KPC_GYR)
    flight = (R-a)*mean(lambda r:1/np.sqrt(vR*vR-2*phi(r)),a,R)/KMS_TO_KPC_GYR
    # A full radial continuation through the native inner potential. Check the core cumulative.
    whole = lambda r: (1+eps)*shell(R)*vR*r*mean(lambda s:1/np.sqrt(vR*vR-2*phi(s)),0,r)
    endpoints = [whole(r)/p.compact(r) for r in (a,R)]
    # Positive multi-energy/multi-angular-momentum verification by three independent beams.
    test_r=np.array([a,.51*R,R])
    test_phi=phi(test_r)
    E=spec_en+barrier_inf+np.array([1.,2.,4.])*(barrier_inf-phia)
    j2=.02*a*a*(E-barrier_inf)*np.array([0.,.4,1.])
    v2=2*(E[:,None]-test_phi)-j2[:,None]/test_r**2
    trial_y=np.array([.14,.37,.49])@(1/np.sqrt(v2))
    t=(test_phi[1]-test_phi[0])/(test_phi[2]-test_phi[0])
    assert trial_y[1]**-2 >= (1-t)*trial_y[0]**-2+t*trial_y[2]**-2
    # If launched at infinity, the relative shell profile of each beam to the parabolic
    # radial reference cannot increase in Phi; this is the boundary-energy proof.
    derivative_ratio=np.sqrt(2*(barrier_inf-test_phi)/v2)
    assert np.all(np.diff(derivative_ratio,axis=1)<0)
    # A general geometry/control: exact gamma=0 mono in a potential with constant r³g.
    control_phi = -3./radius**2
    control_v = np.sqrt(2*(3/b0**2-control_phi))
    assert np.ptp(control_v*shell(radius))/(control_v*shell(radius))[0]<1e-12
    return dict(compact_baryon_log10_Msun=math.log10(p.mb),R3_kpc=R,T_kpc=p.T,
                rm_kpc=p.rm,rs_kpc=p.rs,stock_msun=p.S,
                relative_shell_minimax=eps,peak_radius_over_R=peak/R,
                minimax_with_source_at_T=t_error,minimax_with_source_at_infinity=infinity_error,
                certified_four_aperture_relative_error=epsilon_mass,
                min_other_mass_fraction_of_annulus_for_exact_endpoints=float(f_nontransiting),
                max_local_min_other_fraction=1-1/math.sqrt(D),
                mono_v_R_kms=vR,mono_v_T_kms=math.sqrt(2*(spec_en-barrier_T)) if spec_en>barrier_T else None,
                mono_v_infinity_kms=math.sqrt(v_infinity_squared) if v_infinity_squared>0 else None,
                endpoint_radial_inflow_floor_msun_per_year=.5*combined_rate/1.e9,
                best_mono_inflow_msun_per_year=.5*(1+eps)*combined_rate/1.e9,
                endpoint_radial_floor_turnaround_stocks_per_Gyr=.5*combined_rate/p.S,
                five_percent_endpoint_radial_floor_stocks_per_Gyr=min_source_5pc/p.S,
                best_mono_annulus_single_pass_Gyr=flight,
                best_mono_through_origin_C_over_target_at_quarter_and_R=endpoints,
                one_sided_edge_minimax=abs(p.hi(R)-p.ho(R))/(p.hi(R)+p.ho(R)))


def run():
    read_inputs = set()
    def record_open(event,args):
        if event!="open" or not isinstance(args[0],str):
            return
        path=Path(args[0])
        if path.is_absolute() and path.is_relative_to(ROOT) and path.suffix in {".py",".npz",".json",".npy",".csv",".txt",".dat"}:
            read_inputs.add(path)
    sys.addaudithook(record_open)
    rec = xj.X.rec()
    xj.install()
    data = []
    archive=json.loads((HERE/"reference.json").read_text())["rows"]
    for z in (0.,2.2):
        rec["set_z"](z)
        for foot in xj.FOOTS:
            limit = xj.X.vstar(foot,z)
            model=xj.exact_fn(foot,z,limit,xj.COL_K[3])
            cells=[case(Profile(rec,z,foot,h,model)) for h in rec["L"]["HB"]
                   if rec["F"]["v_vir"](h)<=limit and rec["regime"](h,foot)=="galaxy"]
            ref=next(row for row in archive if row["z"]==z and row["footing"]==foot)
            assert len(cells)==ref["cells"]
            for ex in ref["examples"]:
                closest=min(cells,key=lambda c:abs(c["compact_baryon_log10_Msun"]-ex["logMb"]))
                assert abs(closest["R3_kpc"]/ex["R3_kpc"]-1)<1e-11
            summary={}
            for key in ("relative_shell_minimax","certified_four_aperture_relative_error",
                        "min_other_mass_fraction_of_annulus_for_exact_endpoints",
                        "minimax_with_source_at_T","minimax_with_source_at_infinity",
                        "mono_v_R_kms","endpoint_radial_floor_turnaround_stocks_per_Gyr",
                        "five_percent_endpoint_radial_floor_stocks_per_Gyr","one_sided_edge_minimax"):
                summary[key+"_min_median_max"] = np.quantile([c[key] for c in cells],[0,.5,1]).tolist()
            summary["from_infinity_fits"]=sum(c["mono_v_infinity_kms"] is not None for c in cells)
            summary["from_T_fits"]=sum(c["mono_v_T_kms"] is not None for c in cells)
            data.append(dict(z=z,footing=foot,cells=len(cells),summary=summary,
                             example_near_1e10=min(cells,key=lambda c:abs(c["compact_baryon_log10_Msun"]-10)),
                             rows=cells))
    files=[Path(__file__).resolve(),HERE/"native_profile.py",HERE/"reference.json",
           ROOT/"closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lib2.py",
           ROOT/"closure_2026_11_14/FWN1R_blind_split_f_ceiling/fwn1r_lib.py"]
    return dict(versions={"numpy":np.__version__,"scipy":scipy.__version__},
                sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in sorted(set(files)|read_inputs) if p.is_file()},
                cells=data)


if __name__=="__main__":
    print(json.dumps(run(),allow_nan=False,indent=1))
