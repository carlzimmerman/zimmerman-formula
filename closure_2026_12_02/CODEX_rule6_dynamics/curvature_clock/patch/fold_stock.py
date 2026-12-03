"""Necessary total-charge stocks in finite homogeneous curved FLRW balls."""
from hashlib import sha256
import json
from pathlib import Path
import math
from scipy.integrate import quad
from scipy.optimize import brentq
from patch import C_KMS,HERE,ROOT,Patch


def proper_comoving_volume(chi,kappa):
    # chi is an areal comoving coordinate inside the equator.
    y=kappa*chi**2
    if y>=1:raise ValueError("ball touches the closed slice equator")
    return 4*math.pi*chi**3*quad(lambda s:s*s/math.sqrt(1-y*s*s),0,1,epsabs=1e-14)[0]


def main():
    source=ROOT/"reviews/claude_closure_review_2026_11_29/streams/trajectories/matched_run/result.json"
    native=json.loads(source.read_text())["canonical_M10.45"]["z0"]
    data=json.loads((HERE/"result.json").read_text())["footings"]["canonical"]
    c=Patch()
    rho=c.I0*C_KMS**2/(8*math.pi*4.30091e-9)  # G in Mpc (km/s)^2 / solar mass
    run=data["gr_target_turns"]["2.0"]["perspective"]
    k=run["k_over_H02"]*c.H**2
    x=run["turn"]["patch_a"]
    reference_r=.234
    native_stock=rho*proper_comoving_volume(reference_r/x,k)
    def max_stock(z):
        kH=c.gr_k(z)
        xt=c.turning_x(kH,"perspective")
        length=c.observed(xt,kH,"perspective")["length_2pi_Mpc"]
        return rho*proper_comoving_volume(length/xt,kH*c.H**2)
    rows={}
    for key in ("compact","all"):
        target=native["q"]/native["ratio_"+key]
        re=(3*target/(4*math.pi*rho))**(1/3)
        chi=brentq(lambda s:rho*proper_comoving_volume(s,k)-target,0,2*re)
        assert abs(target/(rho*proper_comoving_volume(chi,k))-1)<1e-13
        zref=brentq(lambda z:max_stock(z)-target,6.,100.)
        kk=c.gr_k(zref);xt=c.turning_x(kk,"perspective")
        zactual=1/c.bg_a(c.turning_age(xt,kk,"perspective"),"perspective")-1
        rows[key]=dict(target_Msun=target,volume_equivalent_comoving_Mpc=re,areal_comoving_Mpc=chi,
                       required_physical_radius_at_example_turn_Mpc=x*chi,
                       stock_fraction_at_0234=native_stock/target,
                       redshift_at_joint_chemical_and_stock_limit=zactual)
    assert abs(proper_comoving_volume(1.,0)/(4*math.pi/3)-1)<2e-15
    files=[Path(__file__),HERE/"patch.py",HERE/"result.json",source]
    result=dict(rho_charge_Msun_per_comoving_Mpc3=rho,native_today_r3_kpc=native["R_kpc"],
                example_turn_z=run["turn_z"],example_patch_scale=x,assumed_R_Mpc=reference_r,
                available_Msun=native_stock,geometry_correction_over_euclidean=
                native_stock/(4*math.pi/3*rho*(reference_r/x)**3)-1,
                conditional_max_stock_at_chemical_length_Msun=max_stock(2.),targets=rows,
                sha256={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in files})
    (HERE/"fold_stock.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":main()
