"""Work bound for contracting spherical baryonic shells, including during the force ramp."""
import json
import math
import sys
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

from check import G, HERE

INPUT=HERE/'retention_run/result.json'
DUST=HERE/'run_001/result.json'


def limits(row, ref, ramp):
    w=row["wall_over_R"]; T=row["T_over_R"]; cap=row["baryon_cap_over_Q"]; b=row["initial_baryon_over_Q"]
    K=row["initial_kinetic"]; gain=row["recoil_energy_gain"]; xs=1-ramp
    H=lambda x:math.atanh(w/x)/w
    # Maximum inward kinetic energy at each radius uses the full cap from x=1.
    # With z=atanh(w/x) the wall becomes z=infinity and the turning equation
    # tolerates arbitrarily close approaches without subtraction.
    emax=K-1-cap+gain
    z=brentq(lambda t:(t-(1+cap)*math.tanh(t))/w-emax, math.atanh(w/xs),500,xtol=2e-14)
    m=w/math.tanh(z)
    assert m<=row["deepest_allowed_over_R"]+1e-11
    initial_correction=.5*b*(1-m*m)
    direct=quad(lambda s:3*b*s*s*(1/max(m,s)-1),0,1,points=[m],epsabs=1e-13)[0]
    assert abs(initial_correction-direct)<1e-12
    unit=G*ref["target_Q_Msun"]/row["R_kpc"]
    result=dict(log10_compact_Msun=row["log10_compact_Msun"],min_radius_over_R3=m)
    for Y,k in [(1.,"at_R3"),(T,"at_T")]:
        point=row[k]["initial_excess"]-(cap-b)*(1/m-1/Y)
        shell=K-(1-1/Y)+gain-H(Y)-cap*(1/m-1/Y)+initial_correction
        assert shell<=point+1e-10
        result[k]=dict(point_lower=point,shell_lower=shell,shell_missing_km2_s2=max(0.,shell)*unit,
                       missing_fraction_incoming_kinetic=max(0.,shell)/K)
    return result


def main():
    inputs=json.loads(INPUT.read_text())["results"];dust=json.loads(DUST.read_text())["footings"]
    results={}
    for foot,sets in inputs.items():
        results[foot]={}
        for key,group in sets.items():
            rows=[limits(v,s,float(key)) for v,s in zip(group["rows"],dust[foot]["cells"])]
            assert len(rows)==len(group["rows"])==len(dust[foot]["cells"])
            sums={}
            for k in ("at_R3","at_T"):
                at=[c[k] for c in rows]
                sums[k]=dict(necessarily_recrosses={kind:sum(v[kind]>1e-9 for v in at) for kind in ("point_lower","shell_lower")},
                             shell_min_max_margin=[op(v["shell_lower"] for v in at) for op in (min,max)],
                             shell_min_max_additional_loss_km2_s2=[op(v["shell_missing_km2_s2"] for v in at) for op in (min,max)],
                             shell_min_max_missing_fraction_incoming_kinetic=[op(v["missing_fraction_incoming_kinetic"] for v in at) for op in (min,max)])
            results[foot][key]=dict(summary=sums,rows=rows)
    return results


if __name__=="__main__":
    Path(sys.argv[1]).write_text(json.dumps(main(),indent=2,allow_nan=False)+"\n")
