"""Check which archived native profile lies in the rational proof box.

NumPy/SciPy are required for this provenance and independent floating control.
The continuum proof itself only needs the Python standard library.
"""
import hashlib
import importlib.util
import inspect
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from certify import PARAMETERS

HERE=Path(__file__).resolve().parent
OCC=HERE.parent/"occupancy"
spec=importlib.util.spec_from_file_location("native_occupancy",OCC/"check.py")
module=importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
rows=json.loads((OCC/"result.json").read_bytes())["cells"]
row,=[r for r in rows if (r["group"],r["seed"],r["z"],r["footing"])==("10.45",13,.3,"canonical")]
xj=module.xj
rec=xj.X.rec()
xj.install()
rec["set_z"](.3)
native=rec["F"]
mta=row["cold_inside_turnaround_msun"]/(1-native["FB"])
psi,cold,_,R,T,S,accel=module.target(rec,mta,.3,"canonical")
assert abs(R/row["R3_kpc"]-1)<1e-12
assert abs(cold(R)/row["apertures"][-1]["target_msun"]-1)<1e-10
p=inspect.getclosurevars(accel).nonlocals
rs=p["rs"]
mb=S/native["Xsh"]("canonical")
rm=math.sqrt(native["G"]*1000*mb/(native["A0MPC"]["canonical"]/1000))
C=R/rs
depth=p["G"]*(p["B"]-mb)/(p["norm"]*rs)
def ell(z):
    return math.log1p(z)/z if z else 1.
psi_R=psi(np.array([R]))[0]
psi_0=psi_R+depth*(1-ell(C))
D=4*(R/rm)**2
B=depth/psi_0
pars={"c":C,"d":D,"beta":B}
for key,val in pars.items():
    lo,hi=map(float,PARAMETERS[key])
    assert lo<val<hi

def values(x):
    l=ell(C*x)
    P=1-B*(1-l)
    v=B*(l-1/(1+C*x))/(2*P)
    a=1+D*x*x
    return P, v, (1/a-v)/((1-v)*math.sqrt(a))

X=np.linspace(1.e-8,1,101)
points=[values(x) for x in X]
expected_psi=psi(R*X)
actual_psi=np.array([r[0] for r in points])*psi_0
expected_v=np.array([-r*accel(r) for r in R*X])/(2*expected_psi)
actual_v=np.array([r[1] for r in points])
assert max(abs(actual_psi/expected_psi-1))<1.e-13
assert max(abs(actual_v-expected_v))<1.e-13
def scaled_t(x):
    return x*math.sqrt(values(x)[0]/values(1.)[0])
def integrand(theta,s):
    t=s*math.sin(theta)
    x=brentq(lambda x:scaled_t(x)-t,0,1,xtol=1.e-15)
    return values(x)[2]*math.sin(theta)
controls={str(s):quad(integrand,0,math.pi/2,args=(s,),epsabs=1.e-13,epsrel=1.e-13)[0]
          for s in (.5,.85,.95,1.)}
def current_integrand(theta):
    t=math.sin(theta)
    x=brentq(lambda x:scaled_t(x)-t,0,1,xtol=1.e-15)
    return t/math.sqrt(1+D*x*x)
speed_R=math.sqrt(2*psi_R)
incident=2*R*speed_R*(mb/rm**2)/math.pi*quad(current_integrand,0,math.pi/2,
                                               epsabs=1.e-13,epsrel=1.e-13)[0]/(module.GYR*1.e9)
files=[OCC/"check.py",OCC/"result.json",HERE/"certify.py",Path(__file__).resolve()]
out={"native_case":[row[k] for k in ("group","seed","z","footing")],"parameters":pars,
     "R3_kpc":R,"parabolic_edge_speed_kms":speed_R,"incoming_Msun_per_year":incident,"turnaround_kpc":T,"r_s_kpc":rs,"r_m_kpc":rm,
     "psi_0_kms2":psi_0,"psi_R_kms2":psi_R,
     "max_native_potential_fractional_difference":max(abs(actual_psi/expected_psi-1)),
     "max_native_v_absolute_difference":max(abs(actual_v-expected_v)),
     "quadrature_control_H_over_F0_by_s":controls,
     "sha256":{str(f.relative_to(HERE.parent)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files}}
print(json.dumps(out,indent=2))
