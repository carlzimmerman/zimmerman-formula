"""Side version 'start 1.3 times farther out': rest in/out at 1.3 x the main start, sideways speed tuned to pass at the main run's closest distance. The pair then arrives faster than measured (told in the table). python3 -B rp_far.py <can|alt>"""
from rp_S import *
np.seterr(all="ignore"); ft=sys.argv[1]; z=json.load(open(f"{P}/start_{ft}_main.json")); D_=1.3*z["D"]; b=setup(ft,{},D_); v=[z["vt"]/1.3*1.0,z["vt"]/1.3*1.06]; Y=[]; want=47.5
for k in range(6):
    i,H,_=simulate(*b[:4],D_,v[k],n=(60000,15000),th=.85); Y.append(i["peri"]); print(k,v[k],i["peri"],i.get("vr"),i.get("vt"),flush=True)
    if abs(Y[-1]-want)<.5: break
    if k>=1: v.append(v[k]+np.clip((want-Y[k])*(v[k]-v[k-1])/(Y[k]-Y[k-1]),-8,8))
json.dump(dict(D=D_,vt=v[k],rt=b[4]),open(f"{P}/start_{ft}_far13.json","w"))
