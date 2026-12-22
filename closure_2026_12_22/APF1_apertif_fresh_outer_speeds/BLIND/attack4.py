from runlib import *
import blind_lib as bl, sys
NM=300; which=sys.argv[1]; s=build(); R={}
tl=lambda ba: np.rad2deg(np.arccos(np.sqrt(np.clip((ba**2-.04)/.96,0,1))))
def retilt(s,i,m):
    o=S(); o.__dict__.update(s.__dict__); o.V=s.V*np.sin(np.deg2rad(s.inc))/np.sin(np.deg2rad(np.maximum(i,5))); o.inc=np.maximum(i,5.); return sub(o,m)
def with_err(d,f):
    old=dict(bl.ERR); bl.ERR.update(d)
    try: return f()
    finally: bl.ERR.update(old)
Lr=lambda r,D: 10**(0.4*(4.65-r+5*np.log10(D*1e6/10)))
RC=lambda g,r,z,D: Lr(r,D)*10**(-0.792+1.629*np.clip(g-r,0,1.1)); BE=lambda g,r,z,D: Lr(r,D)*10**(-0.306+1.097*np.clip(g-r,0,1.1)-0.15)
io=tl(s.ba); s2=build(es=[e for e in ALL if eligible(e,20,90)]); i2=tl(s2.ba)
J1=[("listed gas mass, profile raised everywhere",lambda l: run(build(normgas=True),NM,201,label=l)),
("listed gas mass, missing gas beyond the last ring",lambda l: run(build(taper="tail"),NM,202,label=l)),
("starlight tilts, chosen and used, 40-80",lambda l: run(retilt(s2,i2,(i2>=40)&(i2<=80)),NM,203,label=l)),
("gas and starlight tilts both 40-80",lambda l: run(sub(s,(io>=40)&(io<=80)),NM,204,label=l)),
("no impossible colour, ring beyond 2 disc lengths",lambda l: run(sub(s,(s.gr>0)&(s.gr<1.2)&(s.r/s.Rd>2)),NM,205,label=l)),
("tilt error 10 deg",lambda l: with_err(dict(inc=10.),lambda: run(s,NM,206,label=l)))]
J2=[("own star scale: Roediger & Courteau 2015 g-r",lambda l: run(build(mstar=RC),NM,207,label=l)),
("own star scale: Bell 2003 less 0.15",lambda l: run(build(mstar=BE),NM,208,label=l)),
("own star scale RC15 + listed gas mass everywhere",lambda l: run(build(mstar=RC,normgas=True),NM,209,label=l)),
("truth scattered about the catalogue",lambda l: run(s,NM,210,berkson=True,label=l)),
("other halo relations",lambda l: run(s,NM,211,halos=("counted","tuned","moster","behroozi",("lightgas",0.2),("lightgas",0.3)),label=l)),
("flag 1, gas and starlight tilts both 40-80",lambda l: run(sub(s,(io>=40)&(io<=80)&(s.flag==1)),NM,212,label=l)),
("own scatter 0.036 in made-up samples",lambda l: run(s,NM,213,sc=0.036,label=l))]
for n,f in dict(a=J1,b=J2)[which]: R[n]=f(n); json.dump(R,open(WORK+"res_attack_%s.json"%which,"w"),indent=1)
