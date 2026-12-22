"""Blind repeat, part A: natural frequencies from the nonlinear field of a slightly bent disc (small bend at every radius)."""
from blind_partA import *
src=open(os.path.join(here,"blind_partA_checks.py")).read(); h=.1; PI=np.pi
exec(src[src.index("class Full:"):src.index("for q in (0.3,7.5):")])
q=.3; l=fem.disc_case(q,h,90,80); Rb,nk=8,16; S,M,P,one=system(l,Rb,nk); a=analyse(S,M,P,one,Rb,nk); F=Full(q,90,72)
for i in (0,2,4):
    cc=a['V'][:,i]; zz=lambda R:np.tensordot(cc,basis(R,Rb,nk),(0,0))
    for size in (.05,.01):
        amp=size/np.abs(zz(np.linspace(0,Rb,400))).max(); F.run(lambda R:amp*zz(R)); up=F.loads(Rb,nk)[0]; F.run(lambda R:-amp*zz(R)); dn=F.loads(Rb,nk)[0]
        f=(up-dn)/2/amp; print("mode",i+1,"om2 linear %.5f"%a['w'][i],"largest bend",size,"om2 from the nonlinear force %.5f"%(-(cc@f)),"angle cos %.6f"%(f@(-S@cc)/np.linalg.norm(f)/np.linalg.norm(S@cc)),flush=True)
