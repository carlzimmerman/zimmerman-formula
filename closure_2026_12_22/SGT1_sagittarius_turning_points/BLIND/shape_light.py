# what the three numbers do not see: richness of the arms, width and offset in latitude, thickness, all measured as on the sky
import sys; _g=sys.argv[:]; sys.argv=["x"]
from direct2 import *
from width import gfit
import data2
SKYc=None
def shape(lt,Bt,d):
    w=np.abs(Bt)<9; nL=int((w&(lt>=50)&(lt<80)&(d>=30)&(d<=70)).sum()); nT=int((w&(lt>=155)&(lt<185)&(d>=60)&(d<=130)).sum()); out=dict(nL=nL,nT=nT,ratio=nL/max(nT,1))
    for nm,lo,hi,a,b in (("L",50,80,38,62),("T",155,185,70,120)):
        k=(lt>=lo)&(lt<hi)&(d>a)&(d<b)&(np.abs(Bt)<20); f,m,s=gfit(Bt[k]) if k.sum()>30 else (np.nan,)*3; out[nm+"_B"]=float(m); out[nm+"_sB"]=float(s)
    return out
sky=shape(data2.lt,data2.B,data2.d); print("SKY",{k:round(v,2) for k,v in sky.items()}); R={"sky":sky}
def simshape(x,seed=0): lt,Bt,d=cs_.seen(x,seed); return shape(lt,Bt,d)
for f in _g[1:]:
    if f.endswith(".npz"): r=[simshape(np.load(WORK+f)['x'].astype(float))]
    else:
        J,p,v2=load(f); w0,wl=target(p); r=[]
        for sd in range(4): o,_=simulate(v2,w0,wl,p[8]*1e11,10**p[5],p[6],p[7],10000,300+sd,dtmyr=2.5); r.append(simshape(o['x'],sd))
    m={k:float(np.nanmean([q[k] for q in r])) for k in r[0]}; R[f]=m; print(f,{k:round(v,2) for k,v in m.items()},flush=True)
json.dump(R,open(WORK+"shape_light.json","w"),indent=1)
