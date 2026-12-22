from runlib import *
import sys
NM=300
base=build(); lm=np.log10(base.Ms+base.Mg); fg=base.Mg/(base.Ms+base.Mg)
q0=0.2; copt=np.sqrt(np.clip((base.ba**2-q0**2)/(1-q0**2),0,1)); iopt=np.rad2deg(np.arccos(copt)); base.iopt=iopt
V={}
V["v1 flag 1 only"]=lambda: sub(base,base.flag==1)
V["v2 one ring further in"]=lambda: build(ring=-2)
V["v3 tilt 50 to 75"]=lambda: sub(base,(base.incm>=50)&(base.incm<=75))
V["v4 gas and starlight tilts within 10 deg"]=lambda: sub(base,abs(iopt-base.incm)<=10)
V["v5 stars x0.7"]=lambda: build(fstar=0.7)
V["v6 stars x1.4"]=lambda: build(fstar=1.4)
V["v7 gas half the mass or more"]=lambda: sub(base,fg>=0.5)
V["v8 z band"]=lambda: build(band="fz")
V["v9 distances x0.93"]=lambda: build(dscale=0.93)
V["v10 masses 1e9 to 1e11"]=lambda: sub(base,(lm>=9)&(lm<=11))
V["v11 five rings or more"]=lambda: sub(base,base.nr>=5)
V["v12 ring beyond four disc lengths"]=lambda: sub(base,base.r/base.Rd>4)
if __name__=="__main__":
    R={}
    for i,(k,f) in enumerate(V.items()): R[k]=run(f(),NM,seed=100+i,label=k)
    json.dump(R,open(WORK+"res_variants.json","w"),indent=1)
