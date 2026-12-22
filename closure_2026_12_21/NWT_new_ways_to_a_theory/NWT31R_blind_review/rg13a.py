#!/usr/bin/env python3
"""NWT31R row G13a: ZN4's G-OUT-M3 through HSX3's loader (read only), with this review's own injected mass function. |Z| <= 2 in both h cells at f* 0.034.
    nice -n 10 python3 -B rg13a.py ARM ...   ARM = <max|bc|law>_<C20|no>_<cf>[_outN] (edge at N R200, else 1)   -> cache/g13a_ARM.json (one arm at a time)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS"): os.environ[_v]="1"
sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); H3=os.path.join(HERE,"..","..","HSX_healthy_screen_model_a","HSX3_own_cold_field","hsx3_g13a.py")
h3=open(H3).read(); exec(compile(h3[h3.index("import json, math, os, sys, time"):h3.index("INJ = r'''")],H3,"exec"),globals())
INJ=r'''    _a0=_LFX1["a0"][foot]; _r=np.asarray(RM,float); _B=np.maximum(np.asarray(pp["Mb"],float),0.0); _c=_LFX1["cf"]*c
    _D=0.8444444*M200*_lfx1_m(np.minimum(_r,R200*_LFX1["out"])*_c/R200)/_lfx1_m(_c)
    if _LFX1["con"]: _D=np.where(_D>0,_D*(0.45+0.38*(_B/np.maximum(_D/5.41,1e-300)+1.16)**0.53),0.0)
    _L=0.5*_B+np.sqrt(0.25*_B*_B+_a0*_r**2*_B/GE); _M={"max":np.maximum(_L,_B+_D),"bc":_B+_D,"law":_L}[md]; cold=np.maximum.accumulate(np.maximum(_M-_B,0.0))
'''
def xfile(cfg):
    d=NS["DEF"]%dict(cfg=cfg); assert d.count(ANCHOR)==1,"anchor"; d=d.replace(ANCHOR,INJ); return NS["GAS5"]+f"sub({NS['GC']!r}, {d!r} + {NS['GC']!r})\nsub({NS['OLD_CALL']!r}, {NS['NEW_CALL']!r})\n"
exec(compile(h3[h3.index("def cellsf(R, foot):"):h3.index("def job(name, fs")],H3,"exec"),globals()); FG=NS["FG"]
for nm in sys.argv[1:]:
    a,c,cf,*o=nm.split("_"); f=os.path.join(HERE,"cache","g13a_"+nm+".json")
    if os.path.exists(f): continue
    t=time.time(); cfg=dict(mode=a,conc="D",hse=1.0,rt="2R200",mult=1.0,fgas=[FG["intercept"],FG["slope"]],a0=A0,con=c=="C20",cf=float(cf),out=float(o[0][3:]) if o else 1.0)
    R=NS["run"]("0.034","fs",xfile(cfg),NS["SH"]); O={ft:{h:cellsf(R,ft)[h]["G-OUT-M3"]["Z"] for h in HH} for ft in FEET2}; json.dump(O,open(f,"w"),default=float); print(nm,{k:{h:round(z,3) for h,z in v.items()} for k,v in O.items()},f"{time.time()-t:.0f} s",flush=True)
