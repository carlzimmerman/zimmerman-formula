"""HFL5: form B's edge R_3, the junction's t and the reference mass for a galaxy that grows as exp(-0.9 (z - 0.5)); read-only use of RGE1's layout module. python3 -B hfl5_layout.py -> hfl5_layout.json"""
import os,sys,json; sys.dont_write_bytecode=True
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"..","..","closure_2026_11_29","RGE1_euclid_lens_rows_adopted_rule")); import rge1_layout as L
KPC=3.0856775814913673e19; ZG=[.3,.5,.7,1.,1.5,2.,2.5,3.,3.5,4.]; O={}; grow=lambda z: min(1.,np.exp(-.9*(z-.5)))
rhoc=lambda z: 3*(.0674**2*(.315*(1+z)**3+.685))/(8*np.pi*4.30091e-6)
for ft in L.FOOTS:
    for lab,mul,early in (("main",1.,0),("heavy",1.7,0),("early",1.,1)):
        R=[]
        for z in ZG:
            g=min(1.,np.exp(-.9*(z-2.))) if early else grow(z); lm=10.8+np.log10(mul*g); Y=L.layout(ft,lm,z); rM=Y["rM"]/KPC; R.append([z,lm,Y["xset"]*rM,Y["t"]])
        O[f"{ft}|{lab}"]=R; print(ft,lab,[[round(x,3) for x in r] for r in R],flush=True)
for z in (.3,.5,.7):
    Y=L.reference("canonical",10.8,z); rM=Y["rM"]/KPC; r=np.geomspace(20,600,400); M=10**10.8*(1+np.asarray(Y["C"](r/rM),float)); d=M/(4/3*np.pi*r**3)/rhoc(z); r2=np.exp(np.interp(-np.log(200),-np.log(d),np.log(r))); O[f"ref200|{z}"]=[float(r2),float(np.interp(r2,r,M))]; print("reference r200, M200 at z",z,O[f"ref200|{z}"])
json.dump(O,open(os.path.join(HERE,"hfl5_layout.json"),"w"),indent=0)
