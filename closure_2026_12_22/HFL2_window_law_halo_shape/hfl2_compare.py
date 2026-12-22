"""HFL2, after the fact, decides nothing: all laws beside each other on the three red mass columns. One common factor for each law stands for what is least known (above all how flat the faint outer light is). python3 hfl2_compare.py"""
import json,os,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); A=json.load(open(os.path.join(H,"../HFL1_halo_flattening/hfl1_predict.json"))); B=json.load(open(os.path.join(H,"hfl2_predict.json"))); C=["column 0 (log M* 10-10.5)","column 1 (log M* 10.5-11)","column 2 (log M* 11-11.5)"]
for foot in ("canonical","alt"):
    print(foot,"| law: prediction in the three columns | chi^2 as it stands (3 columns) | common factor wanted, chi^2 with it (2 left) | factor range the brackets allow, all red")
    for n,D in [("FLAT-A",A),("ROUND",A)]+[(k,B) for k in ("P","T(5.55)","T(178)","S-gauss","S-poisson")]:
        q=[D[f"{foot}|red|{c}|{n}"] for c in C]; o,e,p=(np.array([x[k] for x in q]) for k in ("obs","err","pred")); k=(o*p/e**2).sum()/(p**2/e**2).sum(); s=(p**2/e**2).sum()**-.5; a=D[f"{foot}|red|all|{n}"]
        print(f"  {n:9s} {p[0]:.3f} {p[1]:.3f} {p[2]:.3f} | {(((o-p)/e)**2).sum():5.1f} | {k:5.2f} +- {s:.2f}, {(((o-k*p)/e)**2).sum():4.1f} | {a['lo']/a['pred']:.2f} to {a['hi']/a['pred']:.2f}")
# is the Gaussian window BLW5's "heat window"? Same weight; its variable is u' = (4 pi/3) sqrt(10)/((2 pi)^1.5 sqrt 2) u. Values of H as printed in ../BLW_window_law/BLW5_relativity/blw5.out
import hfl2_soft as S
k=4*np.pi/3*np.sqrt(10)/((2*np.pi)**1.5*np.sqrt(2)); u=np.array([1e-4,1e-2,1,9,56.25,500.]); HK=np.array([89.281792,9.389972,1.503849,1.073486,1.013829,1.001804])
print("Gaussian window against BLW5's heat window, (H - 1) over theirs at u' =",u,":",np.array2string(S.Hm1("gauss",u/k)/(HK-1),precision=5))
