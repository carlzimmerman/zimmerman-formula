"""Why were the planted skies' error bars too small? The likelihood along turbulence and curve rise, coarse nodes against fine ones, on one planted B sample. No real D."""
import warnings; warnings.filterwarnings("ignore")
import glob, json, numpy as np, hbm1_lib as L
R=[json.load(open(f)) for f in sorted(glob.glob(L.REPO+"/_external_data/hbm1/plant_*.json"))]
for r in R: print(r['k'],'sig true %.2f mid %.2f [%.2f %.2f]'%(r['truth']['sig'],r['joint']['sig'][2],r['joint']['sig'][1],r['joint']['sig'][3]),' rt true %.2f mid %.2f [%.2f %.2f]'%(r['truth']['rt'],r['joint']['rt'][2],r['joint']['rt'][1],r['joint']['rt'][3]))
