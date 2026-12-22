"""After the fact, decides nothing. HFL3's all-red numbers if the outer light is flatter than F.json says (shape/NOTE.md: if the whole inner deficit of the added-up images were lost alignment, F would be near 0.7, 0.7, 0.9),
and if F is turned from 1 - b/a into the estimator's (1 - q)/(1 + q). python3 -B hfl3_turn.py"""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.argv=["x",os.path.join(HERE,"cache/tables3.npz"),os.path.join(HERE,"F.json"),"/dev/null"]
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): import hfl3_predict as P3
import json; J=json.load(open(P3.FJ)); K=("10.0-10.5","10.5-11.0","11.0-11.5"); F0=[J[k]["F"] for k in K]
e_in={"10.0-10.5":.40,"10.5-11.0":.37,"11.0-11.5":.29}                 # mean inner 1 - b/a, between the SDSS and the survey value of NOTE.md
conv=lambda f,e: (lambda o,i: (o/(2-o))/(i/(2-i)))(f*e,e)             # 1 - q = e  ->  (1 - q)/(1 + q) = e/(2 - e)
C=[conv(J[k]["F"],e_in[k]) for k in K]
for name,ff in (("F as set",F0),("F as (1-q)/(1+q)",C),("turning errors explain all of it: 0.7, 0.7, 0.9",[.7,.7,.9])):
    for foot in ("canonical","alt"):
        o,_=P3.run(foot,[(f,f,f) for f in ff]); print(f"{name:50s} F "+" ".join("%.2f"%f for f in ff)+f"  {foot:9s} "+" | ".join(f"{n} "+" ".join(f"{o[lab,n]['f']:.3f} ({(o[lab,n]['obs']-o[lab,n]['f'])/o[lab,n]['err']:+.1f})" for lab in ("log M* 10-10.5","log M* 10.5-11","log M* 11-11.5","all red")) for n in ("FLAT-A","P","S-gauss","S-poisson")))
