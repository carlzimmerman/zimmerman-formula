"""Extra check: every configuration of every family refitted with the direct optimiser from three starts, against the grid."""
import json
from sho7_core import *
from multiprocessing import Pool
R=json.load(open(os.path.join(HERE,"fit_raw.json")))
def one(k):
    r=R[k]; gal,_=load(); P=Pack(gal,r["Yc"]); s=r["best"]; hi=dict(F1=2.0,F2=4.0,F3=6.0,F4=300.0)[r["fam"]]; o=[]
    for m,d in ((1,0),(1.15,.03),(.85,-.03)):
        P.t[:]=0; o.append(best(P,r["fam"],r["mode"],(s[0]*m,s[1]+d,max(s[2],.02)),(0.05,hi)))
    x,f=min(o,key=lambda q:q[1]); return f"{k:8s} grid {s[0]:.3f} {s[1]:.4f} ({r['m2lnL']:.1f})  direct {x[0]:.3f} {x[1]:.4f} ({f:.1f})"
if __name__=="__main__":
    with Pool(4) as p:
        for l in p.imap(one,[k for k in R if k!="ycen" and R[k]["var"]=="" and k!="profile"]): print(l)
