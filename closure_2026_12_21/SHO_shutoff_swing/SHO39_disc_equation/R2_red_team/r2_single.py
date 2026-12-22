"""R2 question 1a: noise-free gain of the rule for each ordinary effect alone (truth round relation), published size, sets A B X"""
import r2_core as Q,json,os
from multiprocessing import get_context
CS={"none":((),None)}
CS.update({k:((e,),None) for k,e in list(Q.ONE.items())+list(Q.LOW.items())}); CS["half the beam left in"]=((),1.)
def job(a):
    s,k=a; e,b=CS[k]
    try: r=Q.test(s,Q.speeds(s,"round",None,e,beam=Q.halfbeam(b) if b else None)); return a,(r["rule"][0],r["action"][0])
    except Exception as x: return a,repr(x)
if __name__=="__main__":
    J=[(s,k) for k in CS for s in "ABX"]
    print("real",[(s,round(Q.test(s)["rule"][0],1)) for s in "ABX"],flush=True)
    with get_context("fork").Pool(3) as p: d=dict(p.imap_unordered(job,J))
    print("noise-free, truth round relation: gain of the rule over the round relation, A B X; in brackets change from 'none' for the rule; for the action")
    for k in CS: print(f"{k:42s}"+" ".join(f"{d[s,k][0]:+7.1f} ({d[s,k][0]-d[s,'none'][0]:+5.1f}; {d[s,k][1]-d[s,'none'][1]:+5.1f})" if not isinstance(d[s,k],str) else d[s,k] for s in "ABX"))
