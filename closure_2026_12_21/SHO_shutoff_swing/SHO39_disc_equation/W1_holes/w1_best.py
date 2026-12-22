"""W1: the companion that counts best (exponent 3/4) without its three best galaxies. python3 w1_best.py"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,"..")); os.chdir(os.path.join(H,".."))
import s39_try as Y
t=Y.load("W1_geo75"); N=Y.F.names("A")
for z in Y.SAM:
    r=Y.one(z,t,nb=100); top=sorted(r["each"],key=lambda n:-r["each"][n])[:3]; q=Y.one(z,t,gal=[n for n in N if n not in top],nb=100); print(f"{z:13s} over round {r['gain']:+.1f}, over action {r['over_action']:+.1f}; without {top}: {q['gain']:+.1f}, {q['over_action']:+.1f}",flush=True)
