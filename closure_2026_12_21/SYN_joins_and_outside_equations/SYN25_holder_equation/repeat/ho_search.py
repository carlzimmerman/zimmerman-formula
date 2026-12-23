"""SYN24 repeat's search, for SYN25. python3 -B ho_search.py ft alpha tag(or key=value settings) D vt [full runs wanted] [big = no small runs]
Small quick runs first (step 2 Myr); straight lines in (energy of the pair, sideways speed) against (D, vt) through them, held gently to rough slopes known beforehand (spin and energy kept); then the wanted number of full runs, each with another seed, always from the best start so far. Single runs scatter by up to 10 km/s, so the table reads the drift at the best start from straight lines through all full runs."""
import sys,subprocess,json,os
import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); ft,tau,read=sys.argv[1:4]; EX=read.split(",") if "=" in read else []; read=read.replace("=","").replace(",","_"); D,vt=map(float,sys.argv[4:6]); TV=np.array([68.2,312.7]); name=f"{ft}_a{tau}_{read}"
SM="nh0=40000 nf0=50000 nh1=25000 nf1=25000 ns=10000 h=2 L=4".split(); BIG="nh0=150000 nf0=200000 nh1=80000 nf1=70000 ns=50000 h=1 L=6".split(); nseed=int(sys.argv[6]) if len(sys.argv)>6 else 5
EV=lambda y:np.array([(y[0]**2+y[1]**2)/600,y[1]]); TE=EV(TV);  P=[];Y=[];W=[]
def run(D,vt,size,seed,out,w):
    subprocess.run([sys.executable,"-B",H+"/ho_run.py",f"name={name}",f"ft={ft}",f"alpha={tau}",f"D={D:.3f}",f"vt={vt:.3f}",f"seed={seed}",f"out={out}"] +EX+size,check=True,stdout=subprocess.DEVNULL)
    o=[json.loads(l) for l in open(f"{H}/parts/{out}.jsonl") if f'"name": "{name}"' in l][-1]
    print(name,out,f"D {D:.1f} vt {vt:.1f} -> d {o['d']:.1f} dmin {o['dmin']:.1f} vr {o['vr']:.1f} vt {o['vt']:.1f} (mom {o['vr_mom']:.1f} {o['vt_mom']:.1f}) t {o['t']:.0f} main {o['main']} plain {o['plain']} los {o['los']} mom {o['mom_err']:.1f} com {o['com_err']:.1f} left {o['clouds_left_50']:.2f} {o['sec']}s",flush=True)
    e=EV([o["vr"],o["vt"]])
    if o["d"]>49.6: e[1]*=o["d"]/49.08; e[0]+=(o["d"]-49.08)*2.1   # never came closer than today's distance: carry it there roughly (spin kept)
    P.append([D,vt]); Y.append(e); W.append(w if o["d"]<49.6 else w/3); return o
def best():
    """straight lines with slopes held to J0 (strongly: single runs scatter by some km/s)"""
    J0=np.array([[.52*(230/P[-1][0])**2,.83],[267/P[-1][0],395/P[-1][1]]]); A=np.array(P); B=np.array(Y); c=A[-1]; e=np.hypot(*((B-TE)/[1,1]).T); w=np.array(W)/(6+e)*(1. if W[-1]<2 else np.array(W)>2); M=np.c_[np.ones(len(A)),A-c]*w[:,None]; R=np.array([[0,15,0],[0,0,3]])*.5
    x=np.linalg.lstsq(np.r_[M,R],np.r_[(B-J0.dot((A-c).T).T)*w[:,None],np.zeros((2,2))],rcond=None)[0]; J=J0+x[1:].T; s=np.linalg.solve(J,TE-x[0]); return c+s*min(1,35/max(abs(s[0]),1e-9),12/max(abs(s[1]),1e-9)),J
x=np.array([D,vt])
hitf=lambda o:abs(o["vr"]-68.2)<4 and abs(o["vt"]-312.7)<4
n=0; old=[json.loads(l) for l in open(H+"/parts/runs.jsonl")] if os.path.exists(H+"/parts/runs.jsonl") else []; old=[o for o in old if o["name"]==name and o.get("start_vt",0)>0 and o["d"]<49.6]
if len(sys.argv)>7:                                      # go on from the full runs already made
    for o in old: P.append([float(o["D"]),o["start_vt"]]); Y.append(EV([o["vr"],o["vt"]])); W.append(3.); n+=hitf(o)
    if P: x,_=best()
for k in range(5 if len(sys.argv)<8 else 0):
    o=run(x[0],x[1],SM,10+k,"search",1.); ok=abs(o["vr"]-68.2)<8 and abs(o["vt"]-312.7)<6; x,J=best()
    if ok: break
if len(sys.argv)<8: print("slopes",J.round(2).tolist(),flush=True)
for i in range(len(old) if len(sys.argv)>7 else 0,nseed):
    run(x[0],x[1],BIG,1+i+len(old),"runs",3.); x,J=best()
print(name,"done; best start D %.1f vt %.1f"%tuple(x),flush=True)
