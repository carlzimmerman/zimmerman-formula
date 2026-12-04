# GFC1 forecast (no data read): slope separation of form B REST (slope 1) from Newton (slope 0). Adopts nothing.
import os, subprocess, sys
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),"../../.."))
os.chdir(os.path.join(ROOT,"closure_2026_12_02/DRX1_dr4_reframing_search"))
print("K1 (DRX1a ceiling, must read 2.25 / 2.68):"); print(subprocess.run([sys.executable,"DRX1a_globular_gate/drx1a_gate.py"],capture_output=True,text=True).stdout.splitlines()[:2])
import numpy as np, re
D=os.getcwd()
exec(open(D+"/survey_newton_model_spread.py").read().split("for Re,rt,lab")[0])
rows=[]
for l in open(D+"/survey_gc_forecast.out"):
    m=re.match(r"(\S+ \S+?)\s+([\d.]+)\s+([\d.]+)\s+(\S+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+) \| can ([\d.]+)/([\d.]+) L0 [\d.]+; alt ([\d.]+)/([\d.]+)",l)
    if m: g=m.groups(); rows.append(dict(n=g[0],d=float(g[1]),R=float(g[2]),rhl=float(g[4]),rhm=float(g[5]),rt=float(g[6]),
        can=np.log(min(float(g[7]),float(g[8]))),alt=np.log(min(float(g[9]),float(g[10])))))
for dm in (0.05,0.10):
 for stat_far in (0.03,0.05):
  for foot in ("can","alt"):
    x=[];y=[];ev=[]
    for r in rows:
        s0=r["rhm"]/(1.305*r["rhl"]); Rin=[0.5*r["rhl"],r["rhl"]]; Rout=min(4*r["rhl"],0.3*r["rt"])
        Q=lambda s: (lambda p:(lambda v:v[2]/np.mean(v[:2]))([p(R) for R in Rin+[Rout]]))(model(gam=4,Re=r["rhl"],am_stretch=s))
        ds=dm/1.305; mass=abs(np.log(Q(s0+ds)/Q(s0-ds)))/2
        stat=0.015 if r["d"]<5 else stat_far
        ev.append(np.sqrt(stat**2+0.5*(0.025**2+0.015**2)+mass**2)); y.append(r[foot]); x.append(r[foot])
    y=np.array(y); e=np.array(ev); C=0.5*(0.025**2+0.015**2)   # common half cancels in a slope / contrast
    # linear fit of observed excess against the predicted excess: Newton slope 0, form B slope 1
    w=1/e**2; xm=(w*y).sum()/w.sum(); sl_err=1/np.sqrt((w*(y-xm)**2).sum())
    print(f"dm={dm} stat_far={stat_far} {foot}: N={len(y)} slope-1 vs 0 separation {1/sl_err:.2f} sigma; predicted excess range {y.min()*100:.1f}-{y.max()*100:.1f}%")
print("N above = clusters the survey-row regex parses (VVV-CL160 is not parsed; its predicted excess is 0.7-0.9 %).")
print("kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.")
