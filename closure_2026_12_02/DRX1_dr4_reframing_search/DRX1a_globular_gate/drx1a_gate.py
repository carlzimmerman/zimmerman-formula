#!/usr/bin/env python3
"""DRX1a GATE (information only, no data): can the globular-cluster outer/inner dispersion ratio reach 3 sigma between
form B (v3s REST reading) and Newton once the cluster's mass profile is pinned at a stated precision?
Signal: the committed survey_gc_forecast.out (form B / Newton excess, the smaller of the two L* window ends).
Mass term: Newton's Q (Plummer, isotropic) moved by +-d(rh_m/rh_l) around Baumgardt's own rh_m / rh_l.
Other terms (per cluster): statistics 1.5 %, residual anisotropy after a DR4 two-component fit 2.5 %, profile shape
1.5 %; anisotropy and shape 50 % correlated across clusters. Combined = GLS mean of the 9 clusters over its error.
d(rh_m/rh_l) = 1e-6 is the ceiling (mass profile known exactly)."""
import numpy as np, re, os, sys
exec(open(os.path.join(os.path.dirname(__file__),"../survey_newton_model_spread.py")).read().split("for Re,rt,lab")[0])   # model()
ROOT=os.path.abspath(os.path.join(os.path.dirname(__file__),"../../.."))
# signal (form B REST / Newton ratio excess, L* low end and high end) from the committed survey output
sig={}
for l in open(ROOT+"/closure_2026_12_02/DRX1_dr4_reframing_search/survey_gc_forecast.out"):
    m=re.match(r"(\S+ \S+)\s.*can ([\d.]+)/([\d.]+) L0 [\d.]+; alt ([\d.]+)/([\d.]+)",l)
    if m: sig[m.group(1).strip()]=dict(can=min(float(m.group(2)),float(m.group(3))),alt=min(float(m.group(4)),float(m.group(5))))
par={}
for l in open(ROOT+"/real_research/data/globular_clusters/baumgardt_gc_parameters.tsv"):
    if l.startswith("#") or l.startswith("Cluster"): continue
    c=l.rstrip("\n").split("\t"); par[c[0].strip()]=(float(c[11]),float(c[12]),float(c[13]))
SEL=["NGC 104","NGC 3201","NGC 4372","NGC 4833","NGC 5139","NGC 6121","NGC 6397","NGC 6656","NGC 6752"]
for dm in (1e-6,0.05,0.10):
  for foot in ("can","alt"):
    zs=[];S=[];names=[]
    for n in SEL:
        key=[k for k in sig if k.startswith(n.split()[0]+" "+n.split()[1])][0]
        rhl,rhm,rt=par[[k for k in par if k.startswith(n)][0]]
        s0=rhm/(1.305*rhl); Rin=[0.5*rhl,rhl]; Rout=min(4*rhl,0.3*rt)
        def Q(s,**kw):
            p=model(gam=4,Re=rhl,am_stretch=s,**kw); v=[p(R) for R in Rin+[Rout]]; return v[2]/np.mean(v[:2])
        ds=dm/1.305; q0=Q(s0); mass=abs(np.log(Q(s0+ds)/Q(s0-ds)))/2
        sig_i=np.log(sig[key][foot])
        names.append(n); S.append((sig_i,mass))
    stat,aniso,shape=0.015,0.025,0.015
    k=len(S); C=np.zeros((k,k)); d=np.array([s for s,_ in S])
    for i in range(k):
        for j in range(k):
            C[i,j]=0.5*(aniso**2+shape**2)+(i==j)*(0.5*(aniso**2+shape**2)+stat**2+S[i][1]**2)
    w=np.linalg.solve(C,np.ones(k)); mu=w@d/w.sum(); err=1/np.sqrt(w.sum())
    # combined separation of form B from Newton = mean predicted excess / error of the GLS mean
    per=" ".join(f"{n.split()[1]}:{s*100:.1f}%/{m*100:.1f}%" for n,(s,m) in zip(names,S))
    best=max(s/np.sqrt(stat**2+aniso**2+shape**2+m**2) for s,m in S)
    print(f"d(rh_m/rh_l)={dm} {foot}: combined {mu/err:.2f} sigma (GLS mean excess {mu*100:.2f}% +- {err*100:.2f}%); best single {best:.2f}; signal/mass-term {per}")
