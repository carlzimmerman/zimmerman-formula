"""step 2: the lane's stored passing runs (14400 sheets) read with my own words, beside mine"""
import numpy as np, re, collections, math
E='../../_external_data/heq4/'
A={'can':9.3603e-11,'alt':1.1312e-10};KP=3.0856776e19
H=['rat=%d aa=%g tg=%g tau=%g'%(q,a,g,t) for q in(20,60) for a in(.5,1) for g,t in((1.5,.3),(3,1.5),(6,2.5))]
mine={}
for s in open('heq4b_runs.txt'):
    t,f,m,l,h,o=s.strip().split('|');mine[t,f,m,l,h]=dict(re.findall(r'(\S+?)=(\S+)',o))
G=6.6743e-11*1.98892e30/KP/1e6
def lane(tag,f,m,l,i):
    z=np.load(E+f"{ {'can':'canonical','alt':'alt'}[f]}_{float(m):.0e}_{l}_{i:02d}{tag}.npz");R=float(z['Rs']);rr=z['rr'];M=float(m);ah={1e9:2,1e10:4,1e11:8}[M]/(1+2**.5)
    a0=A[f]*KP/1e6;x=G*M/(rr+ah)**2/a0;y=.5*(x+np.sqrt(x*x+4*x));L=np.log10(z['S'][:,3]/a0/y)
    r=[q for q in(R/8,R/4,R/2,R) if q>=2];v=np.array([np.interp(r,rr,q) for q in L]);return v.mean(0),(v.max(0)-v.min(0)).max()
for tag,mt in(('_RM24','M'),):
  tot=collections.Counter()
  for f in A:
    for l in('RISING','HUBBLE'):
      for m in('1e9','1e10','1e11'):
        a=b=0;dd=[];s20=[0,0]
        for i,h in enumerate(H):
            v,s=lane(tag,f,m,l,i);d=mine[mt,f,m,l,h];lm=[float(q) for q in d['lm'].split(',')][-len(v):]
            ok=abs(v).max()<=.1 and s<=.1;a+=ok;b+=d['SET']=='1';dd.append(v-np.array(lm));s20[i//6]+=ok
        dd=np.array(dd);print(f,l,m,'lane settles',a,'(supply 20: %d, 60: %d)'%tuple(s20),'mine',b,'| lane minus mine, dex, median',np.round(np.median(dd,0),3),'largest',round(abs(dd).max(),3))
