"""By hand, before the lines of LINE_WEIGH.md: what a switch that weighs ALL matter (step 10^12.5 to 10^13.28 Msun) reads in the kick's stored lone galaxies, and how hard it would push there; then in measured ellipticals and hearts of clusters, read from the measured pull. python3 -W ignore by_hand.py > by_hand.out"""
import math, pathlib, sys
H = pathlib.Path(__file__).resolve().parent; sys.path[:0] = [str(H.parent / 'zones' / 'travel'), str(H.parent / 'clusters')]; sys.argv = ['x', 'no']
import numpy as np, travel_one as T
G,KMS=T.G,T.O.KMS; S = H.parents[5] / '_external_data' / 'one_pull_settled_kick' / 'runs_wide300.npz'
D=np.load(S); LO,HI=12.5,13.28
for f in ('canonical', 'alt'):
    a0=T.A0[f]
    for lm in (9.,10.,10.5,11.,11.25,11.5,11.75,12.):
        for z in ('02','0'):
            k=f'{f} 5.41 {lm:.3f} {z}'
            if k not in D: continue
            rr,gb,gc,X,q,re=D[k].T; ok=rr>3; rr,gb,gc,X,q=rr[ok],gb[ok],gc[ok],X[ok],q[ok]
            r=np.geomspace(5,2000,1200); m=np.exp(np.interp(np.log(r),np.log(rr),np.log(np.maximum.accumulate((gb+gc)*rr**2/G)))); B=T.Body(r,m); g,s=B.gs(r); lM=3*np.log(g)-2*np.log(s)-np.log(G)
            h,dh=T.step(lM,LO,HI); Q=np.interp(r,rr,q); A=np.interp(r,rr,gb+gc+X); c=np.interp(r,rr,gc)
            e1=T.cost(h,A,A*c,a0,'')[1]; u=e1*dh*Q; k_=-3*u/g+2*u/(r*s)+2/3*np.gradient(u/s,r); psi=np.concatenate([[0],np.cumsum((k_[1:]+k_[:-1])/2*np.diff(r))]); w=(r>10)&(r<re[0]);
            v=lambda x: np.sign(x)*np.sqrt(2*abs(x))*KMS
            vol=np.gradient(r**3); off=100*(vol*(h<.5)*w).sum()/(vol*w).sum()
            print(f'{f} 10^{lm:g} z={z}: zone {re[0]:.0f}; reads (log) at .1 .3 .5 .7 .8 .9 .95 of it: '+' '.join('%.1f'%np.interp(x*re[0],r,lM/np.log(10)) for x in (.1,.3,.5,.7,.8,.9,.95))+f'; off in {off:.0f} per cent of the zone, from {r[w&(h<.5)].min() if (w&(h<.5)).any() else 0:.0f} kpc; psi least/greatest as speed {v(psi[w].min()):.0f} {v(psi[w].max()):.0f} km/s; extra pull over the pull, extremes {(k_/A)[w].min():.1f} {(k_/A)[w].max():.1f}; own spin {np.sqrt(np.interp(30.,r,A)*30)*KMS:.0f}')
import clusters as K
from clusters import *
from astropy.io import fits
st=lambda x: (lambda y: 1-y*y*(3-2*y))(np.clip((x-12.5)/.78,0,1))
a=A0['canonical']; TOP=1.3*.1*(.674*.1022712)**2*3.06601e5**2/4
R=[l.rstrip('\n').split('\t') for l in open(DAT/'humphrey2006_ellipticals.tsv') if not l.startswith('#')]; h,R=R[0],R[1:]
END=dict(NGC720=98.5,NGC1407=95.1,NGC4125=44.,NGC4261=191.,NGC4472=60.6,NGC4649=23.3,NGC6482=84.9)
for w in R:
    d=dict(zip(h,w)); n=d['name']; Re,c,Rv=float(d['Re_kpc']),float(d['c']),float(d['Rvir_kpc']); L=float(d['LK_1e11'])*1e11; Ms=L*float(d['ups_fit']); Mv=float(d['Mvir_1e12'])*1e12; k=lambda y: np.log(1+y)-y/(1+y)
    hs=lambda r,M: M*r**2/(r+Re/1.8153)**2; r=np.array([2*Re,4*Re,8*Re,END[n]]); T=lambda r: hs(r,Ms)+(Mv-Ms)*k(c*r/Rv)/k(c); sl=lambda r: np.log(T(r*1.02)/T(r/1.02))/np.log(1.02**2); lM=np.log10(T(r)/(1-sl(r)/3)**2)
    for u in ('ups_krou',):
        mb=hs(r,L*float(d[u])); D=np.log10(G*T(r)/r**2/law(G*mb/r**2,a)); g=G*T(r)/r**2; W=law(G*mb/r**2,a)*(g-G*mb/r**2)/TOP
        print(f'{n:8s} log stars (Kroupa) {np.log10(L*float(d[u])):.2f}; r '+' '.join(f'{x:.0f}' for x in r)+' kpc: reads '+' '.join(f'{x:.2f}' for x in lM)+'; share on '+' '.join(f'{x:.2f}' for x in st(lM))+'; measured over the law, dex '+' '.join(f'{x:+.2f}' for x in D)+'; strain over limit '+' '.join(f'{x:.1f}' for x in W))
rows={}
for l in open(DAT/'clash_rar_tian2020_fig2.tsv'):
    w=[x.strip() for x in l.rstrip('\n').split('\t')]
    if not l.startswith('#') and len(w)>=7 and w[0].isdigit(): rows.setdefault(w[1],[]).append([float(x) for x in w[2:7]])
o=[]
for n,q in rows.items():
    q=np.array(sorted(q)); r=q[:2,0]; m=10**q[:2,2]/ACC*r*r/G; s=np.log(m[1]/m[0])/np.log(r[1]/r[0]); o.append([r[0],np.log10(m[0]),s,np.log10(m[0]/(1-min(s,2.9)/3)**2)])
o=np.array(o); print('CLASH hearts: r',np.round(o[:,0]),'\n log pull-mass',np.round(o[:,1],2),'\n slope to next point',np.round(o[:,2],2),'\n reads',np.round(o[:,3],2),'\n share on',np.round(st(o[:,3]),2))
T=gas()
for n,t in T.items():
    p=DAT/'xcop'/n; hh=fits.open(p/f'{n}_hydro_mass.fits')[1].data; rr,M=np.array(hh['RADIUS'],float),np.array(hh['M_FORW'],float); x=np.array([20.,30,50,80,120]); x=x[x>rr[0]]; m=li(x,rr,M); s=np.log(li(x*1.15,rr,M)/li(x/1.15,rr,M))/np.log(1.15**2); lM=np.log10(m/(1-np.minimum(s,2.9)/3)**2); print(n,'first',round(rr[0]),'r',x,'reads',np.round(lM,2),'on',np.round(st(lM),2))
