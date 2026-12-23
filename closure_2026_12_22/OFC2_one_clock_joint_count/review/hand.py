"""review: D, E, A of OFC1/OFC2 at n = 1 for a few clusters, own code (no lane program imported)"""
import numpy as np, json, sys
from astropy.io import fits
from scipy.interpolate import PchipInterpolator as PC
R=__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "../../../real_research/data/xcop/")
J=json.load(open(R+"xcop_r500_ettori2019.json")); G=4.30091e-6
for f,a0 in (("canonical",9.3603e-11),("alt",1.1312e-10)):
  a0=a0*3.0857e19/1e6
  for n in ("A2029","A1795","RXC1825","A1644"):
    h=fits.open(R+n+"/"+n+"_hydro_mass.fits")[1].data; r=np.array(h['RADIUS'],float); m=np.array(h['M_FORW'],float); R5=J[n]['R500']*1e3
    g=fits.open(R+n+"/"+n+"_fgas_profile.fits")[1].data; rg=np.array(g['RADIUS'],float)*R5; mg=np.array(g['MGAS'],float)
    x=np.geomspace(1,1.2*R5,4000); lM=PC(np.log(r),np.log(m),extrapolate=False)
    M=np.exp(np.interp(np.log(x),np.log(r),np.log(m))); M=np.where((x>r[0])&(x<r[-1]),np.exp(np.nan_to_num(lM(np.log(np.clip(x,r[0],r[-1]))))),M)
    gg=G*M/x**2; g30=np.interp(30,x,gg); gg=np.where(x<30,g30,gg)
    gas=np.exp(np.interp(np.log(x),np.log(rg),np.log(mg)))
    def st(k):
        t=fits.open(R+k+"/"+k+"_mstar.fits")[2].data; q=np.array(t['MSTAR'],float)>0; return np.exp(np.interp(np.log(x),np.log(np.array(t['RADIUS'],float)[q]),np.log(np.array(t['MSTAR'],float)[q])))
    S7={k:st(k) for k in ['A1795','A2029','A2142','A2319','A644','A85','ZW1215']}; own=n in S7
    for lab,s in (("own" if own else "largest of 7",S7[n] if own else np.max(list(S7.values()),0)),)+((("median of 7",np.median(list(S7.values()),0)),) if not own else ()):
      Mc=x**2*gg**2/(a0+gg)/G-gas-s; P=np.concatenate([[0],np.cumsum(.5*(gg[1:]+gg[:-1])*np.diff(x))])+gg[0]*x[0]
      at=lambda y,q: np.interp(q,x,y)
      def I(q,Re): k=x<=q; return np.trapz((at(P,Re)-P[k])*x[k]**2,x[k])
      out=[]
      for Re in (300,350,400,450,500,550,600,700,900):
        D=np.log(at(Mc,100)/I(100,Re)*I(Re,Re)/at(Mc,Re)); E=np.log(at(Mc,R5)/at(Mc,Re)) if Re<R5 else 0; mu=1e3*np.sqrt(G*at(Mc,Re)/I(Re,Re)); out.append(f"{Re}: mu {mu:.2f} D {D:.2f} E {E:.2f}")
      print(f,n,lab,f"at 100 kpc (1e12): total {at(M,100)/1e12:.1f} gas {at(gas,100)/1e12:.2f} stars {at(s,100)/1e12:.2f} cold {at(Mc,100)/1e12:.2f}; Mc R500 {at(Mc,R5)/1e14:.2f}e14, max {Mc.max()/1e14:.2f}e14 at {x[Mc.argmax()]:.0f}"); print("   "+"; ".join(out))
