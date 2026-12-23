"""ETM1: ties only, GAMA DR4 less the published KiDS mass for the same galaxies, by redshift. No weighed mass. python3 -W ignore -I etm1_ties.py > etm1_ties.out"""
import os,csv,numpy as np
from astropy.io import fits; from astropy.cosmology import FlatLambdaCDM; from scipy.spatial import cKDTree
R=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..")); LR=R+"/real_research/data/lensing_rar"
b=fits.open(LR+"/KiDS_DR4_brightsample.fits",memmap=True)[1].data; L=fits.open(LR+"/KiDS_DR4_brightsample_LePhare.fits",memmap=True)[1].data; g=lambda t,c:np.array(t[c],"f8")
C=FlatLambdaCDM(H0=70,Om0=.3); kr,kd,rm,kz=g(b,"RAJ2000"),g(b,"DECJ2000"),g(b,"MAG_AUTO_CALIB"),g(b,"zphot_ANNz2"); ms=np.array(b["masked"],int)
best,medm,Mr,kc,zl=g(L,"MASS_BEST"),g(L,"MASS_MED"),g(L,"MAG_ABS_r"),g(L,"K_COR_r"),g(L,"REDSHIFT"); ur=g(L,"MAG_ABS_u")-Mr
s=(kr>128)&(kr<142)&(kd>-3)&(kd<4)&(ms==0)&(zl>.005)&(Mr>-40)&(Mr<0)&(best>5); I=np.flatnonzero(s); dm=C.distmod(zl[I]).value; fs=(Mr[I]+dm+kc[I]+.0441-rm[I])/2.5; pub=best[I]+fs+.056
U=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
G=np.array([(float(r["RA"]),float(r["DEC"]),float(r["redshift"]),float(r["logmstar"] or "nan"),float(r["nefffilt"] or "nan"),float(r["ppp"] or "nan")) for r in csv.DictReader(open(R+"/../_external_data/gama_dr4_gkv/gkv_stellarmass_g09.csv"))]); G=G[G[:,3]>7]
e,j=cKDTree(U(kr[I],kd[I])).query(U(G[:,0],G[:,1]),distance_upper_bound=np.radians(1/3600)); m=np.isfinite(e); G=G[m]; j=j[m]; zs=G[:,2]; zz=np.linspace(1e-3,.7,5000); D=C.luminosity_distance(zz).value; dl=lambda z:np.interp(z,zz,D)
cor=pub[j]+2*np.log10(dl(zs)/dl(zl[I[j]])); t=ur[I[j]]>2; M=(G[:,3]+cor)/2
print("KIDS masked/LePhare z equals zphot?",np.nanmax(abs(zl[I]-kz[I])))
for nm,k in (("early",t),("late",~t)):
  for a,b_ in ((.02,.04),(.04,.06),(.06,.08),(.08,.1),(.1,.13),(.13,.16),(.16,.2),(.2,.25),(.25,.3),(.3,.4)):
    q=k&(zs>=a)&(zs<b_)&(M>10.4)&(M<11.2)&(abs(zl[I[j]]-zs)<.03); q2=q&(abs(zl[I[j]]-zs)<.01)
    if q.sum()>5: print(nm,a,b_,q.sum(),"GAMA-KiDS %.3f"%np.median((G[:,3]-cor)[q]),"|dz|<.01 %.3f (%d)"%(np.median((G[:,3]-cor)[q2]) if q2.sum()>4 else np.nan,q2.sum()), "raw %.3f"%np.median((G[:,3]-pub[j])[q]), "zp-zs %.4f"%np.median((zl[I[j]]-zs)[q]), "fs %.3f"%np.median(fs[j][q]), "ppp %.2f nf %.1f"%(np.median(G[q,5]),np.median(G[q,4])))
