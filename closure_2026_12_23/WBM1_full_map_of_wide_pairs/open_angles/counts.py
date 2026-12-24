# COUNTS AND ERRORS ONLY: no scaled speed of a real pair is formed here.
import numpy as np
B='WORK/wbaudit/blind/stars_%s.npz'
G=4.30091e-3 # pc km2/s2 Msun
for n in('near','far'):
    z=np.load(B%n); g=lambda k:z[k].astype(float)
    d=.5*(1000/g('parallax1')+1000/g('parallax2'))
    r1,d1,r2,d2=[np.radians(g(k)) for k in('ra1','dec1','ra2','dec2')]
    th=np.hypot((r1-r2)*np.cos((d1+d2)/2),d1-d2)*206264.8
    s=th*d/1000 # kau
    epm=np.sqrt((g('pmra_error1')**2+g('pmra_error2')**2+g('pmdec_error1')**2+g('pmdec_error2')**2)/2)
    ev=4.74047e-3*epm*d
    M1=g('phot_g_mean_mag1')+5*np.log10(g('parallax1')/100); M2=g('phot_g_mean_mag2')+5*np.log10(g('parallax2')/100)
    m=lambda M:np.interp(M,[2,3.5,4.67,6,7.5,9,11,13],[1.6,1.25,1.0,.80,.66,.55,.35,.2])
    Mt=m(M1)+m(M2); vc=.94*np.sqrt(Mt/s)   # km/s, s in kau -> 29.78/sqrt(1000)=0.942
    gN=G*Mt/(s/206.265)**2 *1e6/3.0857e16
    er=np.hypot(g('radial_velocity_error1'),g('radial_velocity_error2')); ok=np.isfinite(er)
    ed=np.hypot(g('parallax_error1')*d**2/1000,g('parallax_error2')*d**2/1000)
    print(n,'N',len(s),'s q',np.percentile(s,[5,50,95]).round(2),'ev med km/s',np.median(ev).round(4),'ev/vc',np.median(ev/vc).round(3))
    lo=gN<1.2e-10
    print('  gN<a0:',lo.sum(),' <0.3a0:',(gN<.36e-10).sum(),'ev/vc there',np.median((ev/vc)[lo]).round(3))
    print('  both RV',ok.sum(),'low g',(ok&lo).sum())
    for c in(.1,.2,.3,.5,1): print('   RV pair err <',c,(ok&(er<c)).sum(),'low g',(ok&(er<c)&lo).sum())
    print('  RV err / vc < 0.5, low g:',(ok&lo&(er/vc<.5)).sum())
    print('  d<50/100/150:',[(int((d<x).sum()),int((lo&(d<x)).sum())) for x in(50,100,150,200)])
    print('  depth err pc med',np.median(ed).round(3),' depth err < s:',(ed*206.265<s).sum(),'low',((ed*206.265<s)&lo).sum(),' <0.5 s low',((ed*206.265<.5*s)&lo).sum())
    dm=abs(M1-M2); dc=abs(g('bp_rp1')-g('bp_rp2'))
    print('  twins dG<.25:',(dm<.25).sum(),'low',((dm<.25)&lo).sum(),' q<0.6',((np.minimum(m(M1),m(M2))/np.maximum(m(M1),m(M2))<.6)&lo).sum())
    # acceleration of relative motion
    a=gN*3.156e7*1e-3 # km/s/yr
    adot=a/(4.74047e-3*d)*1000 # muas/yr^2
    print('  curvature muas/yr2 q50,q95,max',np.percentile(adot,[50,95,100]).round(4))
