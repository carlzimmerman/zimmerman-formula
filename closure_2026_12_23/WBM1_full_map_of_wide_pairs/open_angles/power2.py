# Forecasts only; real stars give brightness, distance, error, separation. Speeds of real pairs never formed.
import numpy as np, sys, json
sys.path.insert(0,'.'); import fisher as F
rng=np.random.default_rng(9)
B='WORK/wbaudit/blind/stars_%s.npz'
# A: ids only: how many registered stars have epoch astrometry fetched
ids=set()
try:
    n=0
    for l in open('REPO/real_research/data/widebinaries/dr4ea1/manifest.jsonl'):
        j=json.loads(l); n+=1
        if n==1: print('manifest keys',list(j)[:14])
        for k in('ids','source_ids'): 
            if k in j: ids|=set(map(int,j[k]))
except Exception as x: print(x)
for n in('near','far'):
    z=np.load(B%n); g=lambda k:z[k].astype(float); s,M,d,e=F.load(n); vc=.942*np.sqrt(M/s); gN=6.674e-11*1.989e30*M/(s*1.496e14)**2
    if ids: print(n,'pairs with both stars fetched',sum(int(a) in ids and int(b) in ids for a,b in zip(z['source_id1'],z['source_id2'])))
    # B: curvature of the wide orbit itself
    sp=np.sqrt((g('pmra_error1')**2+g('pmdec_error1')**2+g('pmra_error2')**2+g('pmdec_error2')**2)/2) # mas/yr rel per axis
    sa=7.75*sp/5.5  # mas/yr2 per axis relative acceleration (uniform sampling, 5.5 yr)
    a=gN*3.156e7*1e-3/(4.74047e-3*d)*.6 # projected mean
    print(n,'curvature: med error %.4f mas/yr2, med signal %.2e, stacked S/N all %.3f'%(np.median(sa),np.median(a),np.sqrt(((a/sa)**2).sum())))
    dp=np.sqrt(3)*sp*np.sqrt((66/34)**3) # crude DR3 error
    # C: slow hidden star, seen as acceleration of one star
    N=40; q=rng.random((len(s),N))*.9+.08; m1=M[:,None]/2; m2=np.minimum(q*m1,m1); 
    lP=rng.normal(5.03,2.28,(len(s),N*12)); 
    P=10**lP/365.25; ok=(P>30)
    ii=np.argsort(~ok,1)[:,:N]; P=np.take_along_axis(P,ii,1); ok=np.take_along_axis(ok,ii,1)
    al=((m1+m2)*P**2)**(1/3); ang=al/d[:,None]; ok&=(al<s[:,None]*1000/3)
    unseen=ok&(ang<.6)   # not a separate Gaia source
    acc=39.48*m2/al**2/d[:,None]*1e0  # au/yr2 / pc -> arcsec/yr2
    acc=acc*1000*np.sqrt(2/3.) # mas/yr2, projected
    lum=(m2/m1)**4; phot=1-(m1+m2)/m2*lum/(1+lum) # photocentre factor
    acc*=np.clip(np.abs(phot),0,1)
    ss=7.75*np.sqrt((g('pmra_error1')**2+g('pmdec_error1')**2)/2)/5.5
    snr=acc/ss[:,None]
    kick=4.74*39.48**.5*np.sqrt((m1+m2)/al)*m2/(m1+m2)/4.74*np.abs(np.clip(phot,0,1))*4.74/1.0
    kick=29.78*np.sqrt((m1+m2)/al)*m2/(m1+m2)*np.clip(np.abs(phot),0,1)
    big=unseen&(kick>.5*vc[:,None])&(kick<3*vc[:,None])
    for nm,w in(('all slow unseen',unseen),('slow with kick .5-3 vc',big)):
        print(n,'epoch acceleration,',nm,': seen at 4 sigma %.2f, at 3 sigma %.2f; med snr %.1f; med a %.0f au'%((snr[w]>4).mean(),(snr[w]>3).mean(),np.median(snr[w]),np.median(al[w])))
    # imaging and overluminosity on 'big'
    dG=2.5*np.log10(1+lum); print(n,'  of slow+kick: angle >.1" %.2f, >.05" %.2f, >.2" %.2f; brighter by >.10 mag %.2f'%tuple((x[big]).mean() for x in(ang>.1,ang>.05,ang>.2,dG>.10)))
