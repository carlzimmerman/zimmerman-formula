"""Smoke test: counts, timing. Prints no D."""
import time, numpy as np, hbm1_lib as L
t=time.time(); A=L.sample_A(); B=L.sample_B(); print(len(A),len(B),sum(r['weak'] for r in A),'load',round(time.time()-t,1))
print('mass-weighted slope k',round(L.KP,3),'R/R50HI A',np.round(np.percentile([r['R']/L.r50hi(r['Mg']/1.33) for r in A],[16,50,84]),2),'B',np.round(np.percentile([r['R']/L.r50hi(r['Mg']/1.33) for r in B],[16,50,84]),2))
print('mass/R vs RAW10 table',np.nanmax([abs(np.log10(r['Mb']/r['Mb10'])) for r in A if 'Mb10' in r]),max(abs(r['R']/r['R10']-1) for r in A if 'R10' in r))
print('B not found-able at own width',sum(r['Wmax']<=r['W']*1.0001 for r in B)); print(B[0]); 
t=time.time(); l=[L.line_like(r['v'],r['f'],r['rms'],r['cz']) for r in A[:4]]; print('line fit s each',(time.time()-t)/4)
Z=np.array([L.width_like(r['W'],r['eW'],L.W50B) for r in B]); S=L.Sample(B,Z,'B'); S.setV('x',L.lawg(S.Mb,S.R,9.36e-11))
t=time.time(); [S and L.loglike(S,'x',-.3,.2,.5,1,7.5,.3,.3,.1) for _ in range(50)]; print('like ms',(time.time()-t)/50*1e3)
