"""the knife edge b = 3 sqrt 3 M: follow the ray only while rounding has not yet thrown it off the unstable circle, and compare with (dr/ds)^2 = E^2 (r-3M)^2 (r+6M)/r^3"""
import sys, numpy as np
sys.argv=['x']; src=open('rays.py').read().split('stat={}')[0]; exec(src)
ok=0; n=0; worst=0
while n<25:
    r0=3*M+10**rng.uniform(-1,1.5); st=start(r0,bc)
    if st is None: continue
    n+=1; y0=np.concatenate(st); E=quant(*st)[0]; near=lambda s,y:np.linalg.norm(y[1:4])-3*M-1e-3; near.terminal=True
    f=solve_ivp(rhs,(0,200/E),y0,rtol=1e-12,atol=1e-13,events=near,method='DOP853'); r=np.linalg.norm(f.y[1:4],axis=0); rd=np.array([f.y[1:4,i]@f.y[5:8,i]/r[i] for i in range(len(r))])
    e=np.abs(rd+E*(r-3*M)*np.sqrt((r+6*M)/r**3)).max()/E; worst=max(worst,e); ok+=len(f.t_events[0])>0 and (np.diff(r)<0).all()
print('edge rays that come within 0.001 M of the circle, falling all the way:',ok,'of',n,'; largest miss of the closed form for dr/ds over E:',f'{worst:.1e}')
