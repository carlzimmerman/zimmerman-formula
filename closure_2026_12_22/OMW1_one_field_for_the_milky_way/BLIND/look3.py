import re
src=open('look2.py').read().split("for i,x in enumerate(R):")[0]
exec(src)
np.savez('direct_disc.npz',R=R,stars=star,gas=gas,rs=np.array([m.M_parts(x)[0] for x in R])*GN/(R*K)/1e6,rg=np.array([m.M_parts(x)[1] for x in R])*GN/(R*K)/1e6)
sg=np.array([m.M_parts(x) for x in R])*GN/(R*K)[:,None]/1e6
S={'B1_s-':0.8950276243093923,'B1_s-/2':0.9475138121546961,'B1_s1':1,'B1_s+/2':1.0524861878453038,'B1_s+':1.1049723756906078}
np.set_printoptions(precision=2,suppress=True,linewidth=190)
for f in m.A0:
  a=m.A0[f]
  for k,s in S.items():
    s2=s*5.43/5.4838
    Vd=s2*star+gas; Vr=s2*sg[:,0]+sg[:,1]
    L=lambda v2: law(v2*1e6/(R*K),a)*R*K/1e6
    T=np.array(t['predictions'][f]['RMv'][k]['P2']['Vc']); P=np.array(t['predictions'][f]['PD'][k]['P2']['Vc']); PH=np.array(t['predictions'][f]['RMphi'][k]['P2']['Vc'])
    print(f,k,'T-[law(disc)+disc-round]',(T-np.sqrt(L(Vd)+Vd-Vr))[::3],'as described: T-..',(T-np.sqrt(L(Vr)-Vr+Vd))[::3],'PD-law(disc)',(P-np.sqrt(L(Vd)))[::3])
  print('RMphi-..as described',(PH-np.sqrt(L(Vr)-Vr+Vd))[::3], 'RMphi',PH[::3])
print(json.dumps(t['checks'],indent=0)[:3500])
