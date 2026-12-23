"""LHL2 review: companions by ring over the outer ring; DESI, DESI mended, and the box with every number of lost galaxies and with a fibre loss."""
import numpy as np, rv_stat as S
T=dict(np.load(S.O+'desi_old.npz')); H=S.dh(T,S.patch(T['u'])); nr=lambda N:N[:3,:3].sum(1)/N[3,:3].sum(); N=H.sum(-1); r=nr(N.sum(0)); e=S.jv(np.array([nr(N.sum(0)-N[q]) for q in range(40)]))
print('DESI measured',r.round(3),'+-',e.round(3))
for l,u in (('listed',[.157,.126,.107,.106]),('by brightness',[.31,.26,.219,.194])): u=np.array(u); print('mended,',l,(r*(1-u[3])/(1-u[:3])).round(3))
for b in ('one','main','half','none','fib'): B=np.load(S.O+f'box_{b}.npy')[0].sum(-1); M=B.sum(0); print('box',b,nr(M).round(3),'+-',S.jv(np.array([nr(M-B[q]) for q in range(27)])).round(3))
