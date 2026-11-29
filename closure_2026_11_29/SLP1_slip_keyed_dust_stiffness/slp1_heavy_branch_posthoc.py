"""SLP1 A1 POST HOC: k -> 0 heavy-branch omega^2 = (H02^2/H00 - Hzz)/H33 from the T2 Hessian, all keys, all cells,
both footings; and the wavenumber below which the frame gradient c123/C k^2 no longer covers it. Not graded."""
import sys; sys.argv=['x']; sys.path.insert(0,'.')
import mpmath as mp, sympy as sp
exec(open('slp1_numbers.py').read().split('# ---------- KA3 / KA4 / KA5')[0])
out=[]
for f in A0:
 cells=[cell_inputs(r) for r in rows if r['footing']==f]
 xe=min(gam(ci['vk']/c)-1 for ci in cells)
 keys=keyset(xe, MU_LO[f]**2, MU_HI**2)
 for kn,fk in keys.items():
  worst=None
  for ci in cells:
   b=ci['vk']/c; x0=gam(b)-1
   fx=lambda X: fk(X)*kpc**2
   F0=fx(x0); F1=mp.diff(fx,x0); F2=mp.diff(fx,x0,2)
   q=4*mp.pi*G*ci['rho_d']/(c**2*(F0/kpc**2)); En=mp.sqrt((1+b)/(1-b))
   args=(1+q,mp.mpf(1),En,F0,F1,F2,ci['C'],ci['c123'])
   Hn=[[H_fns[i][j](*args) for j in range(5)] for i in range(5)]
   w2=(Hn[0][2]**2/Hn[0][0]-Hn[2][2])/Hn[3][3]
   kc=mp.sqrt(abs(w2)*ci['C']/ci['c123']) if w2<0 else mp.mpf(0)
   Rk=ci['Rk']/kpc
   row=(f,kn,ci['key'],float(w2),float(2*mp.pi/kc) if kc>0 else None,float(mp.sqrt(abs(w2))*Rk/b) if w2<0 else 0.0)
   if worst is None or (row[5]>worst[5]): worst=row
  out.append(worst); print('%s %-10s worst cell %s heavy w^2(k=0) %.3e kpc^-2; tachyon only for wavelength > %s kpc; N_k->0 per transit %.3e'%(worst[0],worst[1],worst[2],worst[3],('%.3e'%worst[4]) if worst[4] else 'none',worst[5]))
import json as _j; _j.dump(out,open('slp1_heavy_branch_posthoc.json','w'),indent=1)
