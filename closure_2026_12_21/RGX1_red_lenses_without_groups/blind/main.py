from ana import *
red=l['red']; bl=~red
print('=== 1 all'); o1,r1=pair(red,bl,'1 all')
print('=== 2 cleaned'); o2,r2=pair(red&~rm,bl&~rm,'2 no groups')
print('=== 4')
for k in RING:
    d=r2['d',k][0]-r1['d',k][0]; e=jk(r2['d',k][2]-r1['d',k][2]); print(f'change of A(red)-A(blue), 1 to 2, a0={k}: {d:.3f} +- {e:.3f}  ; fraction gone {-d/r1["d",k][0]:.3f} +- {jk(1-r2["d",k][2]/r1["d",k][2]):.3f}')
    for q in('red','blue'): x=r2[q,k]; y=r1[q,k]; print('    ',q,'change of A %.3f +- %.3f'%(x[0]-y[0],jk(x[2]-y[2])))
print('=== 3 quartiles of red neighbour count'); ed=np.percentile(nb[red],[25,50,75]); print('edges',ed.round(3)); e=[-1e9,*ed,1e9]; rs=[]
for i in range(4):
    s=(nb>=e[i])&(nb<e[i+1]); print('mean count red %.2f blue %.2f'%(nb[s&red].mean(),nb[s&bl].mean())); rs.append(pair(red&s,bl&s,f'3 quarter {i+1}')[1])
for q in('red','blue','d'):
    k='9.3603e-11'; x=np.array([r[q,k][0] for r in rs]); J=np.array([r[q,k][2] for r in rs]); t=np.arange(4)-1.5; print(q,'slope of A per quarter %.3f +- %.3f'%((t@x)/(t@t),jk(t@J/(t@t))),' top minus bottom %.3f +- %.3f'%(x[3]-x[0],jk(J[3]-J[0])))
