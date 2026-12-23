from obs import *
import re
# (i) stored shear sums of another lane's loop (LVM1) for lenses that both have: same sources behind z+0.2
L1=np.load('../lvm1/light.npz'); h1=L1['h']; O1=L1['O']; mine=HO['h'][li]; com,a,b=np.intersect1d(h1,mine,return_indices=True); print('LVM1 hosts',len(h1),'shared',len(com),'z equal',np.allclose(L1['z'][a],LZ_['z'][b]))
O=np.load('O_lens.npy'); T='closure_2026_12_21/GAP1_flip_in_the_speed_gap/gap1_lib.py'
print([l.strip()[:200] for l in open(T) if 'R_SUB' in l][:3])
R_=re.search(r'R_SUB *= *([^\n;]*)',open(T).read()).group(1); print(R_); RS=np.array(eval(R_)); print(RS)
z=LZ_['z'][b]; 
# theirs: sum ww et/isc over sum ww inside bins; mine with sources behind z+0.2, all bins, own beta
s=sums(O,'zb')[:, b]; m=sums(O,'main')[:,b]
for (lo,hi) in ((.06,.1),(.1,.16),(.16,.25)):
    k=(RS[:-1]>=lo*1e3-1)&(RS[1:]<=hi*1e3+1); t=O1[a][:,0][:,k].sum()/O1[a][:,2][:,k].sum(); x=O1[a][:,1][:,k].sum()/O1[a][:,2][:,k].sum()
    print('LVM1 rings',lo,hi,k.sum(),'bend',round(float(t),2),'cross',round(float(x),2),'sources',int(O1[a][:,3][:,k].sum()))
print('mine, sources behind z+.2:',(s[0].sum(0)/s[2].sum(0)).round(2)[:7],'main',(m[0].sum(0)/m[2].sum(0)).round(2)[:7],'sources',s[3].sum(0)[:7].astype(int),RING[:8].round(3))
g=lambda q,r:q[0][:,r].sum()/q[2][:,r].sum(); print('mine rings 60-95, 95-151, 151-238:',[round(float(g(s,slice(*r))),2) for r in ((0,2),(2,4),(4,6))],[round(float(g(m,slice(*r))),2) for r in ((0,2),(2,4),(4,6))])
# (ii) tomographic label against photometric redshift
tb=np.load('s_tb.npy',mmap_mode='r')[::400]; zb=np.load('s_zb.npy',mmap_mode='r')[::400]
for t in range(1,7): print(t,zb[tb==t].min(),zb[tb==t].max(),(tb==t).sum(),'mean n(z)',(ZM*NZ[t-1]).sum()/NZ[t-1].sum())
# (iii) numbers per volume
S=np.load('sky_smf.npz'); e=S['bins'][:-1]
for f in ('0.05_0.2','0.05_0.25','0.05_0.3','0.02_0.09','0.09_0.15'): a_,b_=map(float,f.split('_')); n=np.cumsum(S[f][::-1])[::-1]/vol(a_,b_); print(f,'log n(>10.6,10.9,11.2,11.5)',np.log10([n[np.argmin(abs(e-x))] for x in (10.6,10.9,11.2,11.5)]).round(3))
import model as MD
M=MD.match((.05,.3),np.ones(len(MD.orph),bool)); 
for x in (10.6,10.9,11.2,11.5): k=np.abs(M-x)<.01; print('DESI mass',x,'= UniverseMachine observed mass',MD.lo0[k].mean().round(3),'true',np.load('simb_gal.npz')['lsm'][k].mean().round(3))
