"""Blind check: per-lens and per-random sums. args: region tag(W/S) dz s1 s2 [suffix]"""
import sys
from common import *
reg,tag=sys.argv[1:3]; dz=float(sys.argv[3]); s1,s2=float(sys.argv[4]),float(sys.argv[5]); suf=sys.argv[6] if len(sys.argv)>6 else ''
T=np.load(TMP+tag+'.npz'); s=load_src(reg); k=np.flatnonzero(T['central']&(T['south']==(reg=='south')))
o=stack(s,T['ra'][k],T['dec'][k],T['z'][k],s1=s1,s2=s2,dz=dz); np.savez(TMP+f'sum_{tag}_{reg}{suf}.npz',k=k,o=o)
R=np.load(TMP+f'rand_{tag}_{reg}.npz'); o=stack(s,R['ra'],R['dec'],T['z'][R['own']],s1=s1,s2=s2,dz=dz); np.save(TMP+f'rsum_{tag}_{reg}{suf}.npy',o)
print(reg,tag,len(k),len(R['ra']),'done')
