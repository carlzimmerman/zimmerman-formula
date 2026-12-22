"""HFL1 P3: how many neighbours there are above the unrelated ones, and what share of them the redshift windows keep. Counts only; no direction is computed. python3 hfl1_p3_counts.py WORK_DIR OUT.npz [lenses per column]"""
import sys; from hfl1_p3_common import *
W,OUT=sys.argv[1:3]; NL=int(sys.argv[3]) if len(sys.argv)>3 else 12000; L,c=lenses(W); rng=np.random.default_rng(5); S=Neigh(W,False); print("lenses per column",np.bincount(c),"neighbour candidates",len(S.N),flush=True); K=("all","win","bright+red","others in window","narrow","wide"); H=np.zeros((3,6,len(ME)-1,len(DE)-1)); R=np.zeros((3,6,len(ME)-1)); nl=np.zeros(3); R1,R2=1500.,2500.
for k in range(3):
    I=np.flatnonzero(c==k); I=rng.permutation(I)[:NL]; nl[k]=len(I)
    for a in range(0,len(I),1000):
        l=L[I[a:a+1000]]; z=l["z"].astype("f8"); i,j,d,_,_=S.pairs(l,z,R2); q=(d>40)&((d<1000)|(d>R1)); i,j,d=i[q],j[q],d[q]; m,_=S.mass(j,z[i]); q=(m>=ME[0])&(m<ME[-1]); i,j,d,m=i[q],j[q],d[q],m[q]; im=((m-ME[0])/.5).astype(int); w=S.window(j,z[i]); cl=S.N["cl"][j]
        for t,s in enumerate((np.ones(len(w),bool),w,w&(cl<2),w&(cl==2),S.window(j,z[i],*NAR),S.window(j,z[i],*WID))): u=s&(d<1000); np.add.at(H[k,t],(im[u],np.digitize(d[u],DE)-1),1); R[k,t]+=np.bincount(im[s&(d>R1)],minlength=len(ME)-1)
H/=nl[:,None,None,None]; R/=nl[:,None,None]; ar=(DE[1:]**2-DE[:-1]**2)/(R2**2-R1**2); X=H-R[...,None]*ar; np.savez(OUT,H=H,R=R,X=X,nl=nl,ME=ME,DE=DE)
s=(DE[:-1]>=90)&(DE[1:]<=760)
for k in range(3):
    print(f"column {k}: neighbours above the unrelated ones per lens, 95 to 740 kpc, by log mass",ME[:-1]); 
    for t in range(6): e=np.sqrt(H[k,t][:,s].sum(1)/nl[k]); print(f"   {K[t]:18s}",np.round(X[k,t][:,s].sum(1),3),"+-",np.round(e,3),"unrelated",np.round((R[k,t][:,None]*ar[s]).sum(1),2))
    [print(f"   share kept, {K[t]:7s}",np.round(X[k,t][:,s].sum(1)/X[k,0][:,s].sum(1),2)) for t in (1,4,5)]
