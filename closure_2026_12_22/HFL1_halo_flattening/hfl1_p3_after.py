"""HFL1 P3, AFTER THE FACT (checks A5 and A6 had failed): mean angle of neighbours by kind of neighbour, distance and the way the lens's direction is measured (lensfit, weighted to the inner light; SExtractor isophotal moments, which reach further out).
python3 hfl1_p3_after.py WORK_DIR"""
import sys,multiprocessing as mp; from hfl1_p3_common import *
W=sys.argv[1]; L,c=lenses(W); z=L["z"].astype("f8"); o=np.argsort(L["ra"]+(L["dec"]<-15)*1000); patch=np.zeros(len(L),int); patch[o]=np.arange(len(L))*48//len(L); th=np.radians(90+L["theta"].astype("f8")); en=np.hypot(L["e1"],L["e2"]).astype("f8"); a1,a2=L["e1"]/en,L["e2"]/en; b1,b2=np.cos(2*th),np.sin(2*th); DB=np.array([40,100,200,350,600,1000.]); AR=(DB[1:]**2-DB[:-1]**2)/(2500.**2-1500.**2)
KIND=["red or bright list, redshift window","others, redshift window","red neighbours above 10^10.5","fainter than the lens, red or bright list","heavier than the lens"]
def work(p):
    H=np.zeros((3,48,5,5,3)); R=np.zeros((3,48,5))
    for a in range(p[0],p[1],1000):
        I=US[a:min(a+1000,p[1])]; i,j,d,dx,dy=S.pairs(L[I],z[I],2500.,nt=1); i=I[i]; mb,ms=S.mass(j,z[i]); q=S.window(j,z[i])&(mb>9)&(mb<12.5)&(d>40)&((d<1000)|(d>1500)); i,j,d,mb,ms,t=i[q],j[q],d[q],mb[q],ms[q],2*np.arctan2(dy[q],dx[q]); C,X=np.cos(t),np.sin(t); cl=S.N["cl"][j]; u=a1[i]*C+a2[i]*X; v=b1[i]*C+b2[i]*X; kb=np.digitize(d,DB)-1
        for k,s in enumerate((cl<2,cl==2,(cl<2)&S.N["red"][j]&(ms>10.5),(cl<2)&(ms<L["lm"][i]-.2),(cl<2)&(ms>L["lm"][i]))):
            n=s&(d<1000); ix=np.ravel_multi_index((c[i[n]],patch[i[n]],kb[n]),(3,48,5)); [np.add(H[:,:,k,:,m],np.bincount(ix,w,3*48*5).reshape(3,48,5),out=H[:,:,k,:,m]) for m,w in enumerate((u[n],v[n],np.ones(n.sum())))]; f=s&(d>1500); R[:,:,k]+=np.bincount(c[i[f]]*48+patch[i[f]],minlength=3*48).reshape(3,48)
    return H,R
if __name__=="__main__":
    rng=np.random.default_rng(8); US=np.concatenate([rng.permutation(np.flatnonzero(c==k))[:n] for k,n in ((0,40000),(1,60000),(2,12000))]); US=rng.permutation(US); S=Neigh(W); e=np.linspace(0,len(US),25).astype(int); H=np.zeros((3,48,5,5,3)); R=np.zeros((3,48,5))
    with mp.get_context("fork").Pool(5) as P:
        for h,r in P.imap_unordered(work,list(zip(e[:-1],e[1:]))): H+=h; R+=r
    d2=np.degrees(np.angle(np.exp(2j*(th-.5*np.arctan2(L["e2"],L["e1"])))))/2; print("the two directions of the same lens differ by (rms, degrees)",[round(float(np.sqrt(np.mean(d2[c==k]**2))),1) for k in range(3)])
    def g(k,kind,s,ang,keep=slice(None)): h=H[k,keep,kind][:,s].sum((0,1)); n=h[2]-(R[k,keep,kind].sum()*AR[s]).sum(); return 45-18.24*2*h[ang]/n,n
    for k in range(3):
        for kind in range(5):
            print(f"column {k} {KIND[kind]:42s}",end="")
            for nam,s in (("40-100",[0]),("100-200",[1]),("200-600",[2,3]),("100-600",[1,2,3])):
                r=[]
                for ang in (0,1): x,n=g(k,kind,s,ang); e_=np.sqrt(47*np.var([g(k,kind,s,ang,np.arange(48)!=p)[0] for p in range(48)])); r.append(f"{x:.1f}+-{e_:.1f}")
                print(f" | {nam} kpc: lensfit {r[0]}, isophotal {r[1]}",end="")
            print()
