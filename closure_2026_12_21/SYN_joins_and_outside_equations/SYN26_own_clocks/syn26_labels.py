"""SYN26 T5 (way D): charge born within one region of fixed size shares a clock. Can one size give every halo one clock and its neighbour another? Rules ../FROZEN_CRITERIA_SYN26.md.
Birth regions are touching balls at the mean density of today; space is cut into Voronoi cells of random centres, one per L^3. A halo's inner charge is the innermost part of its ball (X / total). python3 -B syn26_labels.py"""
import os,json,numpy as np
from scipy.spatial import cKDTree
HERE=os.path.dirname(os.path.abspath(__file__)); RHO=.3*2.775e11*.49; ball=lambda M:(3*M/4/np.pi/RHO)**(1/3)
H=dict(MilkyWay=(3.97e12,9/39),Andromeda=(3.97e12,9/39),Clouds=(2.4e11,12/39),dwarf=(3e10,20/60)); R={k:ball(v[0]) for k,v in H.items()}
C=dict(MilkyWay=np.zeros(3),Andromeda=np.array([-(R["MilkyWay"]+R["Andromeda"]),0,0]),Clouds=np.array([R["MilkyWay"]+R["Clouds"],0,0]),dwarf=np.array([0,R["MilkyWay"]+R["dwarf"],0.]))
def go(L,g,draws,whole=False,n=400):
    ok={}; box=14.+4*L; K=0; q=np.zeros((draws,4)); lab=np.zeros((draws,4),int)
    for d in range(draws):
        P=g.uniform(-box/2,box/2,(max(g.poisson((box/L)**3),1),3)); T=cKDTree(P)
        for i,k in enumerate(H):
            u=g.normal(size=(n,3)); u/=np.linalg.norm(u,axis=1)[:,None]; x=C[k]+u*(R[k]*(1 if whole else H[k][1]**(1/3))*g.uniform(size=n)**(1/3))[:,None]; a,b=np.unique(T.query(x)[1],return_counts=True); lab[d,i]=a[b.argmax()]; q[d,i]=b.max()/n
    return q,lab
if __name__=="__main__":
    g=np.random.default_rng(26); out=[]; print("birth radii, Mpc",{k:round(v,2) for k,v in R.items()})
    for whole in (False,True):
        for need in (.96,.90):
            best=0
            for L in (.5,1,2,3,5,8,12,20,40):
                q,l=go(L,g,40 if L<1 else 600,whole); one=(q>=need).mean(0); apart=[(l[:,0]!=l[:,i]).mean() for i in (1,2,3)]; allr=float(((q>=need).all(1)&(l[:,0]!=l[:,1])&(l[:,0]!=l[:,2])&(l[:,0]!=l[:,3])).mean()); each=[float(((q[:,0]>=need)&(q[:,i]>=need)&(l[:,0]!=l[:,i])).mean()) for i in (1,2,3)]; best=max(best,allr); out.append(dict(whole=whole,need=need,L=L,one_clock=one.tolist(),neighbour_differs=[float(a) for a in apart],pair_right=each,all_right=allr))
                print("whole ball" if whole else "inner charge",need,"L",L,"Mpc: one clock (MW, And, Clouds, dwarf)",one.round(2),"other clock than the Milky Way (And, Clouds, dwarf)",np.round(apart,2),"pair right",np.round(each,2),"all right",round(allr,2))
            print("   best share of draws with everything right:",round(best,2),"needed 0.9")
    json.dump(out,open(f"{HERE}/parts/labels.json","w"))
