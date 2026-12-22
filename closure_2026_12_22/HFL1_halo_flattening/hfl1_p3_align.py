"""HFL1 P3, step 3: how do the visible neighbours of a red galaxy lie relative to its long axis? Sums over lens-neighbour pairs of cos 2(direction - long axis) in bins of ellipticity, neighbour mass and distance, for 96 sky patches.
All variants in one pass: standard, flip (sign of e2), shuffle (shapes swapped among the lenses of a column), plant (known answer 0.2), narrow and wide redshift windows. python3 hfl1_p3_align.py WORK_DIR OUT.npz [processes]"""
import sys,multiprocessing as mp; from hfl1_p3_common import *
W,OUT=sys.argv[1:3]; NPR=int(sys.argv[3]) if len(sys.argv)>3 else 4; EE=np.array([.05,.12,.2,.3,.45,.95001]); NB,NM,ND=len(EE)-1,len(ME)-1,len(DE)-1; VAR=["standard","flip","shuffle","plant","narrow","wide"]; G_=4.30091e-6; A0=2888.; NP=96
L,c=lenses(W); north=L["dec"]>-15; ra=np.where(north,L["ra"],(L["ra"]+180)%360); patch=np.zeros(len(L),int); k=0                                                      # patches of about equal numbers: two bands of declination in each half of the survey, cut along right ascension
for h in (north,~north):
    n=int(round(48*h.sum()/len(L))); up=L["dec"]>np.median(L["dec"][h])
    for s in (h&up,h&~up): o=np.flatnonzero(s); o=o[np.argsort(ra[o])]; patch[o]=k+np.arange(len(o))*n//len(o); k+=n
NP=k; e1,e2=L["e1"].astype("f8"),L["e2"].astype("f8"); ee=np.hypot(e1,e2); z=L["z"].astype("f8"); rng=np.random.default_rng(11); s1,s2=e1.copy(),e2.copy()
for i in range(3): q=np.flatnonzero(c==i); p=rng.permutation(q); s1[q],s2[q]=e1[p],e2[p]
SHP={"standard":(e1,e2),"flip":(e1,-e2),"shuffle":(s1,s2),"narrow":(e1,e2),"wide":(e1,e2)}; eb=lambda e: np.clip(np.digitize(e,EE)-1,0,NB-1); SHAPE=(3,NP,NB,NM,ND); SZ=int(np.prod(SHAPE))
def flat(ci,pi,b,m,d): return np.ravel_multi_index((ci,pi,b,m,d),SHAPE)
def work(part):
    H=np.zeros((len(VAR),4,SZ)); PL=np.zeros((3,3)); A5=np.zeros((NP,2,3)); rg=np.random.default_rng(100+part[0])
    for a in range(part[0],part[1],1500):
        I=np.arange(a,min(a+1500,part[1])); col2=c[I]==2; rm=np.where(col2,2500.,1000.); i,j,d,dx,dy=S.pairs(L[I],z[I],rm,nt=1); i=I[i]; mb,ms=S.mass(j,z[i]); q=(mb>=ME[0])&(mb<ME[-1])&(d>40)&((d<1000)|(d>1500)); i,j,d,mb,ms,t=i[q],j[q],d[q],mb[q],ms[q],2*np.arctan2(dy[q],dx[q]); C,X=np.cos(t),np.sin(t); w0=S.window(j,z[i]); cl=S.N["cl"][j]
        f=(c[i]==2)&w0&(ms<L["lm"][i]-.2)                                                                                                         # check A5: fainter neighbours of the heavy column, 100 to 500 kpc and ring
        for v,sg in ((0,1),(1,-1)):
            cc=(e1[i]*C+sg*e2[i]*X)/ee[i]; u=f&(d>100)&(d<500); A5[:,v,0]+=np.bincount(patch[i[u]],cc[u],NP); A5[:,v,1]+=np.bincount(patch[i[u]],minlength=NP); u=f&(d>1500); A5[:,v,2]+=np.bincount(patch[i[u]],minlength=NP)*(500**2-100**2)/(2500**2-1500**2)
        q=d<1000; i,j,d,mb,C,X,w0,cl=i[q],j[q],d[q],mb[q],C[q],X[q],w0[q],cl[q]; im=((mb-ME[0])/.5).astype(int); di=np.digitize(d,DE)-1; di=np.clip(di,0,ND-1); W_={"narrow":S.window(j,z[i],*NAR),"wide":S.window(j,z[i],*WID)}
        zj=S.N["z"][j].astype("f8"); fg=(cl==2)&(zj<z[i]-.001); Mj=10**np.clip(mb+.4*(DM(zj)-DM(z[i])),6,13); dj=d*(DC(zj)/(1+zj))/(DC(z[i])/(1+z[i])); DS=(Mj/(np.pi*dj**2)+np.sqrt(G_*Mj*A0)/(4*G_*dj)); SC=1.6628e6*(DC(z[i])/(1+z[i]))/((DC(zj)/(1+zj))*((DC(z[i])-DC(zj))/(1+z[i]))); g=np.where(fg,np.clip(DS/1e6/np.maximum(SC,1.),0,.05),0.)   # DS in Msun/kpc^2 -> /1e6 = Msun/pc^2; SC in Msun/pc^2
        for n,v in enumerate(VAR):
            if v=="plant":
                q=w0&(d<500); ii=i[q]; o=np.lexsort((-mb[q],ii)); o=o[np.r_[True,ii[o][1:]!=ii[o][:-1]]] if len(ii) else np.zeros(0,int); li=ii[o]; pick=rg.random(len(li))<.2; al=rg.random(len(li))*2*np.pi; u1=np.where(pick,C[q][o],np.cos(al)); u2=np.where(pick,X[q][o],np.sin(al)); cc=u1*C[q][o]+u2*X[q][o]; PL[:,0]+=np.bincount(c[li],cc,3); PL[:,1]+=np.bincount(c[li],minlength=3); PL[:,2]+=np.bincount(c[li],cc**2,3); continue
            a1,a2=SHP[v]; en=np.hypot(a1[i],a2[i]); w=W_.get(v,w0); ix=flat(c[i][w],patch[i[w]],eb(en[w]),im[w],di[w]); H[n,0]+=np.bincount(ix,((a1[i]*C+a2[i]*X)/en)[w],SZ); H[n,2]+=np.bincount(ix,minlength=SZ)
            if n in (0,4,5): H[n,1]+=np.bincount(ix,((-a1[i]*X+a2[i]*C)/en)[w],SZ); H[n,3]+=np.bincount(ix,(g/(2*en))[w],SZ)
    return H,PL,A5
if __name__=="__main__":
    S=Neigh(W); print("lenses",np.bincount(c),"patches",NP,"neighbour candidates",len(S.N),flush=True); o=np.random.default_rng(2).permutation(len(L)); inv=np.argsort(o)
    ed=np.linspace(0,len(L),NPR*6+1).astype(int); parts=list(zip(ed[:-1],ed[1:])); H=np.zeros((len(VAR),4,SZ)); PL=np.zeros((3,3)); A5=np.zeros((NP,2,3))
    with mp.get_context("fork").Pool(NPR) as P:
        for k,(h,p,a) in enumerate(P.imap_unordered(work,parts)): H+=h; PL+=p; A5+=a; print(k+1,"of",len(parts),flush=True)
    NL=np.zeros((3,NP,NB)); np.add.at(NL,(c,patch,eb(ee)),1); E=np.zeros((3,NB)); np.add.at(E,(c,eb(ee)),ee); sn=np.hypot(s1,s2); NS=np.zeros((3,NP,NB)); np.add.at(NS,(c,patch,eb(sn)),1)
    np.savez_compressed(OUT,H=H.reshape((len(VAR),4)+SHAPE).astype("f4"),PL=PL,A5=A5,NL=NL,NS=NS,ebar=E/NL.sum(1),EE=EE,ME=ME,DE=DE,VAR=VAR,NP=NP); print("done")
