"""WFI3 second program: Simba given the star-mass errors that the first simulation and the sky carry; averages over many draws, with the error of the average."""
from sp_attack_common import *
um=load_um(C); u=np.log10(np.load(C+'/um.npz')['sm']); q=um.m-u
if len(sys.argv)<3:
    for a in (9.8,10.3,10.7,11.1): k=abs(u-a)<.1; print('first simulation: observed less true log star mass near %.1f: mean %+.3f, scatter %.3f'%(a,q[k].mean(),q[k].std()))
sg,ns,sc=float(sys.argv[2]) if len(sys.argv)>2 else None,8,sys.argv[3] if len(sys.argv)>3 else None
if sg is not None:
    w=np.linalg.solve(Cs[:9,:9],np.ones(9)); w/=w.sum(); w2=np.linalg.solve(Cs[9:,9:],np.ones(9)); w2/=w2.sum(); SS=[];QQ=[];HH=[]
    for i in range(ns):
        rg=np.random.default_rng(900+i); s=load_simba(C); s.m=s.m+sg*rg.normal(size=len(s.m)); b=build(s,sky,nkeep=1,seed=500+i); L=colour(b,-s.gr if sc=='gr' else s.ssfr); T=[tab_of(x,l,2.) for x,l in zip(b,L)]
        SS.append(three(T)[0]); QQ.append(cell_draws(s,T,200,31)); HH.append(host_draws([type('t',(),t.__dict__) for t in T],200,31) if False else None)
    S=np.nanmean(SS,0); Q=np.nanmean(QQ,0); Cb=cov(Q[:,:18])[0]; S1=S[:18]+corr; d=Lf-v[:18]; Ct=Cs+Cb; x,e=xfit(S1-v[:18],d,Ct); a=xfit((S1-v[:18])[:9],d[:9],Ct[:9,:9]); p=xfit((S1-v[:18])[9:],d[9:],Ct[9:,9:]); D2=Cs+np.diag(np.diag(Cb)); x2,e2=xfit(S1-v[:18],d,D2)
    BX=pickle.load(open(C+'/boxes.pkl','rb'))
    print('errors %.2f dex, %-3s, %d draws averaged: x %.2f+-%.2f %-12s (no correlations in Simba errors %.2f+-%.2f) speeds %.2f+-%.2f places %.2f+-%.2f | mean speed offset %+.3f place %+.3f ln company %+.2f | chance: sky %.3f, line %.3f\n   y'%(sg,sc,ns,x,e,word(x,e),x2,e2,*a,*p,w@S1[:9],w2@S1[9:],np.nanmean(S[18:]),chi(S1-v[:18],Ct)[1],chi(S1-Lf,Cb+Cu)[1]),F(S1[:9]),'p',F(S1[9:]))
