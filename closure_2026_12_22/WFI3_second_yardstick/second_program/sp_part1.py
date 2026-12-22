"""WFI3 second program, step 2: UniverseMachine's light-halo line, random colours, Simba, x and the word."""
from sp_sims import *
import sys, warnings; warnings.filterwarnings('ignore')
C=sys.argv[1]; F=lambda v:' '.join('%+.3f'%x for x in v)
sky,_=pickle.load(open(C+'/sky_tabs.pkl','rb')); num=pickle.load(open(C+'/sky_num.pkl','rb'))
v,D=num['weighted']; r=v[18:]; Cs=cov(D[:,:18])[0]; vu=num['unweighted'][0]
print('sky weighted  y',F(v[:9]),'\n              p',F(v[9:18]),'\n   ln company   ',F(r))
um=load_um(C); Bu=build(um,sky); si=load_simba(C); Bs=build(si,sky,nkeep=4)
for s,B in ((um,Bu),(si,Bs)):
    print(s.name,'cuts',[ '%.2f'%np.interp(mc,np.sort(b['m']),np.sort(s.m)) for (n,a,b_,mc),b in zip(SAMPLES,B)],'10.6 is',['%.2f'%np.interp(10.6,np.sort(b['m']),np.sort(s.m)) for b in B],'11.2 is',['%.2f'%np.interp(11.2,np.sort(b['m']),np.sort(s.m)) for b in B],'hosts',[len(b['g']) for b in B],'different galaxies',[len(np.unique(b['g'])) for b in B])
# UniverseMachine line, full and trimmed
P=line_points(um,Bu,sky); Lf,Lt=read_line(P[None],r),read_line(P[2.],r); corr=Lf-Lt
print('\nUM ln company ratio, mean over classes, at the six steps (full):',np.round(P[None][:,18:].reshape(6,4,9).mean((1,2)),3),'sky',round(r.mean(),3)); 
print('range of the line in ln ratio per class: min',F(P[None][:,18:].min(0)),'max',F(P[None][:,18:].max(0)))
print('light-halo line, full     y',F(Lf[:9]),'\n                          p',F(Lf[9:])); print('light-halo line, trimmed  y',F(Lt[:9]),'\n                          p',F(Lt[9:])); print('full less trimmed         y',F(corr[:9]),'\n                          p',F(corr[9:]))
rng=np.random.default_rng(3); H=halo_score(um,Bu,rng); ib=int(np.argmin(abs(P[None][:,18:].reshape(6,4,9).mean((1,2))-r.mean())))
def umtabs(labels,depth): return [tab_of(b,l,depth) for b,l in zip(Bu,labels)]
Lb=link_labels(um,Bu,sky,rng,STEPS[ib],H); Du=host_draws(umtabs(Lb,None),100,4); Cu=cov(Du[:,:18])[0]
own=lambda s,B,sc:[ (lambda bl,use:(bl.__setitem__(use,top_share(sc[use],b['m'][use],share_fn(sky[n]))),bl)[1])(np.zeros(len(b['m']),bool),np.where(b['m']>10.2)[0]) for (n,*_),b in zip(SAMPLES,B)]
UO={d:three(umtabs(own(um,Bu,um.ssfr),d))[0] for d in (None,2.)}
print('\nUM own colours (star formation), full     y',F(UO[None][:9]),' p',F(UO[None][9:18]),' ratio',F(UO[None][18:])); print('UM own colours, trimmed                   y',F(UO[2.][:9]),' p',F(UO[2.][9:18]))
# random colours
def rand(s,B,nd,depth,seed,cellnd=0):
    rng=np.random.default_rng(seed); T=[tab_of(b,np.zeros(len(b['m']),bool),depth) for b in B]; V=[];Q=[]
    for _ in range(nd):
        for (n,*_),b,t in zip(SAMPLES,B,T):
            sc=rng.random(len(b['m'])); bl=np.zeros(len(sc),bool); use=np.where(b['m']>10.2)[0]; bl[use]=top_share(sc[use],b['m'][use],share_fn(sky[n])); set_blue(t,bl[b['g']])
        V.append(three(T)[0]); 
        if cellnd: Q.append(cell_draws(s,T,cellnd,99))
    return np.array(V),(np.nanmean(Q,0) if cellnd else None)
Ru,_=rand(um,Bu,20,2.,21); Rs,Qs=rand(si,Bs,20,2.,22,150); ru,rs=np.nanmean(Ru,0)[:18],np.nanmean(Rs,0)[:18]
Cr=cov(Qs[:,:18])[0]+np.cov(Ru[:,:18].T)/20+np.cov(Rs[:,:18].T)/20
c1=chi(rs-ru,Cr); one=[chi(x[:18]-ru,cov(Rs[:,:18])[0]*0+Cr+np.diag(np.nanvar(Rs[:,:18],0)))[1] for x in Rs]
print('\nCHECK 1 random colours at fixed star mass, 20 draws, trimmed\n  UM    y',F(ru[:9]),' p',F(ru[9:]),'\n  Simba y',F(rs[:9]),' p',F(rs[9:]),'\n  errors ',F(np.sqrt(np.diag(Cr))),'\n  chi2 %.1f for 18, chance %.3f'%c1, '-> passes' if c1[1]>.01 else '-> FAILS')
W=lambda x,C:(np.linalg.solve(C,x).sum()/np.linalg.solve(C,np.ones(len(x))).sum(),np.linalg.solve(C,np.ones(len(x))).sum()**-.5)
# Simba
d=Lf-v[:18]; res={}
def word(x,e):
    a,b=x-2*e,x+2*e
    return 'SIMBA DOES AS THE FIRST SIMULATION DID' if a>0 and b>1 else 'SIMBA FITS THE SKY' if b<1 and a<0 else 'BETWEEN' if a>0 and b<1 else 'CANNOT TELL'
def report(lab,s,B,labels,verbose=True,nc=3,draws=None,depth=2.,cr=corr):
    T=[tab_of(b,l,depth) for b,l in zip(B,labels)]; V=three(T)[0]; Q=cell_draws(s,T,300,31,nc) if draws is None else draws(T)
    S=V[:18]+cr; Cb,n=cov(Q[:,:18]); Ct=Cs+Cb; x,e=xfit(S-v[:18],d,Ct); xs,es=xfit((S-v[:18])[:9],d[:9],Ct[:9,:9]); xp,ep=xfit((S-v[:18])[9:],d[9:],Ct[9:,9:])
    ch,cu,c0=chi(S-v[:18],Ct),chi(S-Lf,Cb+Cu),chi(d,Cs+Cu); one=xfit(S-v[:18]-d*0,d,Ct); fit1=chi(S-v[:18]-x*d,Ct)[0]
    print('\n== %s'%lab); 
    if verbose:
        o=[numbers(t,full=True) for t in T]
        for t,q,n_ in zip(T,o,SAMPLES): print('  ',n_[0],'blue hosts',q[4][0][0][2][:3].astype(int),'net company blue',np.round(q[2][0][:3],3),'red',np.round(q[4][0][1][0],3),'speeds blue',np.round(np.exp(q[1][0,:3,0])).astype(int),'red classes',np.round(np.exp(q[1][0,3:,0])).astype(int))
        print('   raw  y',F(V[:9]),'  p',F(V[9:18])); print('   +corr y',F(S[:9]),'  p',F(S[9:])); er=np.nanstd(Q,0); print('   err   ',F(er[:9]),'    ',F(er[9:18])); print('   ln company ratio',F(V[18:]),' errors',F(er[18:]))
    print('   weighted mean speed offset %+.3f +- %.3f, place %+.3f +- %.3f'%(W(S[:9],Cb[:9,:9])+W(S[9:],Cb[9:,9:])))
    print('   x = %.3f +- %.3f  -> %s | speeds alone %.2f +- %.2f | places alone %.2f +- %.2f'%(x,e,word(x,e),xs,es,xp,ep)); print('   chi2 against the sky %.1f (chance %.4f), against UM light-halo %.1f (%.4f); for 18; at best x %.1f; good draws %d'%(ch+cu+(fit1,n)))
    dr=V[18:]-r; Cq=cov(Q[:,18:])[0]+cov(D[:,18:])[0]; m1=W(dr,Cq); print('   ln company ratio, Simba less sky: mean %+.3f +- %.3f, chi2 %.1f for 9 (%.3f)'%(m1+chi(dr,Cq)))
    return dict(V=V,Q=Q,S=S,x=x,e=e)
print('\nsky weighted means: speed %+.3f +- %.3f, place %+.3f +- %.3f'%(W(v[:9],Cs[:9,:9])+W(v[9:18],Cs[9:,9:]))); print('UM light-halo line weighted with the sky errors: speed %+.3f, place %+.3f; sky against UM line: chi2 %.1f, chance %.1e'%(W(Lf[:9],Cs[:9,:9])[0],W(Lf[9:],Cs[9:,9:])[0],*chi(d,Cs+Cu)))
if __name__=='__main__':
    res['colour']=report('SIMBA, blue = bluest in g - r (main)',si,Bs,own(si,Bs,-si.gr))
    res['sf']=report('SIMBA, blue = highest star formation per star mass',si,Bs,own(si,Bs,si.ssfr))
    res['um_own']=report('UniverseMachine own colours through the same program (cells of its own box)',um,Bu,own(um,Bu,um.ssfr))
    pickle.dump(dict(v=v,D=D,Lf=Lf,Lt=Lt,corr=corr,Cs=Cs,Cu=Cu,P=P,res=res,ib=ib),open(C+'/part1.pkl','wb'))
