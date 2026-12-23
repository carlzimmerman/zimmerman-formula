from lad import *
# known answers
M,Rd=1e10,3.0; r=np.linspace(0,60,241)[1:]; sig=M/(2*np.pi*Rd**2)*np.exp(-r/Rd)/1e6
for R in(2.,6.6,15.,25.):
    v,m=v2_profile(r,sig,R,60.0,12000); print('ring sum vs Freeman at',R,round(np.sqrt(v),3),round(np.sqrt(v2_expdisc(M,Rd,R)),3),'mass',m/M)
print('Freeman far, R=100Rd over Kepler', v2_expdisc(M,Rd,300.)/(G*M/300))
print('Freeman peak 2.15Rd: V/sqrt(GM/Rd)=',np.sqrt(v2_expdisc(M,Rd,2.15*Rd)/(G*M/Rd)),'expect 0.6233')
print('rho_c h=.7:',RHOC,'expect ~136'); print('r200 of 1e12:',r200(12.),'expect ~206; V200',np.sqrt(G*1e12/r200(12.)),'expect 144')
print('NFW at r200 ->',v2_halo(12.,8.,r200(12.),1.0)/(G*1e12/r200(12.)))
for f in A0: print(f,'a0 in kms2/kpc',A0[f],' law deep: V^4/(G M a0)=', (10**Model('law',a0=A0[f]).logV(pd.DataFrame(dict(b_gas=[0.],b_disc=[G*1e8/500],b_bul=[0.],R=[500.],ms=[1e8],mg=[1.]))))**4/(G*1e8*A0[f]))
print('Moster peak: log Mh=12 ->',ms_moster(12.0),'expect about 10.5; Behroozi 12 ->',ms_behroozi(12.0),'(paper about 10.5); 13->',ms_moster(13.),ms_behroozi(13.),' 11->',ms_moster(11.),ms_behroozi(11.))
print('c DM14 1e12:',c_dm14(12.),' Duffy',c_duffy(12.))
print('logMs   count(Mb=Ms)  moster mean/log/inv    behroozi mean/log/inv    lens')
for s in(8.,9.,9.5,10.,10.5,11.,11.3,11.6): print(s,np.round([lM_count(s)]+[lM_rel(n,m,s) for n in('moster','behroozi') for m in('mean','log','inv')]+[float(lM_lens(np.array(s)))],2))
S=load_S(); P=load_P(verbose=True); A=load_A(verbose=True); GG=load_G()
print('S',len(S),'P',len(P),'A',len(A),'G',len(GG)); print('P gas mass profile/MHI*1.33 quantiles',np.quantile(np.log10(P.mgp/P.mg),[.05,.25,.5,.75,.95]))
print(A[['name','inc','i_o','R','Rd','V','vmax','ms','mg','BT']].to_string())
P1=load_P(40,80,None,verbose=True); P2=load_P(40,80,10,verbose=True)
