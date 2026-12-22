#!/usr/bin/env python3
"""b_boxcl.py -- reviewer B, PART 2.  From my own boxes (b_pm.py) to the lensing power over standard, per L; on linear and on standard non-linear matter power.
s = light's amplitude over standard minus 1, read per box, joined over box sizes, interpolated as ln s in (ln k, ln a); below the longest wave s ~ k^2; above the last trusted wave held flat.  Writes b_boxes.npz."""
import os, sys, json, math, glob, numpy as np, camb
TMP='/private/tmp/claude-501/s/962609819237/scratchpad/revB'; R=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../..'))
p=json.load(open(os.path.join(R,'closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/parts/fit_L6P.json')))['pars']; h=p['h']
KG=np.geomspace(0.03,2.4,36); AS=['0.3333','0.4000','0.5000','0.5714','0.6667','0.8000','1.0000']
def load(foot,L,N,M,s,e,c):
    f=lambda ft,ee:os.path.join(TMP,f'pm_{ft}_L{L:g}_N{N}_M{M}_s{s}_e{ee}_{c}.json'); 
    if not (os.path.exists(f('off',0)) and os.path.exists(f(foot,e))): return None
    return json.load(open(f('off',0)))['P'],json.load(open(f(foot,e)))['P']
def table(foot,boxes,e,c,kind='pl'):
    T=[]
    for a in AS:
        num=np.zeros(len(KG)); den=np.zeros(len(KG))
        for (L,N,M,s) in boxes:
            q=load(foot,L,N,M,s,e,c)
            if q is None: continue
            o,l=q; k=np.array(l[a]['k']); n=np.array(l[a]['n']); g=(n>5)&(k<0.45*math.pi*N/L); r=np.sqrt(np.array(l[a][kind])[g]/np.array(o[a]['pm' if kind=='pl' else kind])[g])-1; k=k[g]
            big=L==max(b[0] for b in boxes); lo=0 if big else 5*2*math.pi/L; w=np.where((KG>=lo)&(KG<=k[-1]),np.clip(np.log(KG/max(lo,1e-9))/0.4,0,1)*np.clip(np.log(k[-1]/KG)/0.3,0,1)+1e-6,0)
            v=np.interp(np.log(KG),np.log(k),np.log(np.maximum(r,1e-7))); v=np.where(KG<k[0],v+2*np.log(KG/k[0]),v); num+=w*v; den+=w
        ok=den>0; T.append(np.interp(np.log(KG),np.log(KG[ok]),num[ok]/den[ok]))
    return np.array(T)
la=np.log(np.array([float(a) for a in AS]))
def S_of(T):
    def f(k,z):
        x=np.log(np.clip(k,KG[0],KG[-1])); y=-np.log1p(z); i=np.clip(np.interp(x,np.log(KG),np.arange(len(KG))),0,len(KG)-1.0001); j=np.interp(y,la,np.arange(len(la))); j=np.clip(j,0,len(la)-1.0001); a,b=i.astype(int),j.astype(int); u,v=i-a,j-b
        s=(1-v)*((1-u)*T[b,a]+u*T[b,a+1])+v*((1-u)*T[b+1,a]+u*T[b+1,a+1]); s=np.where(k<KG[0],s+2*np.log(np.maximum(k,1e-6)/KG[0]),s); s=np.where(y<la[0],s+10*(y-la[0]),s)      # earlier than z 2: T ~ H^8 a^2 dies fast
        return (1+np.exp(s))**2
    return f
q=camb.CAMBparams(); q.set_cosmology(H0=100*h,ombh2=p['ob'],omch2=p['oc'],tau=p['tau'],mnu=0.,num_massive_neutrinos=0,nnu=3.046,TCMB=2.7255); q.InitPower.set_params(As=math.exp(p['lnA'])*1e-10,ns=p['ns']); q.set_matter_power(redshifts=np.concatenate([[0],np.geomspace(0.02,30,50)])[::-1],kmax=40.); q.NonLinear=camb.model.NonLinear_both
r=camb.get_results(q); W={b:r.get_matter_power_interpolator(nonlinear=b=='N',hubble_units=False,k_hunit=False,var1='Weyl',var2='Weyl') for b in 'LN'}
chis=np.linspace(0,r.conformal_time(0)-r.tau_maxvis,2200); zs=r.redshift_at_comoving_radial_distance(chis); cs=chis[-1]; chis,zs=chis[1:-1],zs[1:-1]; ok=zs<29; win=((cs-chis)/(chis**2*cs))**2; Ls=np.unique(np.round(np.geomspace(2,8000,70)).astype(int))
def ratio(S,b):
    o=[]
    for L in Ls:
        k=(L+.5)/chis; g=ok&(k<38)&(k>1.1e-4); w=win[g]*W[b].P(zs[g],k[g],grid=False)/k[g]**4; o.append(np.sum(w*S(k[g],zs[g]))/np.sum(w))
    return np.array(o)
if __name__=='__main__':
    out=dict(L=Ls); show=lambda v:' / '.join(f'{np.interp(math.log(x),np.log(Ls),v):.3f}' for x in (30,100,200,400,800,1500))
    J=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../ttg1_web.json'))); kJ=np.log(np.array(J['k'])); zJ=np.array(J['z']); oJ=np.argsort(zJ)[::-1]
    sets={'mine':[(160,96,192,1),(160,96,192,2),(60,96,192,1)],'mine_s1':[(160,96,192,1),(60,96,192,1)],'mine_s2':[(160,96,192,2),(60,96,192,1)],'mine_L160':[(160,96,192,1),(160,96,192,2)]}
    for foot in ('canonical','alt'):
        for nm,bx in sets.items():
            for e in (0,1):
                have=[b for b in bx if load(foot,*b[:3],b[3],e,'fit')]
                if not have or len(have)<len([b for b in bx if b[0]==160 or e==0]): continue
                T=table(foot,have,e,'fit')
                for b in 'LN': v=ratio(S_of(T),b); out[f'{foot}_{nm}{"_ext" if e else ""}{"_"+b}']=v; print(f'{foot:9s} {nm}{" + the lane outside pull" if e else ""}, matter {b}: '+show(v)+f'   boxes {[(b_[0],b_[3]) for b_ in have]}',flush=True)
                if nm in ('mine','mine_s1') and e==0:                       # how much can be taken off: the pull 20 per cent weaker; ordinary matter smeared over 1 Mpc (far beyond any gas outflow known)
                    for tg,T2 in (('x0.8',T+math.log(0.8)),('gas1',T-0.5*KG[None]**2)):
                        v=ratio(S_of(T2),'N'); out[f'{foot}_{nm}_{tg}_N']=v; print(f'{foot:9s} {nm} {tg}, matter N: '+show(v),flush=True)
        # the lane's own table through my integral, for comparison
        T=np.array([np.interp(np.log(KG),kJ,np.log(np.maximum(np.exp(np.array(J[foot][i])/2)-1,1e-7))) for i in oJ]); aJ=np.log(1/(1+zJ[oJ])); keep=la.copy(); la_=la; globals()['la']=aJ
        for b in 'LN': v=ratio(S_of(T),b); out[f'{foot}_lane_{b}']=v; print(f'{foot:9s} the lane table through my integral, matter {b}: '+show(v))
        globals()['la']=keep
        # gas blown out: ordinary matter spread by 1 Mpc in every source (b_pm.py smear 1).  Light over standard = (light over the same smeared matter) x (smeared matter over standard)
        if all(os.path.exists(os.path.join(TMP,f'pm_{foot}_L{L:g}_N96_M192_s1_e0_fitg1.json')) for L in (160,60)):
            Tl,Tq=[],[]
            for a in AS:
                nl=np.zeros(len(KG)); nq=nl.copy(); den=nl.copy()
                for L in (160,60):
                    o=json.load(open(os.path.join(TMP,f'pm_off_L{L:g}_N96_M192_s1_e0_fit.json')))['P'][a]; l=json.load(open(os.path.join(TMP,f'pm_{foot}_L{L:g}_N96_M192_s1_e0_fitg1.json')))['P'][a]
                    k=np.array(l['k']); g=(np.array(l['n'])>5)&(k<0.45*math.pi*96/L); k=k[g]; pl,pm,po=[np.array(v)[g] for v in (l['pl'],l['pm'],o['pm'])]
                    lo=0 if L==160 else 5*2*math.pi/L; w=np.where((KG>=lo)&(KG<=k[-1]),np.clip(np.log(KG/max(lo,1e-9))/0.4,0,1)*np.clip(np.log(k[-1]/KG)/0.3,0,1)+1e-6,0)
                    v=np.interp(np.log(KG),np.log(k),np.log(np.maximum(np.sqrt(pl/pm)-1,1e-7))); v=np.where(KG<k[0],v+2*np.log(KG/k[0]),v); nl+=w*v; nq+=w*np.interp(np.log(KG),np.log(k),np.log(pm/po)); den+=w
                hv=den>0; Tl.append(np.interp(np.log(KG),np.log(KG[hv]),nl[hv]/den[hv])); Tq.append(np.interp(np.log(KG),np.log(KG[hv]),nq[hv]/den[hv]))
            Tl,Tq=np.array(Tl),np.array(Tq); S1=S_of(Tl)
            def Sg(k,z):
                x=np.interp(np.log(np.clip(k,KG[0],KG[-1])),np.log(KG),np.arange(len(KG))); j=np.clip(np.interp(-np.log1p(z),la,np.arange(len(la))),0,len(la)-1.0001); i=np.clip(x,0,len(KG)-1.0001); a_,b_=i.astype(int),j.astype(int); u,v=i-a_,j-b_
                q=(1-v)*((1-u)*Tq[b_,a_]+u*Tq[b_,a_+1])+v*((1-u)*Tq[b_+1,a_]+u*Tq[b_+1,a_+1]); return S1(k,z)*np.exp(np.where(k<KG[0],0,q))
            for b in 'LN': v=ratio(Sg,b); out[f'{foot}_gasbox_{b}']=v; print(f'{foot:9s} boxes with the gas blown out, matter {b}: '+show(v)+'   smeared matter over standard at k 0.4, 0.8, z 0.5: %.3f %.3f'%tuple(math.exp(np.interp(math.log(x),np.log(KG),Tq[4])) for x in (0.4,0.8)),flush=True)
    np.savez(os.path.join(TMP,'b_boxes.npz'),**out)
