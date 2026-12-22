import numpy as np, csv, json
G=6.6743e-11; Ms=1.98841e30; kpc=3.0856775814913673e19
A={'9.3603e-11':9.3603e-11,'1.1312e-10':1.1312e-10}
rows=[l.rstrip('\n').split('\t') for l in open('real_research/data/lovisari2015_groups.tsv') if not l.startswith('#')]
h=rows[0]; T=rows[1:]; name=np.array([r[0] for r in T]); D={k:np.array([float(r[i]) for r in T]) for i,k in enumerate(h) if i}
n=len(name); assert n==20
M5=D['M500_1e13']*1e13; eM5=D['eM500']*1e13; M25=D['M2500_1e13']*1e13; eM25=D['eM2500']*1e13
g5=D['Mgas500_1e12']*1e12; eg5=D['eMgas500']*1e12; g25=D['Mgas2500_1e12']*1e12; eg25=D['eMgas2500']*1e12
R5=D['R500_kpc']; R25=D['R2500_kpc']; z=D['z']
def gN(M,r): return G*M*Ms/(r*kpc)**2
def law(Mb,r,a0):
    gb=gN(Mb,r); g=gb/2+np.sqrt(gb**2/4+a0*gb); return g*(r*kpc)**2/G/Ms
def st5(M,s=1.0): return s*1.7e12*(M/1e14)**0.6
def boom(Mb,r,a0): return (np.sqrt(1+4*a0/gN(Mb,r))-1)/2
# identity
x=np.logspace(9,14,40); assert np.allclose(law(x,200.,1e-10)/x-1,boom(x,200.,1e-10)); 
g=gN(law(x,200.,1e-10),200.); assert np.allclose(g*g/(g+1e-10),gN(x,200.)); print('identity and inversion OK')
# internal consistency of the table: mean overdensity
H=70*1e3/3.0856775814913673e22*np.sqrt(0.3*(1+z)**3+0.7); rc=3*H**2/(8*np.pi*G)
for M,R,d in((M25,R25,2500),(M5,R5,500)):
    print('table Delta',d,np.round(np.median(M*Ms/(4/3*np.pi*(R*kpc)**3)/rc),0),'range',np.round(np.percentile(M*Ms/(4/3*np.pi*(R*kpc)**3)/rc,[0,100]),0))
rng=np.random.default_rng(7)
def boot(M,eM,gas,eg,star,r,a0,nb=4000,idx=None):
    idx=np.arange(n) if idx is None else idx
    med=np.median((M/law(gas+star,r,a0))[idx]); out=[]
    k=rng.integers(0,len(idx),(nb,len(idx))); 
    dm=np.exp(rng.normal(size=(nb,len(idx)))*(eM/M)[idx][k]); dg=np.exp(rng.normal(size=(nb,len(idx)))*(eg/gas)[idx][k])
    q=M[idx][k]*dm/law(gas[idx][k]*dg+star[idx][k],r[idx][k],a0)
    b=np.median(q,1); return med,np.std(np.log(b)),np.percentile(b,[2.5,97.5])
def word(med,s,lo,hi):
    if 0.8<=med<=1.25: return 'FOLLOWS'
    d=abs(np.log(med))-np.log(1.25)
    if d>2*s:
        rob=all((not 0.8<=q<=1.25) for q in (lo,hi)); return 'DOES NOT '+('ROBUST' if rob else 'FRAGILE')
    return 'UNDECIDED'
out={}
for an,a0 in A.items():
    print('\n===== a0',an)
    sN,sL,sH=0.6*st5(M5),0.35*st5(M5,.5),st5(M5,1.5)
    q=M25/law(g25+sN,R25,a0); q5=M5/law(g5+st5(M5),R5,a0)
    lnerr=np.sqrt((eM25/M25)**2)
    for i in np.argsort(M5): print('%-16s M500 %5.2fe13 g/a0 %.2f fgas %.3f fb %.3f | Q2500 %.2f +- %.2f | Q500 %.2f +- %.2f | baryons x needed %.1f'%(name[i],M5[i]/1e13,gN(M25,R25)[i]/a0,g25[i]/M25[i],(g25+sN)[i]/M25[i],q[i],q[i]*lnerr[i],q5[i],q5[i]*eM5[i]/M5[i], (lambda gg:gg*gg/(gg+a0))(gN(M25,R25)[i])/gN((g25+sN)[i],R25[i])))
    m,s,ci=boot(M25,eM25,g25,eg25,sN,R25,a0); lo=np.median(M25/law(g25+sL,R25,a0)); hi=np.median(M25/law(g25+sH,R25,a0))
    print('R2500 median Q %.3f, lnerr %.3f, 95%% %s; low stars %.2f high stars %.2f  -> %s'%(m,s,np.round(ci,2),lo,hi,word(m,s,lo,hi)))
    m5,s5,c5=boot(M5,eM5,g5,eg5,st5(M5),R5,a0); lo5=np.median(M5/law(g5+st5(M5,.5),R5,a0)); hi5=np.median(M5/law(g5+st5(M5,1.5),R5,a0))
    print('R500  median Q %.3f, lnerr %.3f, 95%% %s; low stars %.2f high stars %.2f  -> %s'%(m5,s5,np.round(c5,2),lo5,hi5,word(m5,s5,lo5,hi5)))
    print('groups with Q2500<1.25:',list(name[q<1.25]),' <1.0:',list(name[q<1]))
    # attacks
    P=lambda t,qq,ix=slice(None):print('  %-58s median Q2500 %.2f'%(t,np.median(qq[ix])))
    P('gas x1.5',M25/law(1.5*g25+sN,R25,a0)); P('gas x0.8',M25/law(.8*g25+sN,R25,a0))
    P('gas x1.5 and high stars',M25/law(1.5*g25+sH,R25,a0))
    P('stars 2x total all inside',M25/law(g25+st5(M5,2.),R25,a0)); P('true mass 1.2x hydro (usual bias)',1.2*q); P('true mass 0.8x hydro (reverse bias)',.8*q); P('true mass 0.7x hydro',.7*q)
    iso=np.isin(name,['IC1262','NGC6338','RXCJ1840.6-7709']); P('without 3 isothermal',q,~iso); P('only 3 isothermal',q,iso)
    fin=eM25/M25<0.10; P('only eM2500<10%% (n=%d)'%fin.sum(),q,fin)
    w=1/((eM25/M25)**2+0.2**2); print('  weighted mean ln (0.2 scatter floor): %.2f +- %.2f(ln)'%(np.exp((w*np.log(q)).sum()/w.sum()),w.sum()**-.5))
    lo1=[np.median(np.delete(q,i)) for i in range(n)]; print('  leave-one-out %.2f to %.2f'%(min(lo1),max(lo1)))
    o=np.argsort(M5); P('ten lightest M500',q,o[:10]); P('ten heaviest M500',q,o[10:])
    o=np.argsort(g25/M25); P('ten gas-poorest',q,o[:10]); P('ten gas-richest',q,o[10:])
    print('  12 lowest Q / drop 8 HIGHEST Q (as if those were the bad extrapolations): %.2f'%np.median(np.sort(q)[:12]))
    print('  worst corner (M_hyd x0.8, gas x1.2, high stars): %.2f'%np.median(.8*M25/law(1.2*g25+sH,R25,a0)))
    for tgt in(1.0,1.25):
        f=tgt/np.median(q); bs=np.linspace(1,12,2201); mb=[np.median(M25/law(b*(g25+sN),R25,a0)) for b in bs]; ss=np.linspace(1,30,2901); ms=[np.median(M25/law(g25+c*sN,R25,a0)) for c in ss]
        print('  to reach median %.2f: M_hyd must be x%.2f; or baryons x%.2f; or stars alone x%.1f'%(tgt,f,np.interp(-tgt,-np.array(mb),bs),np.interp(-tgt,-np.array(ms),ss)))
    # non spherical: numeric factor on g_bar effect only
    P('g_bar +15% (flattening)',M25/(law(1.15*(g25+sN),R25,a0)))
    # step 4
    bo=lambda M,Mb:M/Mb-1
    for t,fr,sc in(('nominal',.6,1),('low',.35,.5),('high',1.,1.5)):
        b25,b5=g25+fr*st5(M5,sc),g5+st5(M5,sc)
        ro=bo(M5,b5)/bo(M25,b25); rl=boom(b5,R5,a0)/boom(b25,R25,a0); dd=ro/rl
        k=rng.integers(0,n,(4000,n)); print('  boost %-8s obs R2500 %.1f R500 %.1f | law %.1f %.1f | R500/R2500 change obs %.2f+-%.2f law %.2f+-%.2f, obs/law %.2f+-%.2f'%(t,np.median(bo(M25,b25)),np.median(bo(M5,b5)),np.median(boom(b25,R25,a0)),np.median(boom(b5,R5,a0)),np.median(ro),np.std(np.median(ro[k],1)),np.median(rl),np.std(np.median(rl[k],1)),np.median(dd),np.std(np.median(dd[k],1))), ' n(obs<law)=%d/20'%(dd<1).sum())
    # controls
    for f in(1.,1.6,1/1.6):
        cnt={}
        for j in range(200):
            Mt=f*law(g25+sN,R25,a0)*np.exp(rng.normal(size=n)*eM25/M25); gg=g25*np.exp(rng.normal(size=n)*eg25/g25); stt=sN*np.exp(rng.normal(size=n)*.35)
            Mt=f*law(g25+stt,R25,a0)*np.exp(rng.normal(size=n)*eM25/M25)
            mm,ss_,_=boot(Mt,eM25/M25*Mt,gg,eg25,sN,R25,a0,nb=200); w_=word(mm,ss_,np.median(Mt/law(gg+sL,R25,a0)),np.median(Mt/law(gg+sH,R25,a0))); cnt[w_]=cnt.get(w_,0)+1
        print('  CONTROL plant x%.3f ->'%f,cnt)
